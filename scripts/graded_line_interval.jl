# Compare freely proposed steps over a common scheduled-output interval.
include("graded_line_options.jl")
using Titan.StellarDiagnostics: sound_speed
using Titan.Constants: M_SUN, R_SUN

function passage_sample(st,cfg,out,label,n,faces)
    # Each measurement uses the shell immediately outside its common face.
    for face in faces
        k = face*n
        m(i) = st.m[i+1]/M_SUN
        mass = [m(i)-m(i-1) for i in k+1:k+n]
        all(>(0),mass) || error("Invalid shell mass")
        x = sum(mass .* st.x_chem[I_H2,k+1:k+n])/sum(mass)
        sonic = -st.u[k+1]-min(sound_speed(st,cfg,k),sound_speed(st,cfg,k+1))
        row = (;label,st.step,st.time,st.time_lo,face,r=st.r[k+1]/R_SUN,
               outer=st.r[k+n+1]/R_SUN,sonic,x)
        Experiment.append_row(joinpath(out,"markers.csv"),row)
    end
end

function evolve_interval(tables,cfg,bc,start,target,out,label,references;split=0,faces=(15,16),observe=nothing,proposal_cap=nothing)
    st,stage = copy(start),copy(start)
    L = Experiment.check_layout(st,cfg)
    nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    lines = H2Coupling(tables,st.nz)
    check_h2_mode(st,cfg,lines)
    split>0 && passage_sample(st,cfg,out,label,split,faces)
    while refinement_clock(st)<(target,0.)
        before = copy(st)
        gm,nt,nr = nk.gmres_total,lines.transfers,lines.reuses
        fixed = label=="fixed" && st.step+1<maximum(keys(references))
        dt_cap = fixed ? references[st.step+1].dt : Inf
        if !isnothing(proposal_cap)
            dt_cap = min(dt_cap,proposal_cap(st))
        end
        error_log,midpoint_log = NamedTuple[],NamedTuple[]
        tm = @timed advance_step!(st,nk,cfg,bc,L;lines,st_g_out=stage,target,dt_cap,error_log,midpoint_log)
        r = tm.value
        if !(r.ok && r.mode===:trbdf2 && refinement_clock(before)<refinement_clock(st)<=(target,0.))
            for (name,checks) in (("curvature",error_log),("radiation",midpoint_log))
                for (attempt,check) in enumerate(checks)
                    Experiment.append_row(joinpath(out,"failed-$name.csv"),(;label,step=before.step+1,attempt,check...))
                end
            end
            Experiment.append_row(joinpath(out,"failure.csv"),(;label,step=before.step+1,r.ok,r.mode,
                r.dt_used,reject_newton=st.ctrl.n_reject_newton-before.ctrl.n_reject_newton,
                reject_error=st.ctrl.n_reject_err-before.ctrl.n_reject_err,transfers=lines.transfers-nt))
            error("Cannot compare physical intervals at step $(before.step+1), mode $(r.mode)")
        end
        if label=="control" && st.step<maximum(keys(references))
            isequal(st,references[st.step]) || error("Changed archived prefix at $(st.step)")
        elseif fixed
            refinement_clock(st)==refinement_clock(references[st.step]) ||
                error("Cannot match control step $(st.step) by capping the proposal")
        end
        ledger = check_trbdf2_energy(before,stage,st,cfg,bc,r.dt_used;h2=r.h2)
        closure = maximum(max(b.relative,b.thermal) for b in (lines.midpoint,lines.endpoint))
        closure<=cfg.solver.h2_coupling_tol || error("Line closure failed")
        row = (;label,step=st.step,st.time,st.time_lo,r.dt_used,r.err_est,r.niters,
               gmres=nk.gmres_total-gm,transfers=lines.transfers-nt,reuses=lines.reuses-nr,
               closure,ledger.imbalance,r.h2.held_erg,r.h2.escaped_erg,wall=tm.time,compile=tm.compile_time)
        Experiment.append_row(joinpath(out,"steps.csv"),row)
        detail = (;label,step=st.step,bytes=tm.bytes,gc_s=tm.gctime,st.dt_next,
                  reject_newton=st.ctrl.n_reject_newton-before.ctrl.n_reject_newton,
                  reject_error=st.ctrl.n_reject_err-before.ctrl.n_reject_err,
                  mid_solves=lines.midpoint.solves,end_solves=lines.endpoint.solves,
                  mid_predictions=lines.midpoint.predictions,end_predictions=lines.endpoint.predictions,
                  mid_relative=lines.midpoint.relative,mid_thermal=lines.midpoint.thermal,
                  end_relative=lines.endpoint.relative,end_thermal=lines.endpoint.thermal)
        Experiment.append_row(joinpath(out,"detail.csv"),detail)
        isnothing(observe) || observe(row,tm.bytes)
        split>0 && passage_sample(st,cfg,out,label,split,faces)
        println(row)
        flush(stdout)
        if label in ("both","fixed")
            save_checkpoint(joinpath(out,"step-$(st.step).h5"),st,cfg)
        elseif label=="restart"
            archived,c = load_checkpoint(joinpath(out,"step-$(st.step).h5"))
            c==cfg && isequal(archived,st) || error("Restart mismatch at $(st.step)")
        end
    end
    refinement_clock(st)==(target,0.) || error("Missed common time")
    st
end

function curvature_interval(tables,cfg,bc,start,target,out,refs,control;split=0,faces=(15,16))
    # A fourfold curvature tolerance change would double a step on a smooth
    # quadratic trajectory. Keep the actual controller and all closure tests.
    trials = split>0 ? (("loose",4.),) : (("loose",4.),("tight",0.25))
    for (label,factor) in trials
        d = Titan.Config.config_to_dict(cfg)
        d["solver"]["dterr_rtol"] *= factor
        trial = Titan.Config.config_from_dict(d)
        Titan.Config.config_to_dict(trial)==d || error("Unrelated config change")
        st = evolve_interval(tables,trial,bc,start,target,out,label,refs;split,faces)
        st.r==control.r || error("Different grids")
        for k in 1:st.nz
            row = (;label,rtol=trial.solver.dterr_rtol,k,r_cm=st.r[k+1],
                   rho=st.rho[k]/control.rho[k]-1,T=st.T[k]/control.T[k]-1,
                   u=st.u[k+1]-control.u[k+1],w=st.w[k+1]-control.w[k+1],
                   x=st.x_chem[I_H2,k]-control.x_chem[I_H2,k],
                   species=maximum(abs,st.x_chem[:,k].-control.x_chem[:,k]))
            Experiment.append_row(joinpath(out,"differences.csv"),row)
        end
    end
end

function line_interval(lit,root,out,first_step="309",mode="adaptive",count="4";backend=nothing)
    mode in ("adaptive","fixed","curvature","passage","depletion","column","metal") ||
        error("Unknown interval mode")
    (mode in ("column","metal")) == !isnothing(backend) ||
        error("Only column and metal comparisons require a backend")
    first = parse(Int,first_step)
    n = parse(Int,count)
    n>=3 || error("Need a restart point before the two final control steps")
    steps = first:first+n
    tables = replay_tables(lit,root)
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    first>=0 && latest.step>=last(steps) || error("Unavailable interval")
    if mode=="depletion"
        latest.nz==209 && cfg.solver.h2_iteration===:midpoint_secant && cfg.solver.h2_local_start ||
            error("Expected the Run 110 iteration settings")
    else
        cfg.solver.h2_iteration===:secant && !cfg.solver.h2_local_start || error("Expected secant control")
    end
    mkdir(out)
    paths = [joinpath(root,"ck",@sprintf("ck_%09d.h5",i)) for i in steps]
    hashes = Experiment.digest.(paths)
    refs = Dict{Int,SimState}()
    for (i,path,hash) in zip(steps,paths,hashes)
        s,c = load_checkpoint(path)
        c==cfg && s.step==i || error("Wrong checkpoint")
        refs[i] = s
        Experiment.append_row(joinpath(out,"inputs.csv"),(;step=i,hash,s.time,s.time_lo))
    end
    # Halfway through the next step avoids a tiny terminal interval caused by
    # a small change in adaptive proposals. Use the solver's normal output clock.
    target = refs[last(steps)-1].time + refs[last(steps)].dt/2
    if mode=="fixed"
        trial = line_config(cfg,true,true)
        fixed = evolve_interval(tables,trial,bc,refs[first],target,out,"fixed",refs)
        fixed.step==last(steps) && hashes==Experiment.digest.(paths) || error("Invalid fixed trial")
        for k in 1:fixed.nz
            row = (;k,r_cm=fixed.r[k+1],rho=fixed.rho[k],T=fixed.T[k],u=fixed.u[k+1],x=fixed.x_chem[I_H2,k])
            Experiment.append_row(joinpath(out,"profiles.csv"),row)
        end
        return
    end
    if mode in ("passage","depletion")
        # Reuse the archived prefix, verify the last complete step exactly
        # and integrate only the scheduled half step beyond that checkpoint.
        # Depletion uses the narrower common volumes of Runs 107 and 110.
        split,faces = mode=="depletion" ? (2,(29,30)) : (Dict(101=>1,137=>2,209=>4)[latest.nz],(15,16))
        for i in first:last(steps)-2
            passage_sample(refs[i],cfg,out,"archive",split,faces)
        end
        control = evolve_interval(tables,cfg,bc,refs[last(steps)-2],target,out,"control",refs;split,faces)
        control.step==last(steps) || error("Control missed the archived prefix")
        curvature_interval(tables,cfg,bc,refs[first],target,out,refs,control;split,faces)
        hashes==Experiment.digest.(paths) || error("Changed inputs")
        return
    end
    # Column screening keeps archived secant settings on both sides.
    # The historical Metal comparison uses local starts on both sides.
    # Only the archived control can be checked step by step against refs.
    baseline = mode=="metal" ? line_config(cfg,true,true) : cfg
    label = mode=="metal" ? "cpu" : "control"
    observe = isnothing(backend) ? nothing : backend(false,out)
    control = evolve_interval(tables,baseline,bc,refs[first],target,out,label,refs;observe)
    control.step==last(steps) || error("Control missed the archived prefix")
    if mode=="curvature"
        curvature_interval(tables,cfg,bc,refs[first],target,out,refs,control)
        hashes==Experiment.digest.(paths) || error("Changed inputs")
        return
    end
    trial = mode=="adaptive" ? line_config(cfg,true,true) : baseline
    observe = isnothing(backend) ? nothing : backend(true,out)
    both = evolve_interval(tables,trial,bc,refs[first],target,out,"both",refs;observe)
    start,c = load_checkpoint(joinpath(out,"step-$(both.step-2).h5"))
    start.step>first || error("Not enough accepted steps for restart comparison")
    c==trial && start.time<target || error("Invalid restart")
    replay = evolve_interval(tables,trial,bc,start,target,out,"restart",refs;observe)
    isequal(replay,both) && hashes==Experiment.digest.(paths) || error("Changed state")
    control.r==both.r || error("Different grids")
    for k in 1:control.nz
        compare(s) = (s.rho[k],s.T[k],s.u[k+1],s.x_chem[I_H2,k])
        rho,T,u,x = compare(control)
        rho1,T1,u1,x1 = compare(both)
        row = (;k,r_cm=control.r[k+1],rho,T,u,x,rho1,T1,u1,x1,
               hd=control.x_chem[Titan.PrimordialNet.I_HD,k],hd1=both.x_chem[Titan.PrimordialNet.I_HD,k],
               pop=maximum(abs,both.h2_pops[:,k].-control.h2_pops[:,k]))
        Experiment.append_row(joinpath(out,"profiles.csv"),row)
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && line_interval(ARGS...)
