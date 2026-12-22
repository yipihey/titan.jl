# Compare freely proposed steps over a common scheduled-output interval.
include("graded_line_options.jl")

function evolve_interval(tables,cfg,bc,start,target,out,label,references)
    st,stage = copy(start),copy(start)
    L = Experiment.check_layout(st,cfg)
    nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    lines = H2Coupling(tables,st.nz)
    check_h2_mode(st,cfg,lines)
    while refinement_clock(st)<(target,0.)
        before = copy(st)
        gm,nt,nr = nk.gmres_total,lines.transfers,lines.reuses
        tm = @timed advance_step!(st,nk,cfg,bc,L;lines,st_g_out=stage,target)
        r = tm.value
        r.ok && r.mode===:trbdf2 && refinement_clock(before)<refinement_clock(st)<=(target,0.) ||
            error("Cannot compare physical intervals")
        if label=="control" && st.step<=312
            isequal(st,references[st.step]) || error("Changed archived prefix at $(st.step)")
        end
        ledger = check_trbdf2_energy(before,stage,st,cfg,bc,r.dt_used;h2=r.h2)
        closure = maximum(max(b.relative,b.thermal) for b in (lines.midpoint,lines.endpoint))
        closure<=cfg.solver.h2_coupling_tol || error("Line closure failed")
        row = (;label,step=st.step,st.time,st.time_lo,r.dt_used,r.err_est,r.niters,
               gmres=nk.gmres_total-gm,transfers=lines.transfers-nt,reuses=lines.reuses-nr,
               closure,ledger.imbalance,r.h2.held_erg,r.h2.escaped_erg,wall=tm.time,compile=tm.compile_time)
        Experiment.append_row(joinpath(out,"steps.csv"),row)
        println(row)
        flush(stdout)
        if label=="both"
            save_checkpoint(joinpath(out,"step-$(st.step).h5"),st,cfg)
        elseif label=="restart"
            archived,c = load_checkpoint(joinpath(out,"step-$(st.step).h5"))
            c==cfg && isequal(archived,st) || error("Restart mismatch at $(st.step)")
        end
    end
    refinement_clock(st)==(target,0.) || error("Missed common time")
    st
end

function line_interval(lit,root,out)
    tables = replay_tables(lit,root)
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    latest.step>=313 && cfg.solver.h2_iteration===:secant && !cfg.solver.h2_local_start ||
        error("Expected secant control")
    mkdir(out)
    paths = [joinpath(root,"ck",@sprintf("ck_%09d.h5",i)) for i in 309:313]
    hashes = Experiment.digest.(paths)
    refs = Dict{Int,SimState}()
    for (i,path,hash) in zip(309:313,paths,hashes)
        s,c = load_checkpoint(path)
        c==cfg && s.step==i || error("Wrong checkpoint")
        refs[i] = s
        Experiment.append_row(joinpath(out,"inputs.csv"),(;step=i,hash,s.time,s.time_lo))
    end
    # Halfway through the next step avoids a tiny terminal interval caused by
    # a small change in adaptive proposals. Use the solver's normal output clock.
    target = refs[312].time + refs[313].dt/2
    trial = line_config(cfg,true,true)
    control = evolve_interval(tables,cfg,bc,refs[309],target,out,"control",refs)
    both = evolve_interval(tables,trial,bc,refs[309],target,out,"both",refs)
    start,c = load_checkpoint(joinpath(out,"step-311.h5"))
    c==trial && start.time<target || error("Invalid restart")
    replay = evolve_interval(tables,trial,bc,start,target,out,"restart",refs)
    isequal(replay,both) && hashes==Experiment.digest.(paths) || error("Changed state")
    control.r==both.r || error("Different grids")
    for k in 1:control.nz
        compare(s) = (s.rho[k],s.T[k],s.u[k+1],s.x_chem[I_H2,k])
        rho,T,u,x = compare(control)
        rho1,T1,u1,x1 = compare(both)
        row = (;k,r_cm=control.r[k+1],rho,T,u,x,rho1,T1,u1,x1,
               pop=maximum(abs,both.h2_pops[:,k].-control.h2_pops[:,k]))
        Experiment.append_row(joinpath(out,"profiles.csv"),row)
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && line_interval(ARGS...)
