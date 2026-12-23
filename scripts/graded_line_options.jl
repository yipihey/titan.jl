# Factorial test of existing H₂ iteration controls on complete TR-BDF2 steps.
include("refine_cloud_step.jl")

function line_config(cfg,mid,seed)
    d = Titan.Config.config_to_dict(cfg)
    mid && (d["solver"]["h2_iteration"]="midpoint_secant")
    seed && (d["solver"]["h2_local_start"]=true)
    c = Titan.Config.config_from_dict(d)
    Titan.Config.config_to_dict(c)==d || error("Unrelated config change")
    c
end

function check_iteration_branch(root,base,trial)
    base.solver.h2_iteration===:secant && !base.solver.h2_local_start || error("Expected secant parent")
    line_config(base,true,true)==trial || error("Unexpected configuration changes")
    Experiment.digest(joinpath(root,"boundary.toml"))==
        Experiment.digest(joinpath(root,"parent","boundary.toml")) || error("Changed boundary")
end

function line_trial(tables,initial,ref,cfg,bc,out,label)
    L = Experiment.check_layout(initial,cfg)
    st,stage = copy(initial),copy(initial)
    nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    lines = H2Coupling(tables,st.nz)
    check_h2_mode(st,cfg,lines)
    tm = @timed advance_step!(st,nk,cfg,bc,L;lines,st_g_out=stage)
    res = tm.value
    tag = (;step=ref.step,label)
    matched = res.ok && res.mode===:trbdf2 && refinement_clock(st)==refinement_clock(ref) &&
              res.dt_used==ref.dt && st.r==ref.r
    work = (;tag...,matched,res.dt_used,res.niters,gmres=nk.gmres_total,lines.transfers,
            lines.reuses,lines.predictions,wall_s=tm.time,compile_s=tm.compile_time,bytes=tm.bytes)
    Experiment.append_row(joinpath(out,"work.csv"),work)
    println(work)
    flush(stdout)
    if label in ("cold","control")
        matched && isequal(st,ref) || error("Original endpoint did not reproduce")
    end
    matched || return
    ledger = check_trbdf2_energy(initial,stage,st,cfg,bc,res.dt_used;h2=res.h2)
    for (point,b) in (("midpoint",lines.midpoint),("endpoint",lines.endpoint))
        max(b.relative,b.thermal)<=cfg.solver.h2_coupling_tol || error("Line closure failed")
        row = (;tag...,point,b.solves,b.newton,b.gmres,b.predictions,b.first_thermal,
               b.thermal_zone,b.thermal,b.relative,b.held,b.escaped)
        if hasproperty(b,:first_relative)
            row = (;row...,b.first_relative,b.first_thermal_zone)
        end
        Experiment.append_row(joinpath(out,"stages.csv"),row)
    end
    rel(a,b) = maximum(abs,(a.-b)./b)
    row = (;tag...,res.err_est,ledger.imbalance,res.h2.escaped_erg,res.h2.held_erg,
           max_rho=rel(st.rho,ref.rho),max_T=rel(st.T,ref.T),
           max_K=maximum(abs,st.T.-ref.T),max_u=maximum(abs,st.u.-ref.u),
           max_xH2=maximum(abs,st.x_chem[I_H2,:].-ref.x_chem[I_H2,:]),
           max_pop=maximum(abs,st.h2_pops.-ref.h2_pops))
    Experiment.append_row(joinpath(out,"states.csv"),row)
    return (;st,stage,transfers=lines.transfers)
end

function line_options(lit,root,out,steps...)
    # A control replay recovers new diagnostics while requiring exact
    # agreement with the original checkpoint at every selected step.
    controls = (("cold",false,false),("seed",false,true),("midpoint",true,false),
                ("both",true,true),("control",false,false))
    band = !isempty(steps) && first(steps)=="--compare-band"
    if band
        steps = Base.tail(steps)
        controls = (first(controls),("second",false,false),("fresh",false,false),
                    ("second_fresh",false,false),last(controls))
    elseif !isempty(steps) && first(steps)=="--control-only"
        steps = Base.tail(steps)
        controls = (last(controls),)
    end
    isempty(steps) && error("Specify at least one archived step")
    tables = replay_tables(lit,root)
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    cfg.solver.h2_iteration===:secant && !cfg.solver.h2_local_start || error("Expected secant control")
    mkdir(out)
    for step in parse.(Int,steps)
        paths = [joinpath(root,"ck",@sprintf("ck_%09d.h5",i)) for i in (step-1,step)]
        hashes = Experiment.digest.(paths)
        (s,a),(ref,b) = load_checkpoint.(paths)
        a==cfg==b && s.step==step-1 && ref.step==step<=latest.step || error("Invalid references")
        Experiment.append_row(joinpath(out,"inputs.csv"),(;step,start=hashes[1],stop=hashes[2]))
        for (label,mid,seed) in controls
            trial = line_config(cfg,mid,seed)
            if band
                cfg.solver.precond_first_order_lresp && cfg.solver.precond_reuse_max>0 &&
                    cfg.solver.use_krylov || error("Need first-order Krylov band with reuse")
                d = Titan.Config.config_to_dict(cfg)
                startswith(label,"second") && (d["solver"]["precond_first_order_lresp"]=false)
                endswith(label,"fresh") && (d["solver"]["precond_reuse_max"]=0)
                trial = Titan.Config.config_from_dict(d)
                Titan.Config.config_to_dict(trial)==d || error("Unrelated config change")
            end
            line_trial(tables,s,ref,trial,bc,out,label)
        end
        hashes==Experiment.digest.(paths) || error("Reference changed")
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && line_options(ARGS...)
