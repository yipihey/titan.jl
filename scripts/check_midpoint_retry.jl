# Run with the candidate solver project, against read-only archived inputs.
include("refine_cloud_step.jl")
include("verified_cloud.jl")

function same_fields(a,b,excluded)
    all(k -> k in excluded || isequal(getfield(a,k),getfield(b,k)),fieldnames(typeof(a)))
end

function check_retry(lit,root,pin,out)
    inputs = [259,263,311,327]
    verify_cloud_inputs(root,pin,inputs)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    initial = archived_cloud_state(root,cfg,259)
    goal = _clock(archived_cloud_state(root,cfg,263))
    tables = replay_tables(lit,cfg)
    L = Experiment.check_layout(initial,cfg)
    fresh() = (NKWorkspace(L.neqn,initial.nz+1;max_gmres=cfg.solver.gmres_max_iter),
               H2Coupling(tables,initial.nz))
    mkdir(out)
    log(name,row) = Experiment.append_row(joinpath(out,name*".csv"),row)
    function trial(label,s,nk,lines,cap;config=cfg)
        prev,stage = copy(s),copy(s)
        checks = NamedTuple[]
        timing = @timed advance_step!(s,nk,config,bc,L;lines,dt_cap=cap,
                                      st_g_out=stage,midpoint_log=checks)
        res = timing.value
        step = prev.step+1
        for (i,c) in enumerate(checks)
            log("checks",(;label,step,check=i,c...))
        end
        rn = s.ctrl.n_reject_newton - prev.ctrl.n_reject_newton
        re = s.ctrl.n_reject_err - prev.ctrl.n_reject_err
        row = (;label,step,res.mode,res.dt_used,rejected_newton=rn,rejected_error=re,
               limiter=nk.next_limiter,next_s=s.dt_next,res.err_est)
        log("steps",row)
        log("cost",(;label,step,wall_s=timing.time,compile_s=timing.compile_time,
                     bytes=timing.bytes,peak_rss_bytes=Sys.maxrss()))
        println(row)
        flush(stdout)
        if label == :floor
            res.mode == :radiation_floor && !res.ok && rn == 0 && re == 1 &&
                only(checks).retry && same_fields(s,prev,(:ctrl,)) &&
                same_fields(s.ctrl,prev.ctrl,(:n_reject_err,)) || error("Failed floor rollback")
            return checks
        end
        res.ok && res.mode == :trbdf2 && !last(checks).retry || error("Failed advance")
        for b in (res.h2.midpoint,res.h2.endpoint)
            max(b.relative,b.thermal) <= cfg.solver.h2_coupling_tol || error("H₂ budget")
        end
        budget = Experiment.radiation_budget(s,L,lines,res)
        b = check_trbdf2_energy(prev,stage,s,config,bc,res.dt_used;h2=res.h2)
        log("budgets",(;label,budget...,time_s=s.time,time_lo_s=s.time_lo,
                        b.dE_tot,b.flux_work,b.src_net,b.imbalance,res.h2.escaped_erg,
                        res.h2.held_erg,centre_K=s.T[1],centre_rho=s.rho[1],centre_xH2=s.x_chem[I_H2,1]))
        checks
    end
    s = copy(initial)
    nk,lines = fresh()
    checks = trial(:window,s,nk,lines,Inf)
    length(checks)==2 && checks[1].retry && checks[1].shell==14 && checks[1].group==5 &&
        s.dt == initial.dt_next/2 && s.ctrl.n_reject_newton == initial.ctrl.n_reject_newton &&
        s.ctrl.n_reject_err == initial.ctrl.n_reject_err+1 && nk.next_limiter == :radiation_retry ||
        error("Unexpected retry")
    path = joinpath(out,"after-retry.h5")
    save_checkpoint(path,s,cfg)
    direct = copy(initial)
    comparison = trial(:direct,direct,fresh()...,s.dt)
    only(comparison) == last(checks) && same_fields(direct,s,(:ctrl,:dt_next)) &&
        same_fields(direct.ctrl,s.ctrl,(:n_reject_err,)) || error("Retry changed state")
    config = Titan.Config.config_to_dict(cfg)
    config["solver"]["dt_min"] = initial.dt_next
    trial(:floor,copy(initial),fresh()...,Inf;config=Titan.Config.config_from_dict(config))
    restored,c = load_checkpoint(path)
    c == cfg && isequal(restored,s) || error("Checkpoint round trip")
    restart_nk,restart_lines = fresh()
    while _clock(s) < goal
        cap = refinement_cap(_clock(s),goal,s.dt_next,cfg.solver.dt_min,true)
        a = trial(:window,s,nk,lines,cap)
        b = trial(:restart,restored,restart_nk,restart_lines,cap)
        a == b && isequal(restored,s) || error("Restart diverged at $(s.step)")
    end
    _clock(s)==goal || error("Missed clock")
    save_checkpoint(joinpath(out,"endpoint.h5"),s,cfg)
    for step in (311,327)
        trial(:late,archived_cloud_state(root,cfg,step),fresh()...,Inf)
    end
    verify_cloud_inputs(root,pin,inputs)
    println("Passed direct half step, floor, restart, exact target and late probes")
end

abspath(PROGRAM_FILE)==(@__FILE__) && check_retry(ARGS...)
