# Continuous offline trajectories from one pinned checkpoint. The free
# trial is capped only at the final clock. Never use these files in RUN.
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use a fresh Julia process")
include("cloud_stage_retry.jl")

function window_goals(root,cfg,start,stop,bins)
    last = archived_cloud_state(root,cfg,stop)
    bins==0 && return [_clock(last)]
    goals = typeof(_clock(start))[]
    prev = start
    for k in start.step+1:stop
        ref = archived_cloud_state(root,cfg,k)
        # Binary subdivision is exact. Multiplying by 3/4 can lose an
        # ulp and make the next controller proposal miss the target.
        goal = _clock(prev)
        for _ in 1:bins
            goal = Titan.State.clock_after(goal...,ref.dt/bins)
            push!(goals,goal)
        end
        last_clock = goals[end]
        last_clock==_clock(ref) || error("Reference step not free at $k")
        prev = ref
    end
    goals
end

function window(lit,root,pin,out,start,stop,bins)
    0 <= start < stop && bins in (0,1,2,4) || error("Use 0 for trial or 1, 2, 4 bins")
    verify_cloud_inputs(root,pin,start,stop)
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    stop <= latest.step || error("Unpublished endpoint")
    s = archived_cloud_state(root,cfg,start)
    goals = window_goals(root,cfg,s,stop,bins)
    L = Experiment.check_layout(s,cfg)
    nk = NKWorkspace(L.neqn,s.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    lines = H2Coupling(replay_tables(lit,root),s.nz)
    stage = copy(s)
    mkdir(out)
    attempt_file[] = joinpath(out,"attempts.csv")
    for (i,goal) in enumerate(goals)
        _clock(s) < goal || error("Non-increasing comparison clock")
        while _clock(s) < goal
            prev = copy(s)
            gm,tr,re = nk.gmres_total,lines.transfers,lines.reuses
            cap = bins==1 ? Inf : refinement_cap(_clock(s),goal,s.dt_next,cfg.solver.dt_min,true)
            timing = @timed advance_step!(s,nk,cfg,bc,L;lines,dt_cap=cap,st_g_out=stage)
            res = timing.value
            res.ok && res.mode==:trbdf2 && _clock(prev)<_clock(s)<=goal ||
                error("Unusable step $(res.mode) after $(prev.step)")
            bins==1 && !isequal(s,archived_cloud_state(root,cfg,start+i)) &&
                error("Control diverged at $(s.step)")
            for balance in (res.h2.midpoint,res.h2.endpoint)
                max(balance.relative,balance.thermal) <= cfg.solver.h2_coupling_tol ||
                    error("Unclosed line field")
            end
            budget = Experiment.radiation_budget(s,L,lines,res)
            b = check_trbdf2_energy(prev,stage,s,cfg,bc,res.dt_used;h2=res.h2)
            save_checkpoint(joinpath(out,"trial-$(s.step).h5"),s,cfg)
            Experiment.append_row(joinpath(out,"radiation.csv"),budget)
            record = (;step=s.step,goal=i,time_s=s.time,time_lo_s=s.time_lo,
                dt_s=s.dt,proposal_s=prev.dt_next,cap_s=cap,next_s=s.dt_next,
                accepted_newton=res.niters,gmres=nk.gmres_total-gm,transfers=lines.transfers-tr,
                reuses=lines.reuses-re,rejected_newton=s.ctrl.n_reject_newton-prev.ctrl.n_reject_newton,
                rejected_error=s.ctrl.n_reject_err-prev.ctrl.n_reject_err,res.err_est,
                b.dE_tot,b.flux_work,b.src_net,b.imbalance,res.h2.escaped_erg,res.h2.held_erg,
                centre_K=s.T[1],centre_rho=s.rho[1],centre_xH2=s.x_chem[I_H2,1])
            Experiment.append_row(joinpath(out,"sequence.csv"),record)
            Experiment.append_row(joinpath(out,"cost.csv"),(;step=s.step,wall_s=timing.time,
                compile_s=timing.compile_time,bytes=timing.bytes,peak_rss_bytes=Sys.maxrss()))
            println(record)
            flush(stdout)
        end
        _clock(s)==goal || error("Missed comparison clock")
    end
    verify_cloud_inputs(root,pin,start,stop)
end

length(ARGS)==7 || error("Expected TABLES RUN PIN OUT START STOP BINS")
install_trial(monitor_only=parse(Int,ARGS[7])!=0)
Base.invokelatest(window,ARGS[1:4]...,parse.(Int,ARGS[5:7])...)
