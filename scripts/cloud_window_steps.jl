# Continuous offline trajectories. Each exact target must reproduce its
# entire archived state. Other targets constrain only the two-part clock.
using Titan.NewtonKrylov: NKWorkspace
using Titan.PrimordialNet: I_H2

function advance_window(lit,root,out,s,cfg,bc,goals,begin_interval;
                        through=nothing,allow_be=false,observe=nothing,initial_cap=Inf,balanced=false,
                        next_cap=nothing,record_thermal=false,observe_stage=nothing)
    L = Experiment.check_layout(s,cfg)
    nk = NKWorkspace(L.neqn,s.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    lines = H2Coupling(replay_tables(lit,root),s.nz)
    stage = copy(s)
    start = s.step
    limit = Inf
    for (i,goal) in enumerate(goals)
        control = begin_interval(i)
        _clock(s) < goal || error("Non-increasing comparison clock")
        while _clock(s) < goal
            prev = copy(s)
            gm,tr,re = nk.gmres_total,lines.transfers,lines.reuses
            if record_thermal
                proposals,accepted = lines.thermal_trials,lines.thermal_accepted
            end
            cap = control ? Inf : min(limit,refinement_cap(_clock(s),goal,min(limit,s.dt_next),
                                                            cfg.solver.dt_min,true;balanced))
            if s.step == start && initial_cap != Inf
                !control && 0 < initial_cap < min(cap,s.dt_next) || error("Invalid first proposal cap")
                cap = initial_cap
            end
            timing = @timed advance_step!(s,nk,cfg,bc,L;lines,dt_cap=cap,st_g_out=stage)
            res = timing.value
            res.ok && (res.mode==:trbdf2 || (allow_be && res.mode in (:be,:be_fallback))) && _clock(prev)<_clock(s)<=goal ||
                error("Unusable step $(res.mode) after $(prev.step)")
            if control && !isequal(s,archived_cloud_state(root,cfg,start+i))
                save_checkpoint(joinpath(out,"diverged-$(s.step).h5"),s,cfg)
                error("Control diverged at $(s.step)")
            end
            (res.mode==:trbdf2) == !isnothing(res.h2.midpoint) || error("Inconsistent H2 stages")
            for balance in (res.h2.midpoint,res.h2.endpoint)
                isnothing(balance) && continue
                max(balance.relative,balance.thermal) <= cfg.solver.h2_coupling_tol ||
                    error("Unclosed line field")
            end
            budget = Experiment.radiation_budget(s,L,lines,res)
            b = refinement_energy(prev,stage,s,cfg,bc,res)
            # The stage and held-field residuals are overwritten on the next step.
            isnothing(observe_stage) || observe_stage(stage,s,L,lines,res,b)
            save_checkpoint(joinpath(out,"trial-$(s.step).h5"),s,cfg)
            isnothing(next_cap) || (limit = next_cap(prev,stage,s,res))
            isnothing(observe) || observe(s,nk)
            Experiment.append_row(joinpath(out,"radiation.csv"),budget)
            record = (;step=s.step,goal=i,time_s=s.time,time_lo_s=s.time_lo,
                dt_s=s.dt,proposal_s=prev.dt_next,cap_s=cap,next_s=s.dt_next,
                accepted_newton=res.niters,gmres=nk.gmres_total-gm,transfers=lines.transfers-tr,
                reuses=lines.reuses-re,rejected_newton=s.ctrl.n_reject_newton-prev.ctrl.n_reject_newton,
                rejected_error=s.ctrl.n_reject_err-prev.ctrl.n_reject_err,res.err_est,
                b.dE_tot,b.flux_work,b.src_net,b.imbalance,res.h2.escaped_erg,res.h2.held_erg,
                centre_K=s.T[1],centre_rho=s.rho[1],centre_xH2=s.x_chem[I_H2,1])
            if allow_be
                record = (;record...,res.mode)
            end
            if record_thermal
                record = (;record...,thermal_trials=lines.thermal_trials-proposals,
                          thermal_accepted=lines.thermal_accepted-accepted)
            end
            Experiment.append_row(joinpath(out,"sequence.csv"),record)
            Experiment.append_row(joinpath(out,"cost.csv"),(;step=s.step,wall_s=timing.time,
                compile_s=timing.compile_time,bytes=timing.bytes,peak_rss_bytes=Sys.maxrss()))
            println(record)
            flush(stdout)
            s.step==through && break
        end
        s.step==through && break
        _clock(s)==goal || error("Missed comparison clock")
    end
    isnothing(through) || s.step==through || error("Clock schedule ended before step $through")
end

# Read only clocks and durations from the other replay. Require a complete
# prefix ending at a shared target, including every intervening substep.
function accepted_clocks(path,initial,goals,through;subdivide=1,warmup=true)
    1 <= through <= length(goals) || error("Unknown target")
    times = typeof(_clock(initial))[]
    prev = _clock(initial)
    subdivide in (1,2,4) || error("Use binary subdivisions")
    index = initial.step
    i = 1
    open(path) do io
        header = split(readline(io),',')
        header[1:5] == ["step","goal","time_s","time_lo_s","dt_s"] || error("Unknown sequence")
        for line in eachline(io)
            data = split(line,',')
            step,goal = parse.(Int,data[1:2])
            t,lo,dt = parse.(Float64,data[3:5])
            step == index+1 && i==goal &&
                prev < (t,lo) <= goals[i] && Titan.State.clock_after(prev...,dt)==(t,lo) ||
                error("Invalid clock at step $step")
            index = step
            # Paired controls preserve the first interval as a warmup.
            # A single comparison clock has no such control interval.
            bins = warmup && i==1 ? 1 : subdivide
            for _ in 1:bins
                prev = Titan.State.clock_after(prev...,dt/bins)
                push!(times,prev)
            end
            prev==(t,lo) || error("Subdivision missed step $step")
            if prev==goals[i]
                i += 1
                i > through && break
            end
        end
    end
    i == through+1 || error("Incomplete sequence")
    times
end
