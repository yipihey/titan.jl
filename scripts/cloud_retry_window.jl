# Continuous offline trajectories from one pinned checkpoint. The free
# trial is capped only at the final clock. Never use these files in RUN.
# Use --native for the project's solver without installing the offline
# monitor or rejection trial. Bins 0 compares free histories at one clock.
# --native-series repeats the interval with fresh state and workspaces
# for each subdivision, sharing Julia compilation only. Start with 1
# so every archived state has to reproduce before refining the time grid.
# With --clock-from CLOCK_RUN CLOCK_PIN, use the unmodified solver.
# Only the output clocks come from the reference, never physical state.
# --through-step ends a shared replay after the requested accepted step,
# even inside a target interval. It never caps or modifies that step.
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

# Read only clocks and durations from the other replay. Require a complete
# prefix ending at a shared target, including every intervening substep.
function accepted_clocks(path,initial,goals,through)
    1 <= through <= length(goals) || error("Unknown target")
    times = typeof(_clock(initial))[]
    prev = _clock(initial)
    i = 1
    open(path) do io
        header = split(readline(io),',')
        header[1:5] == ["step","goal","time_s","time_lo_s","dt_s"] || error("Unknown sequence")
        for line in eachline(io)
            data = split(line,',')
            step,goal = parse.(Int,data[1:2])
            t,lo,dt = parse.(Float64,data[3:5])
            step == initial.step+length(times)+1 && i==goal &&
                prev < (t,lo) <= goals[i] && Titan.State.clock_after(prev...,dt)==(t,lo) ||
                error("Invalid clock at step $step")
            prev = (t,lo)
            push!(times,prev)
            if prev==goals[i]
                i += 1
                i > through && break
            end
        end
    end
    i == through+1 || error("Incomplete sequence")
    times
end

function window(lit,root,pin,out,start,stop,bins;clock_from=nothing,follow=nothing,through=nothing)
    0 <= start < stop && bins in (0,1,2,4) || error("Use 0 for trial or 1, 2, 4 bins")
    shared = !isnothing(clock_from)
    isnothing(through) || (shared && through>start) || error("Expected a later shared replay step")
    shared && bins < 2 && error("Shared clocks require two or four subdivisions")
    source,manifest = shared ? clock_from : (root,pin)
    verify_cloud_inputs(source,manifest,start,stop)
    shared && verify_cloud_inputs(root,pin,start,start)
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    (shared ? start : stop) <= latest.step || error("Unpublished endpoint")
    s = archived_cloud_state(root,cfg,start)
    if shared
        read(joinpath(root,"boundary.toml"))==read(joinpath(source,"boundary.toml")) ||
            error("Clock source has different boundary conditions")
        _clock(archived_cloud_state(source,cfg,start)) == _clock(s) ||
            error("Clock source has a different starting time")
    end
    goals = window_goals(source,cfg,s,stop,bins)
    if !isnothing(follow)
        shared || error("Accepted clocks require a shared schedule")
        goals = accepted_clocks(follow[1],s,goals,parse(Int,follow[2]))
    end
    L = Experiment.check_layout(s,cfg)
    nk = NKWorkspace(L.neqn,s.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    lines = H2Coupling(replay_tables(lit,root),s.nz)
    stage = copy(s)
    mkdir(out)
    if shared
        for (i,(t,lo)) in enumerate(goals)
            Experiment.append_row(joinpath(out,"targets.csv"),(;goal=i,time_s=t,time_lo_s=lo))
        end
    else
        attempt_file[] = joinpath(out,"attempts.csv")
    end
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
            s.step==through && break
        end
        s.step==through && break
        _clock(s)==goal || error("Missed comparison clock")
    end
    isnothing(through) || s.step==through || error("Clock schedule ended before step $through")
    verify_cloud_inputs(source,manifest,start,stop)
    shared && verify_cloud_inputs(root,pin,start,start)
end

if length(ARGS) in (10,12,13) && ARGS[8]=="--clock-from"
    length(ARGS)==12 && ARGS[11]!="--through-step" && error("Expected --through-step STEP")
    length(ARGS)==13 && ARGS[11]!="--follow" && error("Expected --follow SEQUENCE THROUGH_GOAL")
    follow = length(ARGS)==13 ? ARGS[12:13] : nothing
    through = length(ARGS)==12 ? parse(Int,ARGS[12]) : nothing
    window(ARGS[1:4]...,parse.(Int,ARGS[5:7])...;clock_from=ARGS[9:10],follow,through)
elseif length(ARGS)>=9 && ARGS[end]=="--native-series"
    counts = parse.(Int,ARGS[7:end-1])
    first(counts)==1 && all(n -> n in (1,2,4),counts) && all(>(0),diff(counts)) ||
        error("Start with one interval, then increase to two or four")
    start,stop = parse.(Int,ARGS[5:6])
    mkdir(ARGS[4])
    for n in counts
        window(ARGS[1:3]...,joinpath(ARGS[4],"bins-$n"),start,stop,n)
    end
elseif length(ARGS)==8 && ARGS[8]=="--native"
    window(ARGS[1:4]...,parse.(Int,ARGS[5:7])...)
elseif length(ARGS)==7
    install_trial(monitor_only=parse(Int,ARGS[7])!=0)
    Base.invokelatest(window,ARGS[1:4]...,parse.(Int,ARGS[5:7])...)
else
    error("Expected TABLES RUN PIN OUT START STOP BINS [--native | MORE_BINS... --native-series | --clock-from CLOCK_RUN CLOCK_PIN [--follow SEQUENCE THROUGH_GOAL | --through-step STEP]]")
end
