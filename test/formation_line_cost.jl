# Test whether the integrated precision option reduces repeated gas solves
# at actual accuracy rejections. Use the previous state and its proposal
# before consulting the original accepted duration for any paired replay.
include("formation_line_native.jl")
include("lw_error_terms.jl")

function try_proposal(lit,root,out,state,cfg,bc,dt)
    start = _clock(state)
    next = state.step + 1
    goal = Titan.State.clock_after(start...,dt)
    @assert refinement_cap(start,goal,state.dt_next,cfg.solver.dt_min,true)==dt
    empty!(history)
    @assert isempty(peaks)
    function note(mid,b,L,lines,res,ledger)
        for (stage,row) in ((:midpoint,res.h2.midpoint),(:endpoint,res.h2.endpoint))
            Experiment.append_row(joinpath(out,"stages.csv"),
                (;stage,row.solves,row.newton,row.gmres,row.relative,row.thermal,row.predictions))
        end
    end
    mkdir(out)
    advance_window(lit,root,out,state,cfg,bc,[goal],_->false;through=next,
                   observe_stage=note,record_thermal=true)
    @assert first(history).dt==dt && last(history).dt==state.dt
    for row in history
        Experiment.append_row(joinpath(out,"peaks.csv"),row)
    end
    state
end

function cost(lit,root,out,targets...)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1 && !isempty(targets)
    pin = joinpath(root,"pin","prefix.sha256")
    mkdir(out)
    for n in targets
        step = parse(Int,n)
        stop,cfg,bc = verified_replay_context(root,pin,step-1:step)
        st = archived_cloud_state(root,cfg,step-1)
        trial = Native.Experiment.widen_storage((;st,cfg,bc),false,false;atomic_lines=true)
        @assert isequal(trial.st,st) && !cfg.solver.compensated_atomic_lines
        expected = Titan.Config.config_to_dict(cfg)
        expected["solver"]["compensated_atomic_lines"] = true
        @assert Titan.Config.config_to_dict(trial.cfg)==expected
        dir = mkdir(joinpath(out,"step$n"))
        free = try_proposal(lit,root,joinpath(dir,"free"),trial.st,trial.cfg,bc,st.dt_next)
        if _clock(free)!=_clock(stop)
            paired = try_proposal(lit,root,joinpath(dir,"paired"),copy(st),trial.cfg,bc,stop.dt)
            @assert _clock(paired)==_clock(stop)
        end
        verify_cloud_inputs(root,pin,step-1:step)
    end
end

install_error_trace()
Base.invokelatest(cost,ARGS...)
