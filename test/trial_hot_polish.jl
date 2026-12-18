# An offline test only. Try the correction before refreshing the line
# field so that all transfer checks use the actual candidate.
include("probe_group_recovery.jl")

const calls = NamedTuple[]

function polish!(st,old,nk,cfg,bc,L,dt,θ,sink,status)
    check = nk.step_check
    @assert cfg.radiation.compensated_exchange
    if check === nothing || check.combined!=sink[:rad_therm]
        push!(calls,(;dt,θ,change=0.,outcome=:mode))
        return sink,status
    end
    trial = copy(st)
    tol = cfg.solver.newton_tol
    change = TS._thermal_proposal!(trial,L,dt,θ,sink[:residual],sink[:dm],sink[:cs],
        sink[:kap_E],trues(st.nz),nk.floor_mask,tol,tol-status.dmax)
    result = TS._check_thermal_trial!(st,trial,old,nk,cfg,bc,L,dt,θ,sink,status,check,change)
    outcome = result !== nothing ? :taken : change==0 ? :unchanged : :failed
    push!(calls,(;dt,θ,change,outcome))
    isnothing(result) ? (sink,status) : result
end

function trial_run(lit,root,samples,out;levels=(2,1,4))
    mkdir(out)
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    for parts in levels
        empty!(calls)
        dir = mkdir(joinpath(out,string(parts)))
        start,cfg = Titan.load_checkpoint(joinpath(samples,"initial.h5"))
        target(i) = Titan.State.clock_after(_clock(start)...,start.dt_next*(i/parts))
        goals = [target(i) for i in 1:parts]
        advance_window(lit,root,dir,start,cfg,bc,goals,_->false;record_thermal=true)
        for row in calls
            Experiment.append_row(joinpath(dir,"calls.csv"),row)
        end
        @assert _clock(start)==last(goals)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    @assert Base.isprecompiled(Base.PkgId(Titan))
    @assert BLAS.get_num_threads()==Threads.nthreads()==1 && length(ARGS)>=4
    levels = length(ARGS)==4 ? (2,1,4) : parse.(Int,ARGS[5:end])
    @assert all(ispow2,levels) && allunique(levels)
    install_probe(;apply=true)
    Base.invokelatest(trial_run,ARGS[1:4]...;levels)
end
