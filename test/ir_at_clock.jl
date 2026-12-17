# All alternatives are offline replays from identical angular history.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
include("exchange_ir_window.jl")
using LinearAlgebra: BLAS

function compare_clock(lit,root,trial,out,mode)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    start,cfg = Titan.load_checkpoint(joinpath(trial,"trial-499.h5"))
    stop,c = Titan.load_checkpoint(joinpath(trial,"trial-500.h5"))
    @assert start.step==499 && stop.step==500 && c==cfg==Titan.load_config(joinpath(root,"config.toml"))
    @assert Titan.State.clock_after(_clock(start)...,stop.dt)==_clock(stop)
    @assert cfg.radiation.transient_ir && cfg.radiation.matched_ir
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    mkdir(out)
    for parts in (1,2,4,8)
        targets = [Titan.State.clock_after(_clock(start)...,stop.dt*(i/parts)) for i in 1:parts]
        @assert last(targets)==_clock(stop)
        s=copy(start)
        dir=mkdir(joinpath(out,string(parts)))
        advance_window(lit,root,dir,s,cfg,bc,targets,i->false;balanced=true)
        @assert _clock(s)==_clock(stop)
        if mode=="constant" && parts==1
            @assert s.step==500 && s.dt==stop.dt && s.E==stop.E && s.ir_history==stop.ir_history
        end
    end
    # Repeat the original uncapped proposal, with all retries.
    s=copy(start)
    target=Titan.State.clock_after(_clock(start)...,start.dt_next)
    dir=mkdir(joinpath(out,"free"))
    advance_window(lit,root,dir,s,cfg,bc,[target],i->false;balanced=true,through=500)
    if mode=="constant"
        @assert isequal(s,stop)
    end
end

@assert ARGS[end] in ("constant","shape")
ARGS[end]=="shape" && HistoryTrial.install("shape")
Base.invokelatest(compare_clock,ARGS...)
