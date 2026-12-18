# Exact single-step control and matched compensated exchange trial.
include("compensated_exchange.jl")

function replay_single(lit,root,out,step)
    @assert Base.isprecompiled(Base.PkgId(Titan))
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    manifest=joinpath(root,"pin","prefix.sha256")
    stop,base,bc=verified_replay_context(root,manifest,step:step+1)
    start=archived_cloud_state(root,base,step)
    target=Titan.State.clock_after(_clock(start)...,start.dt_next)
    @assert stop.dt==start.dt_next && target==_clock(stop)
    mkdir(out)
    advance_window(lit,root,mkdir(joinpath(out,"baseline")),copy(start),base,bc,
                   [target],_->true;record_thermal=true)
    println("verified single control ",step+1)
    flush(stdout)
    initial,cfg=upgrade(start,base)
    save_checkpoint(joinpath(out,"initial.h5"),initial,cfg)
    state,c=Titan.load_checkpoint(joinpath(out,"initial.h5"))
    @assert isequal(state,initial) && c==cfg
    trial=mkdir(joinpath(out,"compensated"))
    advance_window(lit,root,trial,state,cfg,bc,[target],_->false;record_thermal=true)
    saved,c=Titan.load_checkpoint(joinpath(trial,"trial-$(state.step).h5"))
    @assert c==cfg && isequal(saved,state) && _clock(state)==target
    verify_cloud_inputs(root,manifest,step:step+1)
end

replay_single(ARGS[1:3]...,parse(Int,ARGS[4]))
