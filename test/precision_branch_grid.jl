# Start in a new Julia process from the managed branch checkpoint.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
using LinearAlgebra: BLAS

function grid(lit,root,out,parts)
    @assert Base.isprecompiled(Base.PkgId(Titan)) && Threads.nthreads()==BLAS.get_num_threads()==1
    @assert parts in (1,2,4)
    manifest=joinpath(root,"pin","prefix.sha256")
    stop,cfg,bc=verified_replay_context(root,manifest,1059:1064)
    @assert cfg.hydro.compensated_density && cfg.radiation.compensated_exchange
    a=archived_cloud_state(root,cfg,1059)
    t=_clock(a)
    goals=typeof(t)[]
    for i in 1060:1064
        b=archived_cloud_state(root,cfg,i)
        for _ in 1:parts
            t=Titan.State.clock_after(t...,b.dt/parts)
            push!(goals,t)
        end
        @assert t==_clock(b)
    end
    advance_window(lit,root,mkdir(out),a,cfg,bc,goals,_->parts==1;record_thermal=true)
    @assert _clock(a)==_clock(stop)
    @assert isequal(Titan.load_checkpoint(joinpath(out,"trial-$(a.step).h5")),(a,cfg))
    verify_cloud_inputs(root,manifest,1059:1064)
    println("verified grid ",parts," final step ",a.step)
end

grid(ARGS[1:3]...,parse(Int,ARGS[4]))
