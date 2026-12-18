# Subdivide a verified compensated retry interval down to a chosen grid.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
using LinearAlgebra: BLAS

function refine(lit,root,case,out,parts)
    initial,cfg = Titan.load_checkpoint(joinpath(case,"initial.h5"))
    @assert cfg.radiation.compensated_exchange && ispow2(parts) && parts>=8
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    target(f) = Titan.State.clock_after(_clock(initial)...,initial.dt_next*f)
    goals = [target(i/parts) for i in 1:parts]
    for j in 1:4
        coarse,c = Titan.load_checkpoint(joinpath(case,"4","trial-$(initial.step+j).h5"))
        @assert c==cfg && _clock(coarse)==goals[j*(parts÷4)]
    end
    s = copy(initial)
    advance_window(lit,root,mkdir(out),s,cfg,bc,goals,_->false;record_thermal=true)
    @assert _clock(s)==last(goals)
end

@assert Base.isprecompiled(Base.PkgId(Titan))
@assert BLAS.get_num_threads()==Threads.nthreads()==1 && length(ARGS)==5
refine(ARGS[1:4]...,parse(Int,ARGS[5]))
