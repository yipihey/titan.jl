# Replay an intact cold state from before either HD join. The last
# target extends the window by the last large native step before 2000 K.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
using LinearAlgebra: BLAS

function crossing(lit,root,out;match_only=false,through=nothing)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    pin=joinpath(root,"pin","prefix.sha256")
    verify_cloud_inputs(root,pin,422,451)
    cfg=Titan.load_config(joinpath(root,"config.toml"))
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    start=archived_cloud_state(root,cfg,422)
    @assert maximum(start.T)<Titan.PrimordialNet.HD_K54_JOIN_K
    limit=_clock(archived_cloud_state(root,cfg,451))
    elapsed=archived_cloud_state(root,cfg,436).dt
    goals=[limit]
    match_only || push!(goals,Titan.State.clock_after(limit...,elapsed))
    advance_window(lit,root,mkdir(out),start,cfg,bc,goals,i->false;balanced=true,through)
    verify_cloud_inputs(root,pin,422,451)
end

if length(ARGS)==4 && last(ARGS)=="--match"
    crossing(ARGS[1:3]...;match_only=true)
elseif length(ARGS)==4 && last(ARGS)=="--after"
    crossing(ARGS[1:3]...;through=500)
else
    crossing(ARGS...)
end
