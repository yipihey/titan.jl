# Local sensitivity of the late molecular front to chemistry time accuracy.
include("../replay.jl")
function clock_trial(lit,root,out,factor)
    path = joinpath(root,"ck","ck_000004463.h5")
    @assert Experiment.digest(path)=="ca29db8555dd7608b0c96695de38d48ee50abe3c03d8e29e0d917b6167455c56"
    start,cfg = load_checkpoint(path)
    input = Experiment.restore(root)
    @assert cfg==input.cfg && start.step==4463
    tables = replay_tables(lit,cfg)
    factor in (1,4) || error("Unexpected multiplier")
    chemistry_factor[] = factor
    mkdir(out)
    target = 136594524080000.
    final = evolve_interval(tables,cfg,input.bc,start,target,out,"both",nothing)
    prior,c = load_checkpoint(joinpath(out,"step-$(final.step-1).h5"))
    @assert cfg==c
    replay = evolve_interval(tables,cfg,input.bc,prior,target,out,"restart",nothing)
    @assert isequal(final,replay)
end
clock_trial(ARGS[1:3]...,parse(Int,ARGS[4]))
