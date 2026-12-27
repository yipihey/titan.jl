# Run from the root of a clean export of each tested revision.
include(abspath("scripts/graded_line_interval.jl"))

function interval(lit,root,out)
    Threads.nthreads()==1 && Experiment.BLAS.get_num_threads()==1 || error("One CPU")
    path = joinpath(root,"ck","ck_000000954.h5")
    Experiment.digest(path)=="edfb7ece2c30638130f2a356eb925b23d09164e4c258b23a6164ded98c9d35d7" ||
        error("Wrong checkpoint")
    (;cfg,bc) = Experiment.restore(root)
    tables = replay_tables(lit,cfg)
    start,c = load_checkpoint(path)
    @assert c==cfg && start.step==954 && start.nz==209
    mkdir(out)
    target = 136594465397000.
    last = evolve_interval(tables,cfg,bc,start,target,out,"both",nothing)
    prior,c = load_checkpoint(joinpath(out,"step-$(last.step-1).h5"))
    @assert c==cfg
    replay = evolve_interval(tables,cfg,bc,prior,target,out,"restart",nothing)
    @assert isequal(last,replay)
end
interval(ARGS...)
