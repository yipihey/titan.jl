# Run from the root of a clean export of each tested revision.
include(abspath("scripts/graded_line_interval.jl"))

function interval(lit,root,out,mode="default")
    Threads.nthreads() in (1,2) && Experiment.BLAS.get_num_threads()==1 || error("Expected one or two workers and serial BLAS")
    path = joinpath(root,"ck","ck_000000954.h5")
    Experiment.digest(path)=="edfb7ece2c30638130f2a356eb925b23d09164e4c258b23a6164ded98c9d35d7" ||
        error("Wrong checkpoint")
    (;cfg,bc) = Experiment.restore(root)
    tables = replay_tables(lit,cfg)
    start,c = load_checkpoint(path)
    @assert c==cfg && start.step==954 && start.nz==209
    if mode=="reuse"
        settings = Titan.Config.config_to_dict(cfg)
        @assert !get(settings["solver"],"h2_precond_reuse",false)
        settings["solver"]["h2_precond_reuse"] = true
        cfg = Titan.Config.config_from_dict(settings)
        @assert Titan.Config.config_to_dict(cfg)==settings
    elseif mode!="default"
        error("Unknown trial")
    end
    mkdir(out)
    target = 136594465397000.
    last = evolve_interval(tables,cfg,bc,start,target,out,"both",nothing)
    prior,c = load_checkpoint(joinpath(out,"step-$(last.step-1).h5"))
    @assert c==cfg
    replay = evolve_interval(tables,cfg,bc,prior,target,out,"restart",nothing)
    @assert isequal(last,replay)
end
interval(ARGS...)
