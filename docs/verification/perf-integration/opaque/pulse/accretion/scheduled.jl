# Continue the screened trajectory at its own checkpoint just before
# Run 110's scheduled output. No reference state is used for evolution.
include("../replay.jl")

function scheduled(lit,root,dir)
    @assert Threads.nthreads()==Experiment.BLAS.get_num_threads()==1
    method[] = :opaque
    (;cfg,bc) = Experiment.restore(root)
    tables = replay_tables(lit,cfg)
    prior = joinpath(dir,"opaque")
    out = joinpath(dir,"scheduled")
    mkdir(out)
    cp(joinpath(prior,"inputs.csv"),joinpath(out,"inputs.csv"))
    for step in 5201:5420
        symlink(abspath(prior,"step-$step.h5"),joinpath(out,"step-$step.h5"))
    end
    # The shared prefix consists only of accepted trajectory records.
    function prefix(name)
        rows = readlines(joinpath(prior,name*".csv"))
        shared = rows[2:221]
        for (i,r) in enumerate(shared)
            @assert startswith(r,"both,$(5200+i),")
        end
        open(joinpath(out,name*".csv"),"w") do io
            foreach(r->println(io,r),rows[1:221])
        end
        shared
    end
    steps = prefix("steps")
    prefix("detail")
    n = sum(parse(Int,split(r,',')[9]) for r in steps)
    ali = readlines(joinpath(prior,"ali.csv"))
    open(joinpath(out,"ali.csv"),"w") do io
        foreach(r->println(io,r),ali[1:n+1])
    end
    checkpoint = joinpath(root,"ck","ck_000005421.h5")
    reference,c = load_checkpoint(checkpoint)
    @assert c==cfg && refinement_clock(reference)==(136594563667000.,0.)
    Experiment.append_row(joinpath(out,"inputs.csv"),(;step=5421,hash=Experiment.digest(checkpoint)))
    start = first_state(out,5420,cfg)
    saved = evolve_interval(tables,cfg,bc,start,reference.time,out,"both",nothing)
    @assert saved.step==5421
    resumed = first_state(out,5421,cfg)
    @assert isequal(saved,resumed)
    target = 136594571930000.
    final = evolve_interval(tables,cfg,bc,resumed,target,out,"both",nothing)
    before = first_state(out,final.step-1,cfg)
    repeated = evolve_interval(tables,cfg,bc,before,target,out,"restart",nothing)
    @assert isequal(final,repeated)
    @assert calls[]==length(iterations)
    for (i,niters) in enumerate(iterations)
        Experiment.append_row(joinpath(out,"ali.csv"),(;call=n+i,niters))
    end
end
scheduled(ARGS...)
