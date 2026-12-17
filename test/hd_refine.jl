# Start a new Julia process with a fresh solver workspace. Replay the
# first capped step. Separately test the full native proposal and
# subdivisions of that same proposal without a remote target clock.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
using LinearAlgebra: BLAS

function refine_join(lit,root,trial,out)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    pin=joinpath(root,"pin","prefix.sha256")
    verify_cloud_inputs(root,pin,422,451)
    cfg=Titan.load_config(joinpath(root,"config.toml"))
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    limit=_clock(archived_cloud_state(root,cfg,451))
    start,c=Titan.load_checkpoint(joinpath(trial,"trial-436.h5"))
    @assert c==cfg && start.step==436 && maximum(start.T)<2000 && _clock(start)<limit
    mkdir(out)
    dir=mkdir(joinpath(out,"restart"))
    advance_window(lit,root,dir,copy(start),cfg,bc,[limit],i->false;balanced=true,through=437)
    @assert isequal(Titan.load_checkpoint(joinpath(trial,"trial-437.h5")),
                    Titan.load_checkpoint(joinpath(dir,"trial-437.h5")))
    stop=Titan.State.clock_after(_clock(start)...,start.dt_next)
    @assert stop>limit
    for parts in (1,2,4)
        targets=[Titan.State.clock_after(_clock(start)...,start.dt_next*(i/parts)) for i=1:parts]
        @assert last(targets)==stop
        dir=mkdir(joinpath(out,string(parts)))
        advance_window(lit,root,dir,copy(start),cfg,bc,targets,i->false;balanced=true)
    end
    verify_cloud_inputs(root,pin,422,451)
end

refine_join(ARGS...)
