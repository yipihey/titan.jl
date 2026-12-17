# Compare the typed radiation option with the pinned process-local prototypes.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
using LinearAlgebra: BLAS
using Titan.Config: config_to_dict, config_from_dict

function integrated_clock(lit,root,trial,cases,out)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    start,cfg=Titan.load_checkpoint(joinpath(trial,"trial-499.h5"))
    @assert start.step==499 && cfg==Titan.load_config(joinpath(root,"config.toml"))
    @assert !cfg.radiation.reconstruct_ir
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    mkdir(out)
    for method in ("constant","shape")
        d=config_to_dict(cfg)
        @assert !haskey(d["radiation"],"reconstruct_ir")
        method=="shape" && (d["radiation"]["reconstruct_ir"]=true)
        c=config_from_dict(d)
        @assert (cfg==c)==(method=="constant")
        s=copy(start)
        target=Titan.State.clock_after(_clock(start)...,start.dt_next)
        dir=mkdir(joinpath(out,method))
        advance_window(lit,root,dir,s,c,bc,[target],i->false;balanced=true,through=500)
        ref=joinpath(cases,method,"free")
        expected,base=Titan.load_checkpoint(joinpath(ref,"trial-500.h5"))
        @assert cfg==base && isequal(s,expected)
        for file in ("sequence.csv","radiation.csv")
            @assert read(joinpath(dir,file))==read(joinpath(ref,file))
        end
        restored,saved=Titan.load_checkpoint(joinpath(dir,"trial-500.h5"))
        @assert saved==c && isequal(s,restored)
        println(method," matches")
    end
end

integrated_clock(ARGS...)
