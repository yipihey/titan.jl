# Matched physical clocks following a rejected hot-core step.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
using LinearAlgebra: BLAS
using Titan.Config: config_to_dict, config_from_dict

function compare_hot_retry(lit,root,out,number)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    base=Titan.load_config(joinpath(root,"config.toml"))
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    @assert base.radiation.matched_ir && !base.radiation.reconstruct_ir
    n=parse(Int,number)
    start=archived_cloud_state(root,base,n)
    half=archived_cloud_state(root,base,n+1)
    stop=archived_cloud_state(root,base,n+2)
    @assert half.dt==stop.dt==start.dt_next/2
    target(f)=Titan.State.clock_after(_clock(start)...,start.dt_next*f)
    @assert target(.5)==_clock(half) && target(1.)==_clock(stop)
    mkdir(out)
    for mode in ("constant","shape")
        dir=mkdir(joinpath(out,mode))
        settings=config_to_dict(base)
        @assert !haskey(settings["radiation"],"reconstruct_ir")
        mode=="shape" && (settings["radiation"]["reconstruct_ir"]=true)
        cfg=config_from_dict(settings)
        @assert (cfg==base)==(mode=="constant")
        save_checkpoint(joinpath(dir,"initial.h5"),start,cfg)
        restored,c=Titan.load_checkpoint(joinpath(dir,"initial.h5"))
        @assert isequal(start,restored) && c==cfg
        for parts in (1,2,4)
            run=mkdir(joinpath(dir,string(parts)))
            s=copy(start)
            goals=[target(j/parts) for j in 1:parts]
            advance_window(lit,root,run,s,cfg,bc,goals,j->false;balanced=true)
            @assert _clock(s)==_clock(stop)
            endstate,c=Titan.load_checkpoint(joinpath(run,"trial-$(s.step).h5"))
            @assert isequal(s,endstate) && c==cfg
            println("verified ",mode," ",parts)
            flush(stdout)
        end
    end
end

@assert Base.isprecompiled(Base.PkgId(Titan))
compare_hot_retry(ARGS...)
