# Match each independent prototype state, including the controller. No hooks.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
using LinearAlgebra: BLAS
using Titan.Config: config_to_dict, config_from_dict

function integrated_lines(lit,cases,out,mode)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    @assert mode in ("native","mid")
    root=joinpath(cases,"r96")
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    source=joinpath(cases,mode)
    initial,reference=Titan.load_checkpoint(joinpath(source,"initial.h5"))
    @assert reference.solver.h2_iteration==:secant
    d=config_to_dict(reference)
    mode=="mid" && (d["solver"]["h2_iteration"]="midpoint_secant")
    cfg=config_from_dict(d)
    @assert (reference==cfg)==(mode=="native")
    function reload(dir,n,expected)
        state,options=Titan.load_checkpoint(joinpath(dir,"trial-$n.h5"))
        @assert options==expected && state.step==n
        state
    end
    archive=joinpath(source,"series")
    count=countlines(joinpath(archive,"sequence.csv"))-1
    @assert count>=2
    clocks=[_clock(reload(archive,initial.step+i,reference)) for i in 1:count]
    mkdir(out)
    function replay(name,start,goals)
        dir=mkdir(joinpath(out,name))
        function observe(s,nk)
            @assert isequal(s,reload(archive,s.step,reference))
            @assert isequal(s,reload(dir,s.step,cfg))
        end
        advance_window(lit,root,dir,start,cfg,bc,goals,j->false;balanced=true,observe)
        for file in ("sequence.csv","radiation.csv")
            @assert read(joinpath(dir,file))==read(joinpath(source,name,file))
        end
        start
    end
    final=replay("series",copy(initial),clocks)
    resumed=reload(joinpath(out,"series"),final.step-1,cfg)
    @assert isequal(replay("restart",resumed,clocks[end:end]),final)
    println("verified integrated ",mode," through ",final.step)
end

@assert Base.isprecompiled(Base.PkgId(Titan))
integrated_lines(ARGS...)
