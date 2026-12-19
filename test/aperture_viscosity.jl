# Offline sensitivity at a velocity reversal. Reuse the paired replay driver
# without installing any replacement for density reconstruction.
include("formation_density.jl")

function viscosity_settings(name,cfg)
    @assert cfg.hydro.av_zone==2 && cfg.hydro.cq1==0 && cfg.hydro.cq2==1
    name in ("control","reference") && return cfg
    @assert name in ("short","half")
    data = Titan.Config.config_to_dict(cfg)
    data["hydro"]["av_zone"] = cfg.hydro.av_zone/2
    Titan.Config.config_from_dict(data)
end

if abspath(PROGRAM_FILE)==@__FILE__
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    cases = (("control",false,1),("short",false,1),("reference",false,2),("half",false,2))
    replay_density(ARGS[1:3]...,parse(Int,ARGS[4]);cases,settings=viscosity_settings)
end
