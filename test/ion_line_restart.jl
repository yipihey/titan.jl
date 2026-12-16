# Rebuild all transfer workspaces between substeps of the first reversal.
include("ion_dynamics_lines.jl")

function restart(series,root,tables,out,mode)
    N=32
    identity=identity_flow(series,N)
    dir=dirname(Base.active_project())
    identity["format"]="moving-line-power-1"
    identity["boundary"]=Experiment.digest(joinpath(root,"boundary.toml"))
    for name in ("reacting_dynamics","reacting_shells","experiment")
        file="scripts/$name.jl"
        identity["solver"][file]=Experiment.digest(joinpath(dir,file))
    end
    identity["scripts"]=Dict(name=>Experiment.digest(joinpath(@__DIR__,name*".jl"))
                            for name in ("ion_inventory_checkpoint","ion_dynamics","ion_dynamics_lines","ion_line_restart"))
    if mode=="save"
        mkdir(out)
        t=compare_lines(series,root,tables,joinpath(out,"first"),N,4)
        save_flow(out,identity,t)
        @assert isequal(restore_flow(out,identity),t)
    elseif mode=="resume"
        resume=restore_flow(out,identity)
        @assert resume.start==4
        compare_lines(series,root,tables,joinpath(out,"last"),N,8;resume)
    else
        error("Expected save or resume")
    end
end
restart(ARGS...)
