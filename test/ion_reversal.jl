include("ion_radhydro.jl")
include(joinpath(dirname(Base.active_project()),"scripts/ion_checkpoint.jl"))

function reversal_contract(series,root,N;inputs=(292,293))
    dir=dirname(Base.active_project())
    files=["scripts/$s.jl" for s in ("reacting_dynamics","reacting_shells","reacting_flow",
           "primordial_trbdf2","primordial_cell","molecular_inventory","hydrogen_inventory",
           "experiment","ion_checkpoint","ion_exchange","ion_transport","ion_motion","ion_line_transport")]
    for (folder,_,names) in walkdir(joinpath(dir,"src")), file in names
        endswith(file,".jl") && push!(files,relpath(joinpath(folder,file),dir))
    end
    append!(files,["Project.toml","Manifest.toml"])
    drivers=("ion_flow","ion_dynamics","ion_transport","ion_line_transport","ion_radhydro","ion_reversal")
    Dict("parts"=>N,"boundary"=>Experiment.digest(joinpath(root,"boundary.toml")),
         "solver"=>Dict(s=>Experiment.digest(joinpath(dir,s)) for s in files),
         "driver"=>Dict(s=>Experiment.digest(joinpath(@__DIR__,s*".jl")) for s in drivers),
         "inputs"=>[Experiment.digest(joinpath(series,"checkpoint-$n","stream.h5")) for n in inputs])
end

function reversal(series,root,tables,out,N,count,prior=nothing)
    contract=reversal_contract(series,root,N)
    resume=isnothing(prior) ? nothing : IonCheckpoint.read_checkpoint(prior,contract)
    function save(point)
        i=point.start
        # Retain the state on both sides of the first reversal and each
        # subsequent reference duration. Never overwrite a prior state.
        if i==1 || i==N÷2 || i%N==0 || i==count
            dir=joinpath(out,"checkpoint-$i")
            IonCheckpoint.write_checkpoint(dir,contract,point)
            @assert isequal(IonCheckpoint.read_checkpoint(dir,contract),point)
        end
    end
    radhydro(series,root,tables,out,292,N,count,0.;reuse=true,resume,save)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS) in (6,7) || error("Expected SERIES BOUNDARY TABLES NEW_OUT N LAST [CHECKPOINT]")
    reversal(ARGS[1:4]...,parse.(Int,ARGS[5:6])...,ARGS[7:end]...)
end
