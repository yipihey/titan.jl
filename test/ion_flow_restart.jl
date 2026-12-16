# Restart the prescribed Eulerian transport just before the flow changes sign.
include("ion_flow.jl")

function identity_flow(root,N)
    dir=dirname(Base.active_project())
    files=["scripts/$s.jl" for s in ("reacting_flow","primordial_trbdf2","primordial_cell",
                                    "molecular_inventory","hydrogen_inventory")]
    for (folder,_,names) in walkdir(joinpath(dir,"src")), file in names
        endswith(file,".jl") && push!(files,relpath(joinpath(folder,file),dir))
    end
    append!(files,["Project.toml","Manifest.toml"])
    Dict("format"=>"neutral-HD-pressure-work-1","parts"=>N,
         "solver"=>Dict(s=>Experiment.digest(joinpath(dir,s)) for s in files),
         "driver"=>Experiment.digest(joinpath(@__DIR__,"ion_flow.jl")),
         "forcing"=>[Experiment.digest(joinpath(root,"checkpoint-$n","stream.h5")) for n in 292:303])
end

function save_flow(dir,identity,solution)
    (;state,masses,start)=solution
    data=Dict("step"=>start,"masses"=>masses,"cells"=>[Dict("rho"=>r.rho,"T"=>r.T,
        "energy"=>r.energy,"pressure"=>r.pressure,"z"=>collect(r.z),"totals"=>collect(r.totals))
        for r in state])
    file=joinpath(dir,"transport.toml")
    Experiment.toml(file,data)
    Experiment.toml(joinpath(dir,"latest.toml"),Dict("runtime"=>Experiment.runtime_signature(),
        "contract"=>identity,"sha256"=>Experiment.digest(file)))
end

function restore_flow(dir,identity)
    file=joinpath(dir,"transport.toml")
    meta=TOML.parsefile(joinpath(dir,"latest.toml"))
    Experiment.check_runtime(meta)
    meta["contract"]==identity || error("Different transport or forcing")
    Experiment.digest(file)==meta["sha256"] || error("Changed transport state")
    data=TOML.parsefile(file)
    state=map(data["cells"]) do r
        (rho=r["rho"],T=r["T"],energy=r["energy"],pressure=r["pressure"],
         z=SVector{12,Float64}(r["z"]),totals=SVector{4,Float64}(r["totals"]))
    end
    @assert length(state)==length(data["masses"])==100
    (;state,masses=data["masses"],start=data["step"])
end

let (root,dir,mode)=ARGS
    N=4
    identity=identity_flow(root,N)
    if mode=="save"
        mkdir(dir)
        solution=flow_replay(root,joinpath(dir,"first"),N,295)
        save_flow(dir,identity,solution)
        @assert isequal(restore_flow(dir,identity),solution)
    elseif mode=="resume"
        restart=restore_flow(dir,identity)
        flow_replay(root,joinpath(dir,"last"),N,303;restart)
    else
        error("Expected save or resume")
    end
end
