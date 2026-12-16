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
    if hasproperty(solution,:moving)
        data["moving"]=Dict(String(k)=>v for (k,v) in pairs(solution.moving))
    end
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
    solution=(;state,masses=data["masses"],start=data["step"])
    haskey(data,"moving") || return solution
    m=data["moving"]
    moving=(r=m["r"],u=m["u"],loss=m["loss"])
    (;solution...,moving)
end
