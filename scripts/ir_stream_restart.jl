# Experimental checkpoints for the time-resolved cloud. Only save
# accepted material states and the source history needed to recover
# the active rays. A stock v2.2 restart must never see a bare state.
using SHA
using TOML

const STREAM_FORMAT="titan-stream-restart-v1"
struct LightSlab
    h::Float64
    χ::Vector{Float64}
    q::Vector{Float64}
end

function write_light_slabs(f,history)
    f["h"]=[x.h for x in history]
    for key in (:χ,:q)
        a=hcat((getproperty(x,key) for x in history)...)
        f[string(key),chunk=size(a),shuffle=(),deflate=6]=a
    end
end

function angular_digest(f)
    ctx=SHA2_256_CTX()
    for x in (f.ends,f.pieces,f.energy)
        SHA.update!(ctx,reinterpret(UInt8,x))
    end
    bytes2hex(SHA.digest!(ctx))
end

function stream_contract(root,pin,schedule,capacity,ray_rows)
    files=("cloud_ir_coupled.jl","ir_stream_restart.jl","ir_characteristics.jl","ir_weights.jl")
    project=pkgdir(Titan)
    solver=sort!([relpath(joinpath(d,f),project) for (d,_,names) in walkdir(joinpath(project,"src"))
                  for f in names if endswith(f,".jl")])
    append!(solver,("Project.toml","Manifest.toml"))
    Dict("format"=>STREAM_FORMAT,"capacity"=>capacity,"ray_rows"=>ray_rows,
         "runtime"=>Experiment.runtime_signature(),
         "pin"=>Experiment.digest(pin),"schedule"=>Experiment.digest(schedule),
         "run"=>Dict(x=>Experiment.digest(joinpath(root,x)) for x in ("boundary.toml","config.toml")),
         "methods"=>Dict(x=>Experiment.digest(joinpath(@__DIR__,x)) for x in files),
         "solver"=>Dict(x=>Experiment.digest(joinpath(project,x)) for x in solver))
end

function remember!(history,stages,radius)
    for a in stages
        # A single slab longer than any chord flushes old light before
        # projection. Several short slabs need not do so after merging.
        a.h>2radius && empty!(history)
        push!(history,LightSlab(a.h,copy(a.χ),copy(a.q)))
    end
end

function write_stream(path,st,cfg,s,history,contract)
    ispath(path) && error("Checkpoint exists")
    # Publish data and its checksum together. Temporary native files
    # are confined to the staging directory and never published.
    mktempdir(dirname(path)) do tmp
        native=joinpath(tmp,"state.h5")
        save_checkpoint(native,st,cfg)
        bytes=read(native)
        rm(native)
        folder=joinpath(tmp,"bundle")
        mkdir(folder)
        file=joinpath(folder,"stream.h5")
        h5open(file,"w") do f
            attrs(f)["format_version"]=STREAM_FORMAT
            f["contract"]=sprint(io->TOML.print(io,contract;sorted=true))
            f["native",chunk=size(bytes),deflate=6]=bytes
            f["angular_sha256"]=angular_digest(s.old)
            f["step"]=st.step
            f["bath"]=last(s.stages).bath
            write_light_slabs(f,history)
        end
        write(joinpath(folder,"sha256"),Experiment.digest(file)*"\n")
        mv(folder,path)
    end
end

function read_stream(path,cfg,initial,contract)
    file=joinpath(path,"stream.h5")
    digest=chomp(read(joinpath(path,"sha256"),String))
    digest==Experiment.digest(file) || error("Invalid checkpoint checksum")
    data=h5open(file,"r") do f
        read_attribute(f,"format_version")==STREAM_FORMAT || error("Unknown stream format")
        TOML.parse(read(f,"contract"))==contract || error("Incompatible stream contract")
        read(f)
    end
    digest==Experiment.digest(file) || error("Checkpoint changed during read")
    st,c=mktempdir() do dir
        native=joinpath(dir,"state.h5")
        write(native,data["native"])
        load_checkpoint(native)
    end
    c==cfg && st.step==data["step"] && st.r==initial.r || error("Different cloud")
    Experiment.check_layout(st,cfg)
    bath=data["bath"]
    all(==(bath),initial.E[1,:]) && iszero(initial.ir_history) || error("Invalid incident bath")
    h,χ,q=data["h"],data["χ"],data["q"]
    0<length(h)<=2st.step && size(χ)==size(q)==(st.nz,length(h)) || error("Invalid source history")
    length(h)==2st.step || first(h)>2last(st.r) || error("Incomplete light history")
    s=Stream(st.r,contract["capacity"])
    g=s.geometry.disk
    next=CT.Field(g)
    history=LightSlab[]
    for i in eachindex(h)
        x=LightSlab(h[i],χ[:,i],q[:,i])
        CT.advance!(next,s.old,g,x.χ,x.q,x.h,bath;projection=Val(:moment))
        s.capacity>0 && CT.reduce_history!(next,s.capacity)
        s.old,next=next,s.old
        push!(history,x)
    end
    angular_digest(s.old)==data["angular_sha256"] || error("Reconstructed field differs")
    projected=similar(st.ir_history)
    project!(projected,s.old)
    isequal(projected,st.ir_history) || error("Angular and material records disagree")
    st,s,history
end
