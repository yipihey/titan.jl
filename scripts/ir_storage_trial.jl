# Load with -L in an isolated mixed IR process. Keep the verified
# reference driver intact. No method or cache survives this process.
using SHA, TOML, HDF5
@assert basename(PROGRAM_FILE)=="ir_mixed_trial.jl"
const storage_files=(basename(@__FILE__),"ir_piece_storage.jl","ir_flight.jl")
const storage_hashes=Dict(f=>bytes2hex(open(sha256,joinpath(@__DIR__,f))) for f in storage_files)

# The driver defines the original angular module inside this fragment.
# Install the typed full-history path once that module exists.
function load_fragment(name::String,src::String)
    result=invoke(load_fragment,Tuple{Any,Any},name,src)
    if name=="cloud_ir_coupled.jl"
        include("ir_flight.jl")
        include("ir_piece_storage.jl")
        @eval function CT.advance!(out::CT.Field{Float64},old::CT.Field{Float64},g::CT.Disk,
                                   chi,q,h::Float64,bath;pressure=nothing,projection,kwargs...)
            # A checkpoint reconstruction uses reusable buffers. Newton
            # works on a separate compact input. Leave both unchanged.
            if isassigned(runtime) && projection isa Val{:moment} && isempty(kwargs)
                s=runtime[]
                if old===s.old || old===s.midpoint
                    return IRPieceStorage.advance!(out,old,g,chi,q,h,bath;pressure,projection=IRFlight.Cache())
                end
            end
            invoke(CT.advance!,Tuple{CT.Field,CT.Field,Any,Any,Any,Float64,Any},
                   out,old,g,chi,q,h,bath;pressure,projection,kwargs...)
        end
    end
    result
end

function trial_read(path::String,cfg,initial,contract::Dict)
    pinned("ir_mixed_trial.jl","a251d328fb9a7544c570b95a8f8221bca7ced7296fe590b0e343c00c42abb35a")
    @assert !isassigned(runtime) && isdefined(Main,:IRPieceStorage)
    source=TOML.parse(h5read(joinpath(path,"stream.h5"),"contract"))["methods"]
    if any(f->haskey(source,f),storage_files)
        merge!(contract["methods"],storage_hashes)
    end
    state=invoke(trial_read,NTuple{4,Any},path,cfg,initial,contract)
    for (file,digest) in storage_hashes
        @assert Experiment.digest(joinpath(@__DIR__,file))==digest
    end
    merge!(contract["methods"],storage_hashes)
    state
end
