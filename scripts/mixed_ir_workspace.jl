# Load with -L only in the pinned fixed-grid mixed integration. The
# stream owns this workspace, alongside its scratch by element type.
# No checkpoint or new process inherits any materialized ray results.
using LinearAlgebra: BLAS
using TOML, HDF5

struct RayResponse{F}
    field::F
    h::Float64
    dt1::Float64
    bath::Float64
    dt::Float64
    theta::Float64
    guess::Vector{Float64}
    chi::Vector{Float64}
    source::Vector{Float64}
    scatter::Vector{Float64}
    final_source::Vector{Float64}
    energy::Vector{Float64}
    average::Vector{Float64}
    power_c::Vector{Float64}
    pressure::Vector{Float64}
    seed::Vector{Float64}
    passes::Int
    inner::Int
end

mutable struct RayWorkspace{F}
    response::Union{Nothing,RayResponse{F}}
    requests::Int
    hits::Int
    sweeps::Int
    inner::Int
end

function ray_workspace(s)
    W=RayWorkspace{typeof(s.old)}
    get!(s.scratch,W) do
        W(nothing,0,0,0,0)
    end::W
end

# Incoming fields are immutable throughout a stage. The pinned driver
# invalidates s.source before reducing a new field, even on a retry.
# A different transport call may have changed the prepared exposure.
function matches(c::RayResponse,s,field,bath,dt,theta,guess,chi,q,scatter)
    c.field===field && s.source===field && isequal(c.h,s.prepared.h) &&
        isequal(c.dt1,s.dt1) && isequal(c.bath,bath) && isequal(c.dt,dt) &&
        isequal(c.theta,theta) && isequal(c.guess,guess) && isequal(c.chi,chi) &&
        isequal(c.source,q) && isequal(c.scatter,scatter)
end

# trial_sweep! consumes only shell moments when no history is requested.
# Preserve the source mutation and keep results private to the caller.
# Any AD input or diagnostic sink dispatches directly to the full sweep.
function transport!(s,guess::AbstractVector{Float64},bath::Float64,dt::Float64,theta::Float64,
                    chi::Vector{Float64},q::Vector{Float64},scatter::Vector{Float64},::Nothing)
    w=ray_workspace(s)
    w.requests+=1
    c=w.response
    field=theta==0.5 ? s.old : s.midpoint
    if c!==nothing && matches(c,s,field,bath,dt,theta,guess,chi,q,scatter)
        w.hits+=1
        w.sweeps+=c.passes
        w.inner+=c.inner
        copyto!(q,c.final_source)
        return (energy=copy(c.energy),average=copy(c.average),power_c=copy(c.power_c)),
               (average=copy(c.pressure),),copy(c.seed)
    end

    w.response=nothing
    before=copy(scatter_counts)
    inner=scatter_inner[]
    source=copy(q)
    out,p,seed=invoke(transport!,Tuple{Any,Any,Any,Float64,Any,Any,Any,Any,Any},
                      s,guess,bath,dt,theta,chi,q,scatter,nothing)
    passes=only(i for i in eachindex(before) if before[i]!=scatter_counts[i])
    w.response=RayResponse(field,s.prepared.h,s.dt1,bath,dt,theta,copy(guess),copy(chi),
        source,copy(scatter),copy(q),copy(out.energy),copy(out.average),copy(out.power_c),
        copy(p.average),copy(seed),passes,scatter_inner[]-inner)
    out,p,seed
end

# Bootstrap only from a verified original contract. On continuation
# the existing workspace method must match before read_stream accepts
# anything. Keep all upstream method, solver, and runtime checks intact.
function trial_read(path::String,cfg,initial,contract::Dict)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    @assert basename(PROGRAM_FILE)=="ir_mixed_trial.jl"
    pinned("ir_mixed_trial.jl","a251d328fb9a7544c570b95a8f8221bca7ced7296fe590b0e343c00c42abb35a")
    file=joinpath(path,"stream.h5")
    name=basename(@__FILE__)
    digest=Experiment.digest(@__FILE__)
    methods=TOML.parse(h5read(file,"contract"))["methods"]
    if haskey(methods,name)
        methods[name]==digest || error("Different mixed IR workspace")
        contract["methods"][name]=digest
    end
    state=invoke(trial_read,NTuple{4,Any},path,cfg,initial,contract)
    contract["methods"][name]=digest
    state
end

function record_work(dir::String,n,s)
    w=ray_workspace(s)
    Experiment.append_row(joinpath(dir,"reuse.csv"),
        (;step=n,w.requests,w.hits,w.sweeps,w.inner))
    delete!(s.scratch,typeof(w))
    invoke(record_work,NTuple{3,Any},dir,n,s)
end
