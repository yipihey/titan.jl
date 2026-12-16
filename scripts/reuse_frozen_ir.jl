# Load before ir_mixed_trial.jl. Reuse an exact frozen IR transport
# response only within one immutable angular input. Single process,
# fixed grid, one thread. No changes to the radiation or Newton tests.
using SHA
using LinearAlgebra: BLAS

# A frozen derivative evaluation in trial_sweep! passes primal copies
# of all four vectors. A non-frozen call uses a view, dual values or
# a diagnostic sink and must run the original method. No angular
# history, LU factor, tangent or checkpoint depends on this cache.
struct FrozenIR
    stream::Any
    source::Any
    bath::Float64
    dt::Float64
    theta::Float64
    guess::Vector{Float64}
    chi::Vector{Float64}
    q::Vector{Float64}
    scatter::Vector{Float64}
    end_q::Vector{Float64}
    energy::Vector{Float64}
    average::Vector{Float64}
    power_c::Vector{Float64}
    pressure::Vector{Float64}
    seed::Vector{Float64}
end

const last_ir=Ref{Union{Nothing,FrozenIR}}(nothing)
const frozen_calls=Ref(0)
const reused_calls=Ref(0)
const saved_passes=Ref(0)
const previous_passes=Ref(0)

function same_ir(c::FrozenIR,s,input,bath,dt,theta,guess,chi,q,scatter)
    c.stream===s && c.source===input && s.source===input &&
        isequal(c.bath,bath) && isequal(c.dt,dt) && isequal(c.theta,theta) &&
        isequal(c.guess,guess) && isequal(c.chi,chi) &&
        isequal(c.q,q) && isequal(c.scatter,scatter)
end

function transport!(s,guess::Vector{Float64},bath::Float64,dt::Float64,theta::Float64,
                    chi::Vector{Float64},q::Vector{Float64},scatter::Vector{Float64},::Nothing)
    frozen_calls[]+=1
    # The driver installs new fields on acceptance, reduces history
    # before the next transport and clears s.source at every change.
    input=theta==0.5 ? s.old : s.midpoint
    c=last_ir[]
    if c!==nothing && same_ir(c,s,input,bath,dt,theta,guess,chi,q,scatter)
        copyto!(q,c.end_q)
        reused_calls[]+=1
        saved_passes[]+=previous_passes[]
        # Own only the arrays used in trial_sweep!, never the reusable
        # angular scratch. Return new arrays so no caller can edit them.
        return (energy=copy(c.energy),average=copy(c.average),power_c=copy(c.power_c)),
               (average=copy(c.pressure),),copy(c.seed)
    end
    original=copy(q)
    before=copy(scatter_counts)
    out,p,seed=invoke(transport!,Tuple{Any,Any,Any,Float64,Any,Any,Any,Any,Any},s,guess,bath,dt,theta,chi,q,scatter,nothing)
    previous_passes[]=only(i for i in eachindex(before) if before[i]!=scatter_counts[i])
    last_ir[]=FrozenIR(s,input,bath,dt,theta,copy(guess),copy(chi),original,copy(scatter),
                      copy(q),copy(out.energy),copy(out.average),copy(out.power_c),copy(p.average),copy(seed))
    out,p,seed
end

function trial_read(path::String,cfg,initial,contract::Dict)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    @assert basename(PROGRAM_FILE)=="ir_mixed_trial.jl"
    pinned("ir_mixed_trial.jl","a251d328fb9a7544c570b95a8f8221bca7ced7296fe590b0e343c00c42abb35a")
    state=invoke(trial_read,Tuple{String,Any,Any,Any},path,cfg,initial,contract)
    contract["methods"][basename(@__FILE__)]=Experiment.digest(@__FILE__)
    state
end

function record_work(dir::String,n,s)
    Experiment.append_row(joinpath(dir,"reuse.csv"),
        (;step=n,calls=frozen_calls[],reused=reused_calls[],sweeps=saved_passes[]))
    frozen_calls[]=reused_calls[]=saved_passes[]=0
    last_ir[]=nothing
    invoke(record_work,NTuple{3,Any},dir,n,s)
end
