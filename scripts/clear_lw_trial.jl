# One-step sensitivity test only. Remove attenuation from both directions
# of the H₂ and HD LW pairs. Preserve transport, line transfer, the coupled
# Jacobian and controller. A normal restart must reject this output.
@assert basename(PROGRAM_FILE)=="ir_mixed_trial.jl" && length(ARGS)==7
using Titan
import Titan.AtomicData: h2_lw_shield
using ForwardDiff

const lw_clear_calls=Ref(0)
const lw_clear_dual=Ref(0)
@assert Threads.nthreads()==1
@assert 0<h2_lw_shield(1.e20,1000.)<1

# Real covers both Float64 and ForwardDiff.Dual. Keep a zero derivative
# in the same promoted scalar type for the zone and transport derivatives.
function h2_lw_shield(N::Real,T::Real)
    lw_clear_calls[]+=1
    if N isa ForwardDiff.Dual || T isa ForwardDiff.Dual
        lw_clear_dual[]+=1
    end
    one(N+T)
end
@assert h2_lw_shield(1.e20,1000.)==1
@assert ForwardDiff.derivative(N->h2_lw_shield(N,1000.),1.e20)==0

function trial_read(path::String,cfg,initial,contract)
    state=invoke(trial_read,NTuple{4,Any},path,cfg,initial,contract)
    @assert state[1].step+1==parse(Int,ARGS[6])
    contract["methods"]["clear_lw_trial.jl"]=Experiment.digest(@__FILE__)
    contract["unshielded_pair_parent"]=Experiment.digest(joinpath(path,"stream.h5"))
    lw_clear_calls[]=lw_clear_dual[]=0
    state
end

function record_work(dir::String,n,s)
    @assert lw_clear_calls[]>lw_clear_dual[]>0
    Experiment.append_row(joinpath(dir,"unshielded.csv"),
        (;step=n,calls=lw_clear_calls[],dual=lw_clear_dual[]))
    invoke(record_work,NTuple{3,Any},dir,n,s)
end
