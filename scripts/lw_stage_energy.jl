# Isolated predictor trial, loaded before the native Run 66 driver.
# Accumulate a separate direct H₂ band-energy budget in each shell.
import Titan
using Titan.Constants: C_LIGHT, K_BOLTZ, M_H
include("lw_predictor_guard.jl")
const skipped_band = Float64[]

function read_reference(path::String,cfg::Titan.TitanConfig,initial,contract::Dict)
    data=invoke(read_reference,Tuple{String,Any,Any,Dict},path,cfg,initial,contract)
    isempty(skipped_band) && iszero(predicted_dose[]) || error("Expected a fresh predictor")
    append!(skipped_band,zeros(initial.nz))
    contract["methods"][basename(@__FILE__)]=Experiment.digest(@__FILE__)
    contract["trial"]["lw_stage_energy"]=true
    data
end

# C converts the unshielded incident energy density to events per
# molecule per second. Multiplying it by c/(C J0) cancels C. Use the
# v1 integral at zero column to cover both gas and fluorescence.
function band_change(T,x2,delta_E,dt)
    10<=T<=1e4 && 0<=x2<=1 && dt>0 || return Inf
    b=sqrt(K_BOLTZ*T/M_H)/1e5
    a=8.5e-4
    J0=0.965*5e15*b+0.035*5e14*(2/a)*exp(-a)
    dt*C_LIGHT*abs(delta_E)*(x2/2)/(K_BOLTZ*T*J0)
end

function stage_budget!(test,used,increment,tol)
    all(i->0<=used[i]+increment[i]<=tol,eachindex(used,increment)) || return false
    test() || return false
    used .+= increment
    true
end

function weak_prediction(st,x,cfg::Titan.TitanConfig,bc,L,solve,out,iter,a,E,F,rel,delta)
    out==folder || return false
    tol=cfg.solver.newton_tol
    delta>tol && max(maximum(rel),a.gap)<=tol && a.failures==0 && minimum(E)>0 || return false
    @assert x.theta in (0.5,1.0) && length(skipped_band)==st.nz
    dt=x.dt/(x.theta==0.5 ? Titan.Trbdf2.GAMMA : Titan.Trbdf2.C2)
    w=_resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    # Save before the trial residual overwrites the shared workspace.
    h=Titan.PrimordialNet.I_H2
    T=copy(w.Tθ)
    x2=w.xθ[h,:]
    increments=band_change.(T,x2,E.-view(st.E,3,:),dt)
    accepted=stage_budget!(skipped_band,increments,tol) do
        invoke(weak_prediction,NTuple{13,Any},st,x,cfg,bc,L,solve,out,iter,a,E,F,rel,delta)
    end
    for k in 1:st.nz
        Experiment.append_row(joinpath(out,"stage-energy.csv"),
            (;step=st.step+1,solve,iter,k,x.theta,dt,T=T[k],x2=x2[k],
              T_old=x.old.T[k],T_trial=st.T[k],x2_old=x.old.x_chem[h,k],x2_trial=st.x_chem[h,k],
              increment=increments[k],running=skipped_band[k],accepted))
    end
    accepted
end
