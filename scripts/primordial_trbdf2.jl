"""Local finite-rate TR-BDF2 chemistry at fixed density and temperature.
Carry both molecular ions through the same stages as the slow species.
Radiation is prescribed by the caller. The local columns use trial densities.
"""
module PrimordialTR
import ..PrimordialCell as Cell
import ..MolecularInventory as MI
using Titan.Trbdf2: GAMMA, C2, _cb
using StaticArrays

const SPECIES=(:nH,:ne,:nH2,:nHp,:nD,:nDp,:nHD,:nHe,:nHep,:nHepp,:nHm,:nH2p)
inventory(d,ions)=SVector(Cell.densities(d)...,ions.nHm,ions.nH2p)
ion_pair(z)=(nHm=z[11],nH2p=z[12])
function material(d,z)
    densities=NamedTuple{SPECIES[1:10]}(ntuple(i->z[i],10))
    merge(d,densities,(xH=z[1]/d.nH_tot,xD=z[5]/d.nD_tot))
end

# A second starting point from the positive step input. Return molecular
# ion nuclei to the neutral reservoir and count electrons from the other
# ions. Only the first ten densities are guesses. The two eliminated ions
# are recomputed at every evaluation with their original storage terms.
function atomic_guess(z)
    h,_,m,p,D,dp,hd,he,i,j,hm,mp=z
    SVector(h+hm+2mp,p+i+2j+dp,m,p,D,dp,hd,he,i,j)
end

# Balance production and loss in log space when updating trace He²⁺.
# Split signed history between the two sides. Use the physical defects
# for descent and convergence, including for this row.
function helium_direction(r,j0,dt)
    prod,loss=r.gross.He2
    lhs=r.d.nHepp/dt+loss+max(-j0,0.)/dt
    rhs=prod+max(j0,0.)/dt
    0<lhs<Inf && 0<rhs<Inf || return r
    ratio=lhs/rhs
    value=0<ratio<Inf ? log(ratio) : log(lhs)-log(rhs)
    merge(r,(raw=setindex(r.raw,value,10),))
end

# In a fixed volume, the history is linear in every number density.
# It is not a thermodynamic state. Only the trial state enters the rates.
function stage(x,cols,history,guess,dt,E,tol;polish=true,retry_from=nothing,target=nothing,
               adjacent=false,transport=false)
    trial=merge(x,(d=material(x.d,history),interval=(dt,x.interval[2:3]...),E=E))
    prior=ion_pair(history)
    function f(y)
        r=isnothing(target) ? Cell.residual(trial,cols,prior,y;both_endpoints=true) :
                              Cell.thermal_residual(trial,cols,prior,y,target)
        transport || return r
        # Reserve half the inventory tolerance for the next mass-weighted
        # mixture and density conversion. No changes to the physical rows.
        scales=r.scales
        for i in (1,2,5,8)
            scales=setindex(scales,scales[i]/2,i)
        end
        merge(r,(;scales,defects=r.raw ./ scales))
    end
    seed(y)=isnothing(target) ? y : SVector(y...,x.T)
    retried=false
    result=try
        MI.invert(f,seed(guess[SVector{10}(1:10)]),tol;polish,adjacent)
    catch err
        err isa MI.NoConvergence && retry_from!==nothing || rethrow()
        retried=true
        g=y->helium_direction(f(y),history[10],dt)
        solved=MI.invert(g,seed(atomic_guess(retry_from)),tol;polish,adjacent)
        # Return the original equations, including the dimensional He²⁺ row.
        y=Cell.densities(solved.d)
        checked=f(isnothing(target) ? y : SVector(y...,solved.T))
        MI.magnitude(checked)<=tol || throw(MI.NoConvergence(
            "retry verification",MI.magnitude(checked),argmax(abs.(checked.defects))))
        merge(solved,checked)
    end
    actual=isnothing(target) ? trial : Cell.at_temperature(trial,result.T)
    (;trial=actual,prior,result,z=inventory(result.d,result.ions),retried)
end

"""Attempt one step from z. Return a failed TR state separately so the
caller can reject a nonphysical reconstruction without changing any density.
Eγ and E₁ are prescribed at the internal and final integration clocks.
Set retry=true to retry a failed Newton solve once from the original
step inventory. This never retries a nonpositive reconstructed state.
With target=(energy=...,nn=...), constrain specific gas energy at both
rate states and solve for their temperatures. Temperature is algebraic.
"""
function attempt(x,cols,z,Eγ,E₁;tol=64eps(),polish=true,retry=false,target=nothing)
    dt=x.interval[1]
    Cell.validate(merge(x,(d=material(x.d,z),)),cols,ion_pair(z),tol)
    if !isnothing(target)
        0<x.rho<Inf && 0<=target.nn<Inf && isfinite(target.energy) ||
            throw(ArgumentError("Invalid thermodynamic input"))
    end
    for field in (Eγ,E₁)
        length(field)==x.pt.ng && all(a->isfinite(a) && a>=0,field) ||
            throw(ArgumentError("Invalid incident field"))
    end
    # yγ - y₀ = γ Δt R((yγ+y₀)/2). Solve for the actual argument
    # of the rates using the existing implicit cell equations.
    retry_from=retry ? z : nothing
    tr=try
        stage(x,cols,z,z,GAMMA*dt/2,(x.E.+Eγ)./2,tol;polish,retry_from,target)
    catch err
        err isa MI.NoConvergence || rethrow()
        return (;tr=nothing,internal=nothing,history=nothing,bdf=nothing,failure=err)
    end
    internal=tr.z+(tr.z-z)
    if !all(q->isfinite(q) && q>0,internal)
        return (;tr,internal,history=nothing,bdf=nothing,failure=nothing)
    end
    history=_cb.(internal,z)
    bdf=try
        stage(x,cols,history,internal,C2*dt,E₁,tol;polish,retry_from,target)
    catch err
        err isa MI.NoConvergence || rethrow()
        return (;tr,internal,history,bdf=nothing,failure=err)
    end
    (;tr,internal,history,bdf,failure=nothing)
end

end
