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

# In a fixed volume, the history is linear in every number density.
# It is not a thermodynamic state. Only the trial state enters the rates.
function stage(x,cols,history,guess,dt,E,tol;polish=true)
    trial=merge(x,(d=material(x.d,history),interval=(dt,x.interval[2:3]...),E=E))
    prior=ion_pair(history)
    f=y->Cell.residual(trial,cols,prior,y;both_endpoints=true)
    result=MI.invert(f,guess[SVector{10}(1:10)],tol;polish)
    (;trial,prior,result,z=inventory(result.d,result.ions))
end

"""Attempt one step from z. Return a failed TR state separately so the
caller can reject a nonphysical reconstruction without changing any density.
Eγ and E₁ are prescribed at the internal and final integration clocks.
"""
function attempt(x,cols,z,Eγ,E₁;tol=64eps(),polish=true)
    dt=x.interval[1]
    Cell.validate(merge(x,(d=material(x.d,z),)),cols,ion_pair(z),tol)
    for field in (Eγ,E₁)
        length(field)==x.pt.ng && all(a->isfinite(a) && a>=0,field) ||
            throw(ArgumentError("Invalid incident field"))
    end
    # yγ - y₀ = γ Δt R((yγ+y₀)/2). Solve for the actual argument
    # of the rates using the existing implicit cell equations.
    tr=try
        stage(x,cols,z,z,GAMMA*dt/2,(x.E.+Eγ)./2,tol;polish)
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
        stage(x,cols,history,internal,C2*dt,E₁,tol;polish)
    catch err
        err isa MI.NoConvergence || rethrow()
        return (;tr,internal,history,bdf=nothing,failure=err)
    end
    (;tr,internal,history,bdf,failure=nothing)
end

end
