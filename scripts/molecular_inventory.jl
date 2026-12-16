"""Fixed-temperature molecular inventory test for primordial gas.

This offline solve uses the existing conditional steady-state rates. It
holds protons, He ions, D species and radiation fixed. No
lithium or metal charge, transport, energy equation or state update.
"""
module MolecularInventory

import Titan.PrimordialNet as Net
using ForwardDiff, StaticArrays
using LinearAlgebra: SingularException

# d.nH and d.ne are the neutral and charge budgets before removing
# intermediates. Recompute the nonideal constants at each trial point.
function evaluate(T,d,E,b,pt,include_D,h,e)
    eq = Net.equilibrium_constants(T,d.nH2,h,d.nHp,d.nHe,d.nHep,d.nHepp,e)
    ions = Net._molecular_intermediates(T,d,h,e,eq,E,b,pt,include_D,typeof(h))
    (;nHm,nH2p) = ions
    # Keep small changes visible when h rounds to d.nH or e to d.ne.
    defects = SVector(((h-d.nH)+nHm+2nH2p)/d.nH, ((e-d.ne)+nHm-nH2p)/d.ne)
    (;h,e,ions,defects,eq)
end

# A local backward-Euler probe, holding the external column fixed while
# updating the contribution of this shell. Use all six H₂ source terms.
function coupled(T,d,E,b,pt,dt,outer,width,y)
    h,e,m = y
    trial = merge(d,(;nH2=m))
    r = evaluate(T,trial,E,b,pt,true,h,e)
    a = r.ions
    q = Net._neutral_h2(T,trial,h,e,r.eq,E,pt,outer+width*m,a.Btot,typeof(h))
    fr,nx = Net._hd_exchange(T,d.nD,d.nDp,d.nHD,h,d.nHp,m)
    source = a.R_H2_Hm+a.R_H2_H2p+q.R_H2_3b+q.R_H2_lw-fr-nx
    # Measure backward error relative to opposing fluxes. In the hot
    # core a single reaction may turn over many times within dt.
    scale = d.nH2/dt + a.R_da + a.R_ctr + q.R_3b_neu*q.nH_mol^2 +
            q.ke_d*e*m + q.c_lw_eff*E[pt.g_lw]*m +
            (Net.hd_k52(T)*d.nDp + Net.hd_k54(T)*d.nD)*m
    raw = SVector(r.defects[1]+2*(m-d.nH2)/d.nH,r.defects[2],(m-d.nH2)/dt-source)
    (;h,e,m,ions=a,raw,scale,defects=raw ./ SVector(1.,1.,scale))
end

struct NoConvergence <: Exception
    reason::String
    error::Float64
    row::Int
end
abstract type InvalidProposal <: Exception end
struct InvalidKineticScale <: InvalidProposal end
NoConvergence(reason,error)=NoConvergence(reason,error,0)

function magnitude(r)
    (;nHm,nH2p) = r.ions
    isfinite(nHm) && isfinite(nH2p) && min(nHm,nH2p)>0 || return Inf
    isfinite(r.scale) && r.scale>0 || return Inf
    maximum(abs,r.defects)
end

# Differentiate the unscaled equations in log densities. The positive
# scale for the molecular row is held constant within a Newton update.
function invert(f,y,tol;polish=false,adjacent=false)
    all(x -> isfinite(x) && x>0,y) || throw(ArgumentError("Nonpositive initial density"))
    r = f(y)
    trials=corrections=neighbours=0
    for iter in 0:64
        err = magnitude(r)
        isfinite(err) || error("Invalid molecular steady state")
        err<=tol && return (;r...,iter,trials,corrections,neighbours)
        iter==64 && throw(NoConvergence("iteration limit",err,argmax(abs.(r.defects))))
        J = ForwardDiff.jacobian(z -> f(y .* exp.(z)).raw,zero(y))
        delta = direction(J,r.raw,err,r.defects)
        a=1.
        while true
            trial=y .* exp.(-a .* delta)
            next=trial_step(f,y,trial,err)
            trials+=1
            if next===nothing && polish && a==1.
                # A tiny residual in a fast equation can dominate the update
                # of a slow species. Before backtracking, ask for zero linear
                # change in already resolved rows. Keep all Jacobian rows
                # and require the full nonlinear residual to decrease.
                rhs=ifelse.(abs.(r.defects) .<= tol,zero(eltype(y)),r.raw)
                if rhs!=r.raw
                    alt=direction(J,rhs,err,r.defects)
                    next=trial_step(f,y,y .* exp.(-alt),err)
                    trials+=1
                    corrections+=next!==nothing
                end
            end
            if next!==nothing
                r,y=next
                break
            end
            if trial==y
                # The damped log correction no longer moves any stored
                # component. At a discrete minimum along that direction,
                # test the immediately adjacent floats in each coordinate.
                # Keep the same strict descent and full convergence tests.
                adjacent || throw(NoConvergence("no descent",err,argmax(abs.(r.defects))))
                best=nothing
                bound=err
                for i in eachindex(y), v in (prevfloat(y[i]),nextfloat(y[i]))
                    candidate=trial_step(f,y,setindex(y,v,i),bound)
                    trials+=1
                    if candidate!==nothing
                        best=candidate
                        bound=magnitude(first(candidate))
                    end
                end
                isnothing(best) && throw(NoConvergence("no descent",err,argmax(abs.(r.defects))))
                r,y=best
                neighbours+=1
                break
            end
            a/=2
        end
    end
end

function direction(J,rhs,err,defects)
    delta = try
        J \ rhs
    catch ex
        ex isa SingularException || rethrow()
        throw(NoConvergence("singular Jacobian",err,argmax(abs.(defects))))
    end
    all(isfinite,delta) || throw(NoConvergence("singular Jacobian",err,argmax(abs.(defects))))
    delta
end

function kinetic_proposal(f,args...)
    try
        f(args...)
    catch ex
        # Positive trial densities can still overflow rates or fluxes.
        # Reject that proposal only. Errors at the initial state propagate.
        ex isa InvalidProposal || rethrow()
        nothing
    end
end

function trial_step(f,y,trial,err)
    trial!=y && all(isfinite,trial) && minimum(trial)>0 || return nothing
    candidate=kinetic_proposal(f,trial)
    isnothing(candidate) && return nothing
    magnitude(candidate)<err ? (candidate,trial) : nothing
end

"""Recover free H and electrons in cm⁻³, optionally advancing H₂ locally.

Only positive interior solutions are supported. Reject a missing or
singular conditional solution rather than interpreting it as zero ions.
The coupled probe expects a deuterium network and an LW group.
"""
function solve(T::Float64,d,E,b,pt; include_D::Bool, tol=64eps(), start=nothing,
               interval=nothing)
    all(x -> isfinite(x) && x>0, (T,d.nH,d.ne,tol)) ||
        throw(ArgumentError("Positive finite temperature, reservoirs and tolerance required"))
    ng = isnothing(pt) ? 0 : pt.ng
    length(E)==length(b)==ng || throw(DimensionMismatch("Inconsistent radiation groups"))
    all(x -> isfinite(x) && x>=0,E) || throw(ArgumentError("Invalid radiation energy"))
    include_D || iszero(d.nD_tot) || throw(ArgumentError("Inconsistent deuterium inventory"))
    if interval===nothing
        function fixed(y)
            r = evaluate(T,d,E,b,pt,include_D,y[1],y[2])
            (;r...,raw=r.defects,scale=1.)
        end
        return invert(fixed,SVector{2}(something(start,(d.nH,d.ne))),tol)
    end
    dt,outer,width = interval
    include_D && ng>0 && 1<=pt.g_lw<=ng && 0<dt<Inf && 0<=outer<Inf && 0<width<Inf &&
        d.nH2>0 || throw(ArgumentError("Invalid coupled inventory inputs"))
    f = y -> coupled(T,d,E,b,pt,dt,outer,width,y)
    invert(f,SVector{3}(something(start,(d.nH,d.ne,d.nH2))),tol)
end

end
