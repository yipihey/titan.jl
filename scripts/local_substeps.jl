"""Adaptive local chemistry at fixed density and radiation with
prescribed temperature or specific gas energy.

All subdivisions use the original two stages. This is an isolated
integration test. The diagnostic callback must not change solver inputs.
"""
module LocalSubsteps

import ..PrimordialTR as TR

# Use elemental reservoirs for neutral species and total positive charge
# for contributions to the electron inventory. Check free electrons
# independently because they enter collision rates directly. There are
# no absolute density floors. Both inputs are positive endpoint states.
function inventory_error(d,coarse,fine)
    H,D,He=d.nH_tot,d.nD_tot,d.nHe_tot
    q=fine[2]+fine[11]
    h,e,m,p,a,b,c,i,j,k,u,v=abs.(coarse-fine)
    max(max(h,2m,p,c,u,2v)/H,max(a,b,c)/D,max(i,j,k)/He,
        max(p,b,j,2k,u,v)/q,e/fine[2])
end

mutable struct Work
    attempts::Int
    failed::Int
    inaccurate::Int
    accepted::Int
    deepest::Int
end

struct Unresolved <: Exception
    offset::Float64
    width::Float64
    reason::Symbol
end

function trial(settings,work,z,width)
    (;x,cols)=settings
    dt=x.interval[1]*width
    y=merge(x,(interval=(dt,x.interval[2:3]...),))
    a=TR.attempt(y,cols,z,x.E,x.E;retry=true,target=settings.target)
    work.attempts+=1
    work.failed+=isnothing(a.bdf)
    a
end

function accept!(settings,work,offset,width,a)
    work.accepted+=1
    settings.record(offset,width,a)
    a.bdf.z
end

# Quadratic through the old state and the two half-step endpoints.
# Centering on the middle avoids subtracting large background densities
# from a weighted sum. No interpolated state enters a reaction rate.
function at_internal(z,mid,last)
    u=2TR.GAMMA-1
    mid+(u/2)*((last-z)+u*((last-mid)-(mid-z)))
end

function check_split(t,w)
    h=w/2
    # At the beginning of an interval, 2^-60 is exactly representable.
    # Near its end even 2^-54 can round away. Test both increments.
    h>0 && (t+h)-t==h && (t+w)-(t+h)==h || throw(Unresolved(t,w,:clock))
    h
end

# A rejected comparison may reuse its left solve as the coarse input to
# the next comparison. A refined left endpoint changes the initial state
# on the right, so the right solve must then be repeated.
function segment(settings,work,z,t,w,depth,coarse)
    work.deepest=max(work.deepest,depth)
    if !isnothing(coarse) && isnothing(settings.tolerance)
        return accept!(settings,work,t,w,coarse)
    end
    if depth==settings.maxdepth
        throw(Unresolved(t,w,isnothing(coarse) ? :stage : :comparison))
    end
    half=check_split(t,w)
    left=trial(settings,work,z,half)
    if !isnothing(coarse) && !isnothing(left.bdf)
        right=trial(settings,work,left.bdf.z,half)
        if !isnothing(right.bdf)
            error=settings.metric(settings.x.d,coarse.bdf.z,right.bdf.z)
            if settings.check_internal
                estimate=at_internal(z,left.bdf.z,right.bdf.z)
                inside=minimum(estimate)>0 ?
                    settings.metric(settings.x.d,coarse.internal,estimate) : Inf
                error=max(error,inside)
            end
            if 0<=error<=settings.tolerance
                work.deepest=max(work.deepest,depth+1)
                accept!(settings,work,t,half,left)
                return accept!(settings,work,t+half,half,right)
            end
            work.inaccurate+=1
        end
    end
    mid=segment(settings,work,z,t,half,depth+1,isnothing(left.bdf) ? nothing : left)
    other=trial(settings,work,mid,half)
    segment(settings,work,mid,t+half,half,depth+1,isnothing(other.bdf) ? nothing : other)
end

"""Return the endpoint and work per local interval. With a positive
tolerance compare one full step with two half steps, accepting the two
halves without extrapolation. Use tolerance=nothing only to measure
the effect of splitting failed steps without an accuracy check.
Offsets and widths are fractions of the input duration. The record
callback can see an incomplete prefix if integration subsequently fails.
With check_internal=true, also compare the coarse internal state to a
quadratic through the refined endpoints, using the same local tolerance.
"""
function advance(x,cols,initial;maxdepth::Int,tolerance,metric=inventory_error,target=nothing,
                 check_internal=false,record=(_,_,_)->nothing)
    maxdepth>=0 || throw(ArgumentError("Invalid subdivision depth"))
    check_internal && isnothing(tolerance) && throw(ArgumentError("Comparison tolerance required"))
    dt=x.interval[1]
    isfinite(dt) && ldexp(dt,-maxdepth)*TR.C2>0 || throw(ArgumentError("Invalid minimum step"))
    isnothing(tolerance) || 0<tolerance<Inf || throw(ArgumentError("Invalid comparison tolerance"))
    settings=(;x,cols,maxdepth,tolerance,metric,record,target,check_internal)
    work=Work(0,0,0,0,0)
    a=trial(settings,work,initial,1.)
    z=segment(settings,work,initial,0.,1.,0,isnothing(a.bdf) ? nothing : a)
    (;z,work)
end

end
