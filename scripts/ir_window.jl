"""Offline IR restart from an ordered history of shell coefficients.

The geometry, isotropic bath and moment projection remain fixed.
An interval records c*dt and the two coefficients actually used in the
sweep. Incoming excess and the initial excess are zero. The horizon
limits how long the reconstructed state can be used, never the timestep.
"""
module RayWindow
import ..Characteristics as CT

function validate(s,n)
    length(s.χ)==length(s.q)==n || throw(DimensionMismatch())
    0<s.h<Inf && all(x->0<=x<Inf,s.χ) && all(isfinite,s.q) ||
        throw(ArgumentError("Invalid IR interval"))
end

mutable struct Window
    current::CT.Field{Float64}
    scratch::CT.Field{Float64}
    bath::Float64
    remaining::Rational{BigInt}
end

# Bound the travel still possible after each old slab. Rounding the cut
# up can retain an extra strip. Rounding down can expose a collapsed tail.
function upper(x::Rational{BigInt})
    f=Float64(x)
    f<x ? nextfloat(f) : f
end

function horizons(history,h)
    remaining=Rational{BigInt}(h)
    cuts=Vector{Float64}(undef,length(history))
    for i in reverse(eachindex(history))
        cuts[i]=upper(remaining)
        remaining+=Rational{BigInt}(history[i].h)
    end
    cuts
end

# Replay one annulus using the same strip integration as the full sweep.
# Skip pressure and power reductions until an interval is requested.
function restore(grid,bath,history,horizon::Float64;prune=true)
    0<horizon<Inf && 0<=bath<Inf || throw(ArgumentError("Invalid window"))
    n=length(grid.volume)
    grid.turn==1:n || throw(ArgumentError("Expected one annulus per shell"))
    foreach(s->validate(s,n),history)
    compact=CT.Field(grid)
    empty!(compact.pieces)
    old,trial,left,right=ntuple(_->CT.Piece{Float64}[],4)
    ends=zeros(Int,2n)
    next=similar(ends)
    cuts=horizons(history,horizon)
    longest=maximum(grid.length)
    total=0
    for j in 1:n
        empty!(old)
        count=2*(n-j+1)
        span=(n:-1:j,j:n)
        for order in span,k in order
            L=grid.length[grid.offset[j]+k]
            push!(old,CT.Piece((L,0.),0.,0.))
        end
        for i in 1:count
            ends[i]=i
        end
        for (i,s) in enumerate(history)
            empty!(trial)
            empty!(left)
            CT.uniform!(left,s.h,0.,Inf)
            id=last=0
            for order in span,k in order
                id+=1
                L=grid.length[grid.offset[j]+k]
                CT.rectangle!(trial,right,view(old,last+1:ends[id]),left,L,s.h,
                              s.χ[k],s.q[k],bath,Val(:moment))
                next[id]=length(trial)
                last=ends[id]
                left,right=right,left
            end
            if prune && cuts[i]<longest
                empty!(old)
                CT.expose!(old,ends,trial,view(next,1:count),cuts[i])
            else
                old,trial=trial,old
                ends,next=next,ends
            end
        end
        CT.expose!(compact.pieces,view(compact.ends,total+1:total+count),old,
                   view(ends,1:count),horizon)
        total+=count
    end
    @assert total==length(compact.ends)
    # The restored strips are input to the NEXT sweep. No diagnostic of
    # the preceding step is reconstructed. Prevent false zero readings.
    for v in (compact.energy,compact.average,compact.power_c)
        fill!(v,NaN)
    end
    Window(compact,CT.Field(grid),bath,Rational{BigInt}(horizon))
end

# Charge the exact binary64 length, including increments below one ulp
# of the remaining budget. Never change the accepted input on failure.
function advance!(w::Window,interval;pressure=nothing)
    validate(interval,length(w.current.grid.volume))
    left=w.remaining-Rational{BigInt}(interval.h)
    left>=0 || throw(ArgumentError("Rebuild IR window before advancing beyond its horizon"))
    a,b=w.current,w.scratch
    CT.advance!(b,a,a.grid,interval.χ,interval.q,interval.h,w.bath;
                pressure,projection=Val(:moment))
    w.current,w.scratch=b,a
    w.remaining=left
    b
end

end
