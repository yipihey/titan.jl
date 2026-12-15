"""Offline, time-resolved formal solution on Titan's fixed angular grid.

Use c*time as the time coordinate. Prescribe extinction and excess
emissivity for one physical interval. Operate on deviations from a
constant isotropic bath. No operator splitting or change to Titan.
"""
module Characteristics
using Titan.State: time_sum
using Titan.TimeRays: Disk
include("ir_weights.jl")

# A ray crossing a core segment can be twelve orders of magnitude
# shorter than the time interval at the surface. Keep the low part
# of each knot when changing from face-time to segment coordinates.
const Point = Tuple{Float64,Float64}
const origin = (0.,0.)
@inline function offset(x::Point,y::Point)
    d,e=time_sum(x[1],-y[1])
    time_sum(d,e+(x[2]-y[2]))
end
@inline span(x,y)=first(offset(x,y))

# Piecewise linear intensity. The two ends are mean ± half.
# On spatial edges the coordinate increases from downstream back
# toward upstream. On time edges it increases forward in time.
struct Piece{T}
    stop::Point
    mean::T
    half::T
end

struct Field{T}
    grid::Disk
    spacing::Float64
    # Pack profiles in sweep order. Separate vectors would each
    # retain their own largest packet count as a pulse crosses them.
    pieces::Vector{Piece{T}}
    ends::Vector{Int}
    energy::Vector{T}        # terminal shell excess
    average::Vector{T}       # space-time shell excess
    power_c::Vector{T}       # time-averaged outward power / c
    incoming::Vector{T}
    difference::Vector{T}
    left::Vector{Piece{T}}
    right::Vector{Piece{T}}
end

# A characteristic can split at a corner but never broadens. Refining
# just the two external inputs bounds all subsequent strip widths.
# The physical grid and prescribed coefficients stay unchanged.
function uniform!(dest,L,I,spacing)
    count=L<=spacing ? 1 : ceil(Int,L/spacing)
    for i in 1:count
        stop=i==count ? L : L*(i/count)
        push!(dest,Piece((stop,0.),I,zero(I)))
    end
end

function Field(g,::Type{T}=Float64;spacing=Inf) where T
    spacing>0 || throw(ArgumentError("Need positive ray spacing"))
    n=length(g.volume)
    pieces=Piece{T}[]
    ends=Int[]
    top=0
    for j in 1:n
        top+=n-j+1
        for order in (n:-1:j,j:n), k in order
            uniform!(pieces,g.length[top-(n-k)],zero(T),spacing)
            push!(ends,length(pieces))
        end
    end
    Field(g,Float64(spacing),pieces,ends,zeros(T,n),zeros(T,n),zeros(T,n+1),
          zeros(T,n),zeros(T,n),Piece{T}[],Piece{T}[])
end

# Weights for (1-u) and u against (1-exp(-x*u))/x. These are
# integrals of the same ramp as v. Use its small-depth expansion
# at the same split, including for derivatives at zero.
const NEAR = ntuple(i->1/factorial(i+2),16)
const FAR = ntuple(i->(i+1)/factorial(i+2),16)
@inline function moments(x,w,v)
    if value(x)<0.5
        return w-v,evalpoly(-x,NEAR),evalpoly(-x,FAR)
    end
    r=(w-exp(-x))/x
    r,(0.5-v)/x,(0.5-r)/x
end

# Input I(u)=a+(b-a)u, travel s(u)=t+d*u, 0≤u≤1. Return the
# outgoing mean, half the endpoint difference and the mean of
# the integral of I along the characteristics (for absorption).
# All three integrals use the exact constant-material solution.
@inline function propagate(a,b,t,d,χ,q)
    x=χ*t
    w,v,_=ray_weights(x)
    e=exp(-x)
    path=t*w
    storage=(a+b)*0.5*path+q*t*t*v
    if iszero(d)
        return e*((a+b)*0.5)+q*path,e*((b-a)*0.5),storage
    end
    y=χ*d
    wy,vy,_=ray_weights(y)
    r,p,z=moments(y,wy,vy)
    mean=e*(a*vy+b*r)+q*(path+e*d*vy)
    half=0.5*e*((b-a)+d*wy*(q-χ*b))
    storage+=d*(e*(a*p+b*z)+q*(path*0.5+e*d*p))
    mean,half,storage
end

@inline function transmit!(dest,stop,a,b,width,t,sign,χ,q,bath)
    # Reverse the strip if travel decreases. Project to a linear
    # profile preserving the integrated outgoing intensity. Restrict
    # only slopes that would make an endpoint negative in total units.
    if sign<0
        a,b=b,a
    end
    mean,half,storage=propagate(a,b,t,sign==0 ? 0. : width,χ,q)
    total=bath+mean
    total>=0 && isfinite(total) && isfinite(half) && isfinite(storage) ||
        throw(DomainError(mean,"Invalid characteristic integral"))
    slope=clamp(sign<0 ? -half : half,-total,total)
    push!(dest,Piece(stop,promote(mean,slope)...))
    width*mean,width*storage
end

# In each rectangle the rays meet the downstream face first and
# then the terminal spatial edge. For a bottom input (old profile)
# and left input (incident face history) the cuts are h and h-L.
# Translating both ends of a strip by the same distance preserves
# its measure. A cut divides the input linear profile exactly.
function edge!(top,right,input,cut,last,travel,from_old,χ,q,bath)
    start=origin
    end_energy=exit_energy=stored=change=zero(q)
    transmission=from_old ? zero(χ) : travel*first(ray_weights(χ*travel))
    for p in input
        stop=p.stop
        start<stop || error("Unresolved light path")
        a,b=p.mean-p.half,p.mean+p.half
        split=start<cut<stop
        mid=split ? a+(b-a)*(span(cut,start)/span(stop,start)) : b
        if start<cut
            last_right=min(stop,cut)
            # Right end is measured in time. Bottom strips start at
            # time zero and incident strips arrive after a fixed flight.
            point=from_old ? last_right : offset(last_right,(-travel,0.))
            t=from_old ? start[1] : travel
            flux,store=transmit!(right,point,a,mid,span(last_right,start),t,
                                 from_old ? 1 : 0,χ,q,bath)
            exit_energy+=flux
            # A strip entering and leaving within the same interval
            # contributes only its gain. Never subtract its full flux.
            change+=from_old ? flux :
                span(last_right,start)*transmission*(q-χ*((a+mid)*0.5))
            stored+=store
        end
        if stop>cut
            first_top=max(start,cut)
            # Top end is measured back from the downstream end.
            point=offset(stop,cut)
            t=from_old ? travel : span(last,stop)
            amount,store=transmit!(top,point,split ? mid : a,b,span(stop,first_top),t,
                                   from_old ? 0 : -1,χ,q,bath)
            end_energy+=amount
            if !from_old
                # The late incident strip stays inside the shell.
                change-=span(stop,first_top)*((split ? mid : a)+b)*0.5
            end
            stored+=store
        end
        start=stop
    end
    start==last || error("Incomplete input edge")
    end_energy,exit_energy,stored,change
end

function rectangle!(top,right,old,left,L,h,χ,q,bath)
    empty!(right)
    H=(h,0.)
    a,b,c,d=edge!(top,right,old,H,(L,0.),h,true,χ,q,bath)
    x,y,z,δ=edge!(top,right,left,time_sum(h,-L),H,L,false,χ,q,bath)
    last(top).stop==(L,0.) && last(right).stop==H || error("Incomplete outgoing edge")
    a+x,b+y,c+z,d+δ
end

"""Advance a fixed sphere by h = c*Δt. The old field is read-only."""
function advance!(out::Field{T},old::Field,g,χ,q,h::Float64,bath;boundary=0.,direct_c=nothing) where T
    n=length(g.volume)
    out.pieces===old.pieces && throw(ArgumentError("Aliased time levels"))
    out.grid===old.grid===g || throw(ArgumentError("Mismatched angular grids"))
    out.spacing==old.spacing || throw(ArgumentError("Mismatched ray spacing"))
    length(q)==length(χ)==length(out.energy)==length(old.energy)==n || throw(DimensionMismatch())
    0<h<Inf && 0<=bath<Inf && -bath<=boundary<Inf && all(isfinite,q) &&
        all(x->0<=x<Inf,χ) || throw(ArgumentError("Invalid medium or boundary"))
    for v in (out.energy,out.average,out.power_c)
        fill!(v,zero(T))
    end
    if direct_c!==nothing
        length(direct_c)==n+1 && direct_c!==out.power_c || throw(ArgumentError("Invalid comparison"))
        fill!(direct_c,zero(T))
    end
    left,right=out.left,out.right
    empty!(out.pieces)
    top=0
    id=last_old=0
    for j in 1:n
        top+=n-j+1
        A=g.area[j]
        empty!(left)
        incoming=convert(T,boundary)
        uniform!(left,h,incoming,out.spacing)
        incoming*=h
        difference=zero(T)
        path=0.
        for (side,order) in ((1,n:-1:j),(2,j:n)), k in order
            index=top-(n-k)
            id+=1
            input=view(old.pieces,last_old+1:old.ends[id])
            E,P,J,δ=rectangle!(out.pieces,right,input,left,
                             g.length[index],h,χ[k],q[k],bath)
            out.ends[id]=length(out.pieces)
            last_old=old.ends[id]
            out.energy[k]+=A*E
            out.average[k]+=A*(J/h)
            if side==1
                out.incoming[k]=incoming
                out.difference[k]=δ
            else
                # In a time interval longer than the entire interior
                # chord, the same illumination appears on both sides.
                # Pair its gains, starting at the turning point. For
                # disjoint intervals or a zero incident beam use the
                # two face integrals directly.
                path+=2*g.length[index]
                direct=P-out.incoming[k]
                difference=path<h && !iszero(value(out.incoming[k])) ?
                    difference+out.difference[k]+δ : direct
                out.power_c[k+1]+=A*(difference/h)
                direct_c===nothing || (direct_c[k+1]+=A*(direct/h))
            end
            incoming=P
            left,right=right,left
        end
    end
    out.energy ./= g.volume
    out.average ./= g.volume
    out
end

# A nonlinear residual only needs the moments and powers. Portions
# of the old profile beyond h cannot reach a face during this interval.
# Their characteristic lengths are all h, so both their outgoing and
# space-time integrals are affine in their input means. Collapse only
# whole pieces strictly behind the cut. Rebuild for every new old
# field or interval. Never use the reduced profile for the next step.
mutable struct Exposure
    h::Float64
    input::Field{Float64}
end
Exposure(grid::Disk;spacing=Inf)=Exposure(NaN,Field(grid;spacing))

function prepare!(prepared::Exposure,old::Field{Float64},h::Float64)
    prepared.h=NaN # never evaluate an incomplete preparation
    0<h<Inf || throw(ArgumentError("Invalid exposure duration"))
    compact=prepared.input
    compact.grid===old.grid && compact.spacing==old.spacing && compact!==old ||
        throw(ArgumentError("Mismatched exposure storage"))
    empty!(compact.pieces)
    first=1
    for (id,last) in enumerate(old.ends)
        i=first
        while i<=last && old.pieces[i].stop<(h,0.)
            i+=1
        end
        # Preserve the exact split of the strip that straddles h.
        stop=min(i,last)
        append!(compact.pieces,view(old.pieces,first:stop))
        if stop<last
            begin_tail=old.pieces[stop].stop
            point=begin_tail
            integral=0.
            for j in stop+1:last
                p=old.pieces[j]
                integral+=span(p.stop,point)*p.mean
                point=p.stop
            end
            push!(compact.pieces,Piece(point,integral/span(point,begin_tail),0.))
        end
        compact.ends[id]=length(compact.pieces)
        first=last+1
    end
    prepared.h=h
    prepared
end

struct Trial{T}
    scratch::Field{T}
end
Trial(grid::Disk,::Type{T}=Float64;spacing=Inf) where T=Trial(Field(grid,T;spacing))

function evaluate!(trial::Trial,prepared::Exposure,χ,q,bath;boundary=0.)
    f=advance!(trial.scratch,prepared.input,prepared.input.grid,χ,q,prepared.h,bath;boundary)
    (;f.energy,f.average,f.power_c)
end

end
