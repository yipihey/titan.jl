"""Time-dependent continuum transport on a fixed sphere.

Intensity is in 4πI/c units. All variables can represent deviations
from the SAME constant isotropic field, including the emissivity minus
extinction times that field. Gas properties are prescribed. No gas update.
"""
module TimeRays
using ..BezierVEF: bzcoef
using ..MeshMotion: zone_volume
using ..State: time_sum

# Divide the projected disk at each radial face. For annulus a..b and
# shell ri..ro, length is half their intersection volume / projected area.
# The mean positive z at radius r is 2/3 (u+v-uv/(u+v)), with u and v the
# positive z coordinates at a and b. Difference this without subtracting
# large path coordinates for radially thin shells.
@inline height(r,b) = sqrt((r-b)*(r+b))
function half_path(a,b,ri,ro)
    u,v = height(ro,a),height(ro,b)
    b==ro && return (2/3)*u
    x,y = height(ri,a),height(ri,b)
    d = (ro-ri)*(ro+ri)
    q = (u+v)*(x+y)
    (2/3)*d*((u*x+u*y+v*x)/q/(u+x)+(u*y+v*x+v*y)/q/(v+y))
end

struct Disk
    area::Vector{Float64}
    volume::Vector{Float64}
    length::Vector{Float64}
end

function disk(r)
    n = length(r)-1
    n>0 && iszero(first(r)) && all(isfinite,r) && all(>(0),diff(r)) ||
        throw(ArgumentError("Expected strictly increasing radial faces from zero"))
    area = [π*(r[k+1]-r[k])*(r[k+1]+r[k]) for k in 1:n]
    volume = [zone_volume(r[k],r[k+1],true) for k in 1:n]
    paths = [half_path(r[j],r[j+1],r[k],r[k+1]) for j in 1:n for k in j:n]
    for v in (area,volume,paths)
        all(x->0<x<Inf,v) || throw(ArgumentError("Invalid spherical geometry"))
    end
    Disk(area,volume,paths)
end

# The inward and outward averages are distinct, even in a turning
# shell. Storage is triangular in (impact annulus, radial shell).
struct Field{T,V<:AbstractVector{T}}
    inward::V
    outward::V
    in_lo::V
    out_lo::V
    energy::Vector{T}
    change::Vector{T}   # change of stored means, including rounding tails
    power_c::Vector{T}  # outward luminosity divided by c
end

# An accepted or extrapolated history consists of only four columns,
# with high and low parts for the two directions. Power and quadrature
# sums are recomputed when evaluating a stage.
function field(grid::Disk, history::Matrix{T}) where T
    n = length(grid.volume)
    size(history) == (length(grid.length),4) || throw(DimensionMismatch("IR history"))
    Field(eachcol(history)...,zeros(T,n),zeros(T,n),zeros(T,n+1))
end

function isotropic(grid::Disk,E)
    n = length(grid.area)
    length(E)==n && all(isfinite,E) || throw(ArgumentError("Invalid initial radiation"))
    ray = Float64[E[k] for j in 1:n for k in j:n]
    Field(ray,copy(ray),zero(ray),zero(ray),Float64.(E),zeros(n),zeros(n+1))
end

# Solve dI/ds = a(S-I) with fixed S over this path. Integrate the
# SAME solution to get the stored mean. α+γ/2 is the integral of
# the linear ramp from zero to one, i.e. 1-(1-exp(-d))/d. Reuse the
# stable small-depth Bézier series in Titan to avoid cancellation.
@inline function segment(I,S,d)
    if d<0.5
        ex,α,β,γ = bzcoef(d)
        w = α+γ/2
        return ex*I+(α+β+γ)*S, (1-w)*I+w*S, ex, α+β+γ, 1-w, w
    end
    ex = exp(-d)
    w = (1-ex)/d
    ex*I+(1-ex)*S,w*I+(1-w)*S, ex, 1-ex, w, 1-w
end

# Carry compensated primal values. Derivative lanes need only the
# derivative of the represented sum, independent of its rounding split.
@inline _store(a::Float64,b::Float64) = time_sum(a,b)
@inline _store(a,b) = (a+b,zero(a+b))

# Mean m = w*I + v*S. If the previous mean supplies most of m, form
# m-old directly, before rounding. Otherwise use m itself so a pulse
# leaving the cell does not require cancellation against the old field.
# The branch compares the two complementary weights, independent of units.
@inline function store_mean(m,I,w,v,old,lo,emit,chi,a,invh)
    retained = v*(invh/a)
    if retained>0.5
        change = w*(I-old) + v*((emit-chi*old)/a)
        return _store(old,change+retained*lo)
    end
    _store(m,retained*lo)
end

# At the inner end of a half chord let D be outgoing minus incoming.
# Two successive formal solutions give the difference at the outer end.
# Avoid subtraction of large outgoing and incoming intensities. In
# particular when exp(-d) rounds to one, the integrated source weight
# is still resolved. Sin and Sout differ because of angular history.
@inline function paired_difference(D,I,Sin,Sout,ex,weight)
    ex*D + weight*((Sout-I) + ex*(Sin-I))
end

"""Advance a prescribed medium one backward Euler step of length h = c Δt.

chi is extinction per cm and emit has units of 4πI/c per cm.
The boundary value is the incoming intensity on the exterior sphere.
Input and output angular fields must be distinct. Optional direct_c
receives the naive face differences for a rounding-error comparison.
"""
function advance!(out::Field,old::Field,g::Disk,chi,emit,h,boundary;direct_c=nothing)
    n = length(g.volume)
    0<h<Inf && isfinite(boundary) && length(chi)==length(emit)==n &&
        all(x->0<=x<Inf,chi) && all(isfinite,emit) || throw(ArgumentError("Invalid inputs"))
    old===out && throw(ArgumentError("Time levels alias"))
    for f in (old,out)
        length(f.inward)==length(f.outward)==length(f.in_lo)==length(f.out_lo)==length(g.length) &&
            length(f.energy)==length(f.change)==n && length(f.power_c)==n+1 || throw(DimensionMismatch())
    end
    fill!(out.energy,0.)
    fill!(out.change,0.)
    fill!(out.power_c,0.)
    if direct_c !== nothing
        length(direct_c)==n+1 || throw(DimensionMismatch())
        direct_c===out.power_c && throw(ArgumentError("Flux comparison aliases result"))
        fill!(direct_c,0.)
    end
    invh = inv(h)
    top = 0
    for j in 1:n
        top += n-j+1
        I = boundary
        A = g.area[j]
        for k in n:-1:j
            idx = top-(n-k)
            out.outward[idx] = I  # scratch until the returning beam arrives
            L = g.length[idx]
            a = chi[k]+invh
            S = (emit[k]+old.inward[idx]*invh)/a
            incident = I
            I,m,_,_,w,v = segment(I,S,a*L)
            out.inward[idx],out.in_lo[idx] = store_mean(m,incident,w,v,
                old.inward[idx],old.in_lo[idx],emit[k],chi[k],a,invh)
        end
        # Symmetry at the tangent point. An inward beam continues on
        # the same chord. There is no source or sink at the origin.
        D = 0.
        for k in j:n
            idx = top-(n-k)
            L = g.length[idx]
            a = chi[k]+invh
            S = (emit[k]+old.outward[idx]*invh)/a
            incident = I
            I,m,ex,weight,w,v = segment(I,S,a*L)
            incoming = out.outward[idx]
            Sin = (emit[k]+old.inward[idx]*invh)/a
            D = paired_difference(D,incoming,Sin,S,ex,weight)
            out.power_c[k+1] += A*D
            if direct_c !== nothing
                direct_c[k+1] += A*(I-incoming)
            end
            out.outward[idx],out.out_lo[idx] = store_mean(m,incident,w,v,
                old.outward[idx],old.out_lo[idx],emit[k],chi[k],a,invh)
            di = (out.inward[idx]-old.inward[idx])+(out.in_lo[idx]-old.in_lo[idx])
            do_ = (out.outward[idx]-old.outward[idx])+(out.out_lo[idx]-old.out_lo[idx])
            out.change[k] += A*L*(di+do_)
            out.energy[k] += A*L*(out.outward[idx]+out.inward[idx])
        end
    end
    out.energy ./= g.volume
    out.change ./= g.volume
    all(isfinite,out.energy) && all(isfinite,out.change) && all(isfinite,out.power_c) || error("Nonfinite transport")
    out
end

"""Recover shell energy from saved half-chord means without evolving them."""
function moments!(f::Field,g::Disk)
    fill!(f.energy,0)
    idx = 0
    for j in eachindex(g.area), k in j:length(g.volume)
        idx += 1
        f.energy[k] += g.area[j]*g.length[idx]*(f.inward[idx]+f.outward[idx])
    end
    f.energy ./= g.volume
end

# Integrate μ² over a shell intersected with one projected annulus.
# For a given impact cutoff b, the angular integral is proportional
# to ∫ (r²-b²)^(3/2)/r dr. With z²=r²-b² the primitive is the integral
# of z⁴/(z²+b²). Neighbouring annuli subtract nearly equal primitives.
# Evaluate only the requested diagnostic weights at extra precision,
# once per grid, never inside a sweep.
function pressure_weights(r,last)
    1<=last<length(r) || throw(ArgumentError("Invalid diagnostic region"))
    function cap(b,R)
        R<=b && return zero(R)
        z = height(R,b)
        b==0 ? z^3/3 : z^3/3-b^2*z+b^3*atan(z/b)
    end
    radii = BigFloat.(r[1:last+1])
    weight = zeros(last,last)
    for k in 1:last, j in 1:k
        a,b = radii[j],radii[j+1]
        lo,hi = radii[k],radii[k+1]
        x = (cap(a,hi)-cap(a,lo))-(cap(b,hi)-cap(b,lo))
        weight[k,j] = Float64((2big(π)/3)*x)
        weight[k,j]>0 || error("Unresolved pressure quadrature")
    end
    weight
end

"""Radial pressure integral in a shell for the same piecewise constant intensities."""
function pressure_integral(g,field,weight,k)
    n = length(g.volume)
    1<=k<=size(weight,1)<=n || throw(ArgumentError("Missing shell"))
    result = zero(eltype(field.energy))
    for j in 1:k
        idx = (j-1)*n - (j-1)*(j-2)÷2 + k-j+1
        result += weight[k,j]*(field.inward[idx]+field.outward[idx])
    end
    result
end

"""Unscaled shell energy residual from storage, net escape and volume exchange."""
function balance(g,out,chi,emit,h,k,change=out.change[k])
    g.volume[k]*(change+h*(chi[k]*out.energy[k]-emit[k])) +
        h*(out.power_c[k+1]-out.power_c[k])
end

# The mesh is immutable on this branch. Cache exactly one grid per task,
# keyed by every face, so no quadrature or work arrays enter a checkpoint.
struct Geometry
    r::Vector{Float64}
    disk::Disk
    weight::Matrix{Float64}
end

function geometry(r)
    cached = get(task_local_storage(),geometry,nothing)
    cached isa Geometry && cached.r == r && return cached
    grid = Geometry(copy(r),disk(r),pressure_weights(r,length(r)-1))
    task_local_storage(geometry,grid)
    grid
end

struct Stage
    grid::Geometry
    old::Matrix{Float64}
    snapshot::Bool
end

# For the midpoint, Iθ − Iold = θ Δt L(Iθ). The formal solution is
# exactly a backward Euler solve of length c θ Δt for the stage value.
# Only after convergence do we recover the full step increment.
function extrapolate!(dest,old,stage,factor)
    axes(dest)==axes(old)==axes(stage) && size(dest,2)==4 || throw(DimensionMismatch())
    for d in 1:2, i in axes(dest,1)
        o,ol = old[i,d],old[i,d+2]
        s,sl = stage[i,d],stage[i,d+2]
        hi,lo = time_sum(s,-o)
        y,err = time_sum(s,factor*hi)
        dest[i,d],dest[i,d+2] = time_sum(y,sl+err+factor*(lo+(sl-ol)))
    end
    dest
end

function endpoint!(dest,stage::Stage,trial,θ)
    stage.snapshot && throw(ArgumentError("A diagnostic cannot advance angular history"))
    0<θ<=1 || throw(ArgumentError("Need an implicit radiation stage"))
    θ == 1 ? copyto!(dest,trial) : extrapolate!(dest,stage.old,trial,(1-θ)/θ)
end

# Compute shell-averaged K/J in the presence of the isotropic bath.
# Integrating only the departures resolves small changes in pressure.
function factors!(f,geo::Geometry,field,bath)
    grid = geo.disk
    for k in eachindex(f)
        pressure = pressure_integral(grid,field,geo.weight,k)/grid.volume[k]
        f[k] = (bath/3+pressure)/(bath+field.energy[k])
    end
    f
end

# The angular sweep supplies only the traceless pressure. The scalar
# equation supplies the isotropic part, including the incident bath.
# Use the stage unknown so this dependence is inside the Newton product.
function split_factors!(f,geo::Geometry,field,energy)
    for k in eachindex(f)
        pressure = pressure_integral(geo.disk,field,geo.weight,k)/geo.disk.volume[k]
        f[k] = 1/3 + (pressure-field.energy[k]/3)/energy[k]
    end
    f
end

# Finite-volume angular equation with streaming split into its angular
# average and a zero-average part. Replace only the former by the lab
# luminosity used in the energy equation. In c-scaled units the implicit
# half-chord operator on a constant increment is χ + 1/h. This updates
# the trial history from the face powers, without reading the solved E.
function split_streaming!(field::Field,g::Disk,chi,h,lab_c)
    n = length(g.volume)
    length(chi)==n && length(lab_c)==n+1 || throw(DimensionMismatch())
    shift = similar(field.energy)
    for k in 1:n
        Δ(j) = field.power_c[j]-lab_c[j]
        shift[k] = (Δ(k+1)-Δ(k))/g.volume[k]/(chi[k]+inv(h))
    end
    idx = 0
    for j in 1:n, k in j:n
        idx += 1
        for (high,low) in ((field.inward,field.in_lo),(field.outward,field.out_lo))
            high[idx],low[idx] = _store(high[idx],low[idx]+shift[k])
        end
    end
    field.energy .+= shift
    field.change .+= shift
    copyto!(field.power_c,lab_c)
    shift
end

end
