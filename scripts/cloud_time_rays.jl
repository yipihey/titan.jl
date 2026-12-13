"""Independent time-dependent continuum transport on a fixed sphere.

Intensity is in 4πI/c units. All variables can represent deviations
from the SAME constant isotropic field, including the emissivity minus
extinction times that field. Gas properties are prescribed. No gas update.
"""
module CloudTimeRays
using Titan.BezierVEF: bzcoef
using Titan.MeshMotion: zone_volume
using Titan.State: time_sum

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
struct Field
    inward::Vector{Float64}
    outward::Vector{Float64}
    in_lo::Vector{Float64}
    out_lo::Vector{Float64}
    energy::Vector{Float64}
    change::Vector{Float64}   # change of stored means, including rounding tails
    power_c::Vector{Float64}  # outward luminosity divided by c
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

# Mean m = w*I + v*S. If the previous mean supplies most of m, form
# m-old directly, before rounding. Otherwise use m itself so a pulse
# leaving the cell does not require cancellation against the old field.
# The branch compares the two complementary weights, independent of units.
@inline function store_mean(m,I,w,v,old,lo,emit,chi,a,invh)
    retained = v*(invh/a)
    if retained>0.5
        change = w*(I-old) + v*((emit-chi*old)/a)
        return time_sum(old,change+retained*lo)
    end
    time_sum(m,retained*lo)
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
    result = 0.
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
end
