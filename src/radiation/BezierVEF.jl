"""
Single generic Float64 / ForwardDiff.Dual monotone quadratic Bézier formal solution
for Variable Eddington Factors (f_edd = K/J, h_edd = H/J, boundary factors g_in, g_out).

Implements de la Cruz Rodríguez & Piskunov (2013, ApJ 764, 33) DELO-Bézier with
Fritsch-Butland harmonic slopes, 15th-order Taylor coefficients for small optical depth,
and domain-safe `_sqrtdom` ray geometry. Values and ForwardDiff derivatives use
the same ray geometry and angular integration.
"""
module BezierVEF

using ForwardDiff: Dual, value, partials
using ..Constants: TITAN_MAX_SLOTS, titan_slot

# 15th-order Taylor coefficients for Bézier integration (d < 0.5, truncation < 1e-18)
const BZA = (0.0, 1/3, -1/12, 1/60, -1/360, 1/2520, -1/20160, 1/181440,
             -1/1814400, 1/19958400, -1/239500800, 1/3113510400,
             -1/43589145600, 1/653837184000, -1/10461394944000, 1/177843714048000)
const BZB = (0.0, 1/3, -1/4, 1/10, -1/36, 1/168, -1/960, 1/6480,
             -1/50400, 1/443520, -1/4354560, 1/47174400,
             -1/558835200, 1/7185024000, -1/99632332800, 1/1482030950400)
const BZG = (0.0, 1/3, -1/6, 1/20, -1/90, 1/504, -1/3360, 1/25920,
             -1/226800, 1/2217600, -1/23950080, 1/283046400,
             -1/3632428800, 1/50295168000, -1/747242496000, 1/11856247603200)

# 8-point Gauss-Legendre quadrature on [0, 1] for planar formal solution
const GL8_MU = (
    0.019855071751231884, 0.10166676129318663, 0.23723379504183550, 0.40828267875217510,
    0.59171732124782490,  0.76276620495816450, 0.89833323870681340, 0.98014492824876810,
)
const GL8_W = (
    0.05061426814518813, 0.11119051722668724, 0.15685332293894364, 0.18134189168918100,
    0.18134189168918100, 0.15685332293894364, 0.11119051722668724, 0.05061426814518813,
)

@inline _sqrtdom(x) = value(x) < 0.0 ? x * NaN : sqrt(x)

@inline function _qd(a::Float64, d::Float64)
    return a / d
end

@inline function _qd(a::Dual{Tg,V,N}, d::Dual{Tg,V,N}) where {Tg,V,N}
    av, dv = value(a), value(d)
    q = av / dv
    return Dual{Tg}(q, (partials(a) - q * partials(d)) / dv)
end

@inline function _qd(a::Dual{Tg,V,N}, d::Float64) where {Tg,V,N}
    return a / d
end

@inline function _qd(a::Float64, d::Dual{Tg,V,N}) where {Tg,V,N}
    dv = value(d)
    q = a / dv
    return Dual{Tg}(q, -q * partials(d) / dv)
end

@inline _horner(x, c::Tuple) = _horner_step(x, c...)
@inline _horner_step(x, c0) = zero(x) + c0
@inline _horner_step(x, c0, cs...) = c0 + x * _horner_step(x, cs...)

"""Integration coefficients `(e^-d, α, β, γ)` for quadratic Bézier source over optical depth `d`."""
@inline function bzcoef(d)
    ex = exp(-d)
    if value(d) < 0.5
        return (ex, _horner(d, BZA), _horner(d, BZB), _horner(d, BZG))
    end
    d2 = d * d
    return (ex,
            (2.0 + d2 - 2.0 * d - 2.0 * ex) / d2,
            (2.0 - (2.0 + 2.0 * d + d2) * ex) / d2,
            (2.0 * d - 4.0 + (2.0 * d + 4.0) * ex) / d2)
end

@inline function _bzyp(sf, dtau, k::Int)
    hm = 0.5 * (dtau[k - 1] + dtau[k])
    hp = 0.5 * (dtau[k] + dtau[k + 1])
    # Coincident optical nodes have no resolved slope.
    (iszero(value(hm)) || iszero(value(hp))) && return zero(hm)
    dm = (sf[k] - sf[k - 1]) / hm
    dp = (sf[k + 1] - sf[k]) / hp
    ((value(dm) > 0.0 && value(dp) > 0.0) || (value(dm) < 0.0 && value(dp) < 0.0)) || return zero(dm)
    al = (1.0 + hp / (hp + hm)) / 3.0
    return dm * _qd(dp, al * dp + (1.0 - al) * dm)
end

"""
Construct half-zone monotone quadratic Bézier source segments `(sl, cl, sr)` of length `2*nz`
from zone-centre source values `sf[1:nz]` and optical depths `dtau[1:nz]`.
Layer `2k - 1` is the inner half of zone `k`, layer `2k` is the outer half of zone `k`.
"""
function bezier_layers!(sl::AbstractVector{T}, cl::AbstractVector{T}, sr::AbstractVector{T},
                        sf::AbstractVector{T}, dtau::AbstractVector{T}, nz::Int) where {T<:Real}
    @inbounds for i in 1:(nz - 1)
        hi = 0.5 * (dtau[i] + dtau[i + 1])
        Si = sf[i]
        Sj = sf[i + 1]
        c = if i > 1 && i + 1 < nz
            0.5 * ((Si + 0.5 * hi * _bzyp(sf, dtau, i)) + (Sj - 0.5 * hi * _bzyp(sf, dtau, i + 1)))
        elseif i > 1
            Si + 0.5 * hi * _bzyp(sf, dtau, i)
        elseif i + 1 < nz
            Sj - 0.5 * hi * _bzyp(sf, dtau, i + 1)
        else
            0.5 * (Si + Sj)
        end
        lo, up = value(Si) <= value(Sj) ? (Si, Sj) : (Sj, Si)
        c = value(c) < value(lo) ? lo : (value(c) > value(up) ? up : c)
        # Neither half-layer contributes when both are transparent.
        t = iszero(value(hi)) ? zero(hi) : dtau[i] / (dtau[i] + dtau[i + 1])
        u = 1.0 - t
        Bt = u * u * Si + 2.0 * t * u * c + t * t * Sj
        Q  = u * Si + t * c
        R  = u * c + t * Sj
        li = 2 * i - 1
        sl[li + 1] = Si; cl[li + 1] = Q; sr[li + 1] = Bt
        sl[li + 2] = Bt; cl[li + 2] = R; sr[li + 2] = Sj
    end
    @inbounds begin
        sl[1] = sf[1]; cl[1] = sf[1]; sr[1] = sf[1]
        sl[2 * nz] = sf[nz]; cl[2 * nz] = sf[nz]; sr[2 * nz] = sf[nz]
    end
    return nothing
end

struct _BezierWS{T}
    dtau::Vector{T}
    sf::Vector{T}
    sl::Vector{T}
    cl::Vector{T}
    sr::Vector{T}
    Im_p::Vector{T}
    Ip_p::Vector{T}
    J_z::Vector{T}
    K_z::Vector{T}
    J_i::Vector{T}
    H_i::Vector{T}
    rp::Vector{T}
    p::Vector{T}
    Im::Vector{T}
    Ip::Vector{T}
    exb::Matrix{T}
    alb::Matrix{T}
    beb::Matrix{T}
    gab::Matrix{T}
    xmu::Matrix{T}
    Im_node::Matrix{T}
end

function _BezierWS(::Type{T}, nz::Int, ncor::Int) where {T}
    nl = 2 * nz
    nang = length(GL8_MU)
    nmax_ray = ncor + nl + 1
    return _BezierWS{T}(
        Vector{T}(undef, nz), Vector{T}(undef, nz),
        Vector{T}(undef, nl), Vector{T}(undef, nl), Vector{T}(undef, nl),
        Vector{T}(undef, nang), Vector{T}(undef, nang),
        Vector{T}(undef, nz), Vector{T}(undef, nz),
        Vector{T}(undef, nz + 1), Vector{T}(undef, nz + 1),
        Vector{T}(undef, nl + 1),
        Vector{T}(undef, nmax_ray), Vector{T}(undef, nmax_ray), Vector{T}(undef, nmax_ray),
        Matrix{T}(undef, nmax_ray, nl), Matrix{T}(undef, nmax_ray, nl),
        Matrix{T}(undef, nmax_ray, nl), Matrix{T}(undef, nmax_ray, nl),
        Matrix{T}(undef, nmax_ray, nl + 1), Matrix{T}(undef, nmax_ray, nl + 1),
    )
end

const _SLOT_BEZIER_WS = [Dict{Tuple{DataType,Int,Int},Any}() for _ in 1:TITAN_MAX_SLOTS]

function _bezier_ws(::Type{T}, nz::Int, ncor::Int) where {T}
    s = titan_slot()
    d = s > 0 ? (@inbounds _SLOT_BEZIER_WS[s]) :
        get!(() -> Dict{Tuple{DataType,Int,Int},Any}(), task_local_storage(), :titan_bezier_ws)::Dict{Tuple{DataType,Int,Int},Any}
    key = (T, nz, ncor)
    ws = get(d, key, nothing)
    if ws === nothing
        ws = _BezierWS(T, nz, ncor)
        d[key] = ws
    end
    return ws::_BezierWS{T}
end

# Along a ray from its innermost point to the wall, integrate the
# sources delivered to each end with zero incident intensity. For a
# reflecting inner end, the unknown incident intensity at the outer
# wall satisfies I = outward + transmission*(inward + transmission*I).
function _mirror_incident(depth, layers, sl, cl, sr, inner_reflect, I_in)
    outward = inward = tau = zero(I_in)
    transmission = one(I_in)
    @inbounds for l in layers
        d = depth(l)
        ex, al, be, ga = bzcoef(d)
        outward = ex * outward + al * sr[l] + be * sl[l] + ga * cl[l]
        inward += transmission * (al * sl[l] + be * sr[l] + ga * cl[l])
        transmission *= ex
        tau += d
    end
    inner_reflect || return outward + transmission * I_in
    # An entirely transparent closed ray has no prescribed intensity.
    # Take the unforced homogeneous solution. expm1 resolves thin paths
    # even when transmission rounds to one.
    iszero(value(tau)) && return zero(I_in)
    return _qd(outward + transmission * inward, -expm1(-2 * tau))
end

# Integral of μ I(μ) over [lo,hi] for linearly interpolated intensity.
# A linear dipole is the first-order response of a transparent uniform
# sphere. Applying the trapezoid rule to μ I biases the first face even
# as the number of radial shells increases.
@inline _linear_flux(hi,lo,a,b) = (hi-lo)/6 * ((2hi+lo)*a + (hi+2lo)*b)

@inline function _ray_depth(rp, p, chi_R, j, l, nc)
    rl, rl1 = rp[l], rp[l + 1]
    xjl = j == nc + l ? zero(rl) : _sqrtdom(rl * rl - p[j] * p[j])
    xjl1 = _sqrtdom(rl1 * rl1 - p[j] * p[j])
    return chi_R[(l + 1) >> 1] * (xjl1 - xjl), xjl
end

"""
Compute centre K/J, interface H/J and hemisphere flux factors for one
radiation group. Supply interface radii (cm), volume extinction (cm⁻¹)
and zone source functions. Each reflecting wall returns the intensity
at the same |μ| and ignores its external intensity. Otherwise `I_in`
and `I_out` specify isotropic incidence. Set `spherical=false` for a slab.
"""
function bezier_eddfac!(f_edd::AbstractVector{T}, h_edd::AbstractVector{T},
                        r::AbstractVector{T}, chi_R::AbstractVector{T}, sf_in::AbstractVector{T};
                        I_in::T = zero(T), I_out::T = zero(T),
                        inner_reflect::Bool = true, outer_reflect::Bool = false,
                        spherical::Bool = true,
                        ncor::Int = 4) where {T<:Real}
    nz = length(chi_R)
    nl = 2 * nz
    ws = _bezier_ws(T, nz, max(ncor, 0))
    dtau = ws.dtau; sf = ws.sf; sl = ws.sl; cl = ws.cl; sr = ws.sr

    # A reflecting wall has angle-dependent incidence and no external bath.
    outer_reflect && (I_out = zero(T))
    @inbounds for k in 1:nz
        dtau[k] = chi_R[k] * (r[k + 1] - r[k])
        sf[k]   = sf_in[k] - I_out
    end
    bezier_layers!(sl, cl, sr, sf, dtau, nz)

    if !spherical
        # --- Planar 8-angle Gauss-Legendre formal solution ---
        nang = length(GL8_MU)
        Im = ws.Im_p; Ip = ws.Ip_p
        J_z = ws.J_z; K_z = ws.K_z; J_i = ws.J_i; H_i = ws.H_i
        fill!(J_z, zero(T)); fill!(K_z, zero(T)); fill!(J_i, zero(T)); fill!(H_i, zero(T))

        # Inward sweep from outer boundary (index nz+1) to inner boundary (index 1)
        @inbounds for a in 1:nang
            w = 0.5 * GL8_W[a]
            mu = GL8_MU[a]
            Im[a] = outer_reflect ? _mirror_incident(
                l -> 0.5 * dtau[(l + 1) >> 1] / mu, 1:nl, sl, cl, sr, inner_reflect, I_in) : zero(T)
            J_i[nz + 1] += w * Im[a]
            H_i[nz + 1] -= w * mu * Im[a]
        end
        @inbounds for k in nz:-1:1
            dt_half = 0.5 * dtau[k]
            l_out = 2 * k
            l_in  = 2 * k - 1
            for a in 1:nang
                mu = GL8_MU[a]
                w  = 0.5 * GL8_W[a]
                # Outer half-zone (interface k+1 -> centre k)
                ex, al, be, ga = bzcoef(dt_half / mu)
                Ic = ex * Im[a] + al * sl[l_out] + be * sr[l_out] + ga * cl[l_out]
                J_z[k] += w * Ic
                K_z[k] += w * mu * mu * Ic
                # Inner half-zone (centre k -> interface k)
                Ii = ex * Ic + al * sl[l_in] + be * sr[l_in] + ga * cl[l_in]
                Im[a] = Ii
                J_i[k] += w * Ii
                H_i[k] -= w * mu * Ii
            end
        end

        # Inner boundary condition for outward sweep
        @inbounds for a in 1:nang
            Ip[a] = inner_reflect ? Im[a] : (I_in - I_out)
            w = 0.5 * GL8_W[a]
            mu = GL8_MU[a]
            J_i[1] += w * Ip[a]
            H_i[1] += w * mu * Ip[a]
        end

        # Outward sweep from inner boundary (1) to outer boundary (nz+1)
        @inbounds for k in 1:nz
            dt_half = 0.5 * dtau[k]
            l_in  = 2 * k - 1
            l_out = 2 * k
            for a in 1:nang
                mu = GL8_MU[a]
                w  = 0.5 * GL8_W[a]
                ex, al, be, ga = bzcoef(dt_half / mu)
                Ic = ex * Ip[a] + al * sr[l_in] + be * sl[l_in] + ga * cl[l_in]
                J_z[k] += w * Ic
                K_z[k] += w * mu * mu * Ic
                Io = ex * Ic + al * sr[l_out] + be * sl[l_out] + ga * cl[l_out]
                Ip[a] = Io
                J_i[k + 1] += w * Io
                H_i[k + 1] += w * mu * Io
            end
        end

        # Boundary Eddington flux factors g_in (inward/left), g_out (outward/right) on total
        # non-negative hemispherical intensity I⁺ = I_exc⁺ + I_out (prevents zero-crossing poles
        # when I_exc changes sign across μ while reproducing exact 0.5 isotropic & free-streaming limits).
        s0_out = zero(T); s1_out = zero(T)
        s0_in  = zero(T); s1_in  = zero(T)
        @inbounds for a in 1:nang
            w = GL8_W[a]; mu = GL8_MU[a]
            s0_out += w * Ip[a]; s1_out += w * mu * Ip[a]
            s0_in  += w * Im[a]; s1_in  += w * mu * Im[a]
        end
        s0_out_t = s0_out + I_out; s1_out_t = s1_out + 0.5 * I_out
        s0_in_t  = s0_in  + I_out; s1_in_t  = s1_in  + 0.5 * I_out
        g_out = value(s0_out_t) > 1e-300 ? _qd(s1_out_t, s0_out_t) : T(0.5)
        g_in  = value(s0_in_t)  > 1e-300 ? _qd(s1_in_t,  s0_in_t)  : T(0.5)

        # Add back isotropic background I_out: J_tot = J_exc + I_out, K_tot = K_exc + I_out/3, H_tot = H_exc
        @inbounds for k in 1:nz
            Jt = J_z[k] + I_out
            Kt = K_z[k] + I_out / 3.0
            f_edd[k] = abs(value(Jt)) > 1e-300 ? _qd(Kt, Jt) : T(1.0 / 3.0)
        end
        @inbounds for j in 1:(nz + 1)
            Jt = J_i[j] + I_out
            h_edd[j] = abs(value(Jt)) > 1e-300 ? _qd(H_i[j], Jt) : zero(T)
        end
        return (g_in = g_in, g_out = g_out)
    end

    # --- Spherical tangent-ray formal solution (μ = 2) ---
    # Half-zone radial nodes: rp[1..nl+1], odd indices = interfaces, even = zone centres
    rp = ws.rp
    @inbounds for k in 1:nz
        l = 2 * k - 1
        rp[l]     = r[k]
        rp[l + 1] = 0.5 * (r[k] + r[k + 1])
    end
    rp[nl + 1] = r[nz + 1]

    # Impact parameters: ncor core rays inside r[1] + tangent rays to every radial node rp[1..nl+1]
    has_core = value(rp[1]) > 0.0
    nc = has_core ? ncor : 0
    nray = nc + (nl + 1)
    p = ws.p
    @inbounds for j in 1:nc
        p[j] = T(j - 1) * rp[1] / T(nc)
    end
    @inbounds for j in 1:(nl + 1)
        p[nc + j] = rp[j]
    end

    # Precompute layer Bézier factors and cosines for both inward & outward sweeps
    Im = ws.Im; Ip = ws.Ip
    @inbounds for j in 1:nray
        Im[j] = zero(T)
        Ip[j] = zero(T)
    end
    exb = ws.exb; alb = ws.alb; beb = ws.beb; gab = ws.gab
    xmu = ws.xmu; Im_node = ws.Im_node

    # Outer node cosines (l = nl + 1)
    @inbounds begin
        ro = rp[nl + 1]
        for j in 1:nray
            xmu[j, nl + 1] = j == nray ? zero(T) : _sqrtdom(one(T) - (p[j] / ro)^2)
            if outer_reflect
                # A tangent ray turns back at its impact parameter. The
                # grazing limit at the wall is the local source for a
                # nonzero surface extinction.
                if j == nray
                    Im[j] = iszero(value(chi_R[nz])) ? zero(T) : sf[nz]
                else
                    Im[j] = _mirror_incident(
                        l -> first(_ray_depth(rp, p, chi_R, j, l, nc)),
                        max(1, j - nc):nl, sl, cl, sr, inner_reflect || j > nc + 1, I_in)
                end
            end
            Im_node[j, nl + 1] = Im[j]
        end
    end

    # Inward sweep: l = nl down to 1
    @inbounds for l in nl:-1:1
        nj = nc + l # rays reaching node rp[l] (ray nj is tangent at rp[l], mu = 0)
        rl = rp[l]
        for j in 1:nj
            dtjl, xjl = _ray_depth(rp, p, chi_R, j, l, nc)
            ex, al, be, ga = bzcoef(dtjl)
            exb[j, l] = ex; alb[j, l] = al; beb[j, l] = be; gab[j, l] = ga
            Im[j] = ex * Im[j] + al * sl[l] + be * sr[l] + ga * cl[l]
            Im_node[j, l] = Im[j]
            xmu[j, l] = (j == nj || value(rl) <= 0.0) ? zero(T) : _sqrtdom(one(T) - (p[j] / rl)^2)
        end
    end

    # Inner boundary reflection / incidence for core rays + tangent ray at r[1]
    @inbounds for j in 1:(nc + 1)
        Ip[j] = inner_reflect ? Im[j] : (I_in - I_out)
    end

    # Integrate the same piecewise-linear intensity against 1, μ and μ².
    # Only centres need K and only interfaces need H. The angular rule
    # must preserve isotropy for an arbitrary excess over the bath.
    @inline function _sph_moments(Ip_v, Im_v, mu_col, nj::Int, centre::Bool)
        J_acc = zero(T); H_acc = zero(T); K_acc = zero(T)
        if nj <= 1
            # Single ray at r = 0 (isotropic)
            I0 = 0.5 * (Ip_v[1] + Im_v[1])
            return (I0, zero(T), I0 / 3.0)
        end
        @inbounds for j in 1:(nj - 1)
            m1 = mu_col[j]; m2 = mu_col[j + 1]
            dm = m1 - m2
            s1 = 0.5 * (Ip_v[j] + Im_v[j])
            s2 = 0.5 * (Ip_v[j + 1] + Im_v[j + 1])
            J_acc += 0.5 * (s1 + s2) * dm
            if centre
                K_acc += dm/12 * ((3*m1^2 + 2*m1*m2 + m2^2)*s1 +
                                  (m1^2 + 2*m1*m2 + 3*m2^2)*s2)
            else
                d1 = 0.5 * (Ip_v[j] - Im_v[j])
                d2 = 0.5 * (Ip_v[j + 1] - Im_v[j + 1])
                H_acc += _linear_flux(m1,m2,d1,d2)
            end
        end
        return (J_acc, H_acc, K_acc)
    end

    # Moments at inner boundary (node 1)
    @inbounds begin
        J1, H1, _ = _sph_moments(Ip, view(Im_node, :, 1), view(xmu, :, 1), nc + 1, false)
        Jt1 = J1 + I_out
        h_edd[1] = abs(value(Jt1)) > 1e-300 ? _qd(H1, Jt1) : zero(T)
    end

    # Outward sweep: l = 1 to nl
    @inbounds for l in 1:nl
        nj = nc + l
        for j in 1:nj
            Ip[j] = exb[j, l] * Ip[j] + alb[j, l] * sr[l] + beb[j, l] * sl[l] + gab[j, l] * cl[l]
        end
        # Newly tangent ray at node l + 1 enters outward sweep with inward value (symmetry)
        Ip[nj + 1] = Im_node[nj + 1, l + 1]

        J_l, H_l, K_l = _sph_moments(Ip, view(Im_node, :, l + 1), view(xmu, :, l + 1), nj + 1, iseven(l + 1))
        Jt = J_l + I_out
        if iseven(l + 1)
            # Zone centre of zone k = (l + 1) ÷ 2
            k = (l + 1) >> 1
            Kt = K_l + I_out / 3.0
            f_edd[k] = abs(value(Jt)) > 1e-300 ? _qd(Kt, Jt) : T(1.0 / 3.0)
        else
            # Interface j = (l + 1 + 1) ÷ 2 = l ÷ 2 + 1
            j_if = (l >> 1) + 1
            h_edd[j_if] = abs(value(Jt)) > 1e-300 ? _qd(H_l, Jt) : zero(T)
        end
    end

    # Outer boundary g_out = ∫₀¹ I⁺ μ dμ / ∫₀¹ I⁺ dμ where I⁺ = I_exc⁺ + I_out ≥ 0
    s0_out = zero(T); s1_out = zero(T)
    @inbounds for j in 1:(nray - 1)
        m1 = xmu[j, nl + 1]; m2 = xmu[j + 1, nl + 1]
        dm = m1 - m2
        s0_out += 0.5 * (Ip[j] + Ip[j + 1]) * dm
        s1_out += _linear_flux(m1,m2,Ip[j],Ip[j + 1])
    end
    s0_out_t = s0_out + I_out
    s1_out_t = s1_out + 0.5 * I_out
    g_out = value(s0_out_t) > 1e-300 ? _qd(s1_out_t, s0_out_t) : T(0.5)

    # Inner boundary g_in on total non-negative inward intensity I⁻ = I_exc⁻ + I_out ≥ 0
    s0_in = zero(T); s1_in = zero(T)
    if nc >= 1
        @inbounds for j in 1:nc
            m1 = xmu[j, 1]; m2 = xmu[j + 1, 1]
            dm = m1 - m2
            s0_in += 0.5 * (Im_node[j, 1] + Im_node[j + 1, 1]) * dm
            s1_in += _linear_flux(m1,m2,Im_node[j, 1],Im_node[j + 1, 1])
        end
        s0_in_t = s0_in + I_out
        s1_in_t = s1_in + 0.5 * I_out
        g_in = value(s0_in_t) > 1e-300 ? _qd(s1_in_t, s0_in_t) : T(0.5)
    else
        g_in = T(0.5)
    end

    return (g_in = g_in, g_out = g_out)
end

export bzcoef, bezier_layers!, bezier_eddfac!

end # module BezierVEF
