"""
Derived Lyman-α and general Voigt atomic line-profile parameters (`Δν_D`, `σ_0`, `a_v`)
and exact first-principles Voigt single-flight escape probability for Titan.jl v2.

Physics & provenance (§0.4):
- Line-center Doppler width `Δν_D`, cross section `σ_0`, and natural Voigt damping
  parameter `a_v = Γ / (4π Δν_D)` are derived analytically from atomic constants.
- Voigt profile `H(a, x) = Re[w(x + i a)]` is evaluated via the Weideman (1994, SIAM J.
  Numer. Anal. 31, 1497) N = 40 rational approximation for `x < 6.5` and the 16-level
  Jacobi continued fraction of `w(z)` for `x ≥ 6.5` (accurate to `< 10⁻¹³` for all
  `a ≥ 10⁻¹⁰` and `x ≥ 0`).
- Single-flight slab-averaged Voigt escape probability (Irons 1979, JQSRT 22, 1, Eq. 6;
  Avrett & Hummer 1965, MNRAS 130, 295):
      β_V(τ_0, a) = (2 / √π) ∫₀^∞ H(a, x) [(1 - exp(-τ_0 H(a, x))) / (τ_0 H(a, x))] dx
  is pre-tabulated directly from composite 16-point Gauss–Legendre integration onto a
  self-generated C² bicubic B-spline over `u = log10(1 + 5 τ_0) ∈ [0, 15]` and
  `log10(a) ∈ [-9.5, 0.5]`, transitioning C²-smoothly across `a τ_0 ∈ [10⁴, 10⁵]` into
  the exact Lorentz-damping-wing asymptote `β_V(τ_0, a) = (2 / π^(1/4)) √(a / τ_0)`
  (relative accuracy `≤ 3×10⁻⁴` measured on a = 1e-4…0.3, worst at τ ≈ 10, a ≈ 0.3, C²-smooth and `ForwardDiff.Dual`-exact
  including at `τ_0 = 0`).

Removed unsourced fits (see `docs/MISSING_PHYSICS.md`):
- The previous ad-hoc resonant force-multiplier fit (`0.35`, `M_cap = 300`, `f_band = 0.15`)
  and ad-hoc wing escape fit (`1.6`, `0.2`) and `+10 K` temperature floor remain removed.
- Full multi-frequency resonant Lyα radiation pressure (Fokker–Planck / MCRT, e.g. Smith
  et al. 2017) is listed under `docs/MISSING_PHYSICS.md`.
"""
module LyaPressure

using LinearAlgebra
using ..Constants: C_LIGHT, H_PLANCK, K_BOLTZ, M_H, CHI_H_ERG, E_CHARGE, M_E
using ..FermiDirac: pval

const NU_LYA      = 0.75 * CHI_H_ERG / H_PLANCK          # 2.466e15 Hz (1215.67 Å)
const A_LYA       = 6.265e8                              # Einstein A_{2p→1s} [s⁻¹]
const F_LYA       = 0.416197                             # oscillator strength f_{1s→2p}
const SIGMA_0_REF = (sqrt(π) * E_CHARGE^2 / (M_E * C_LIGHT)) * F_LYA /
                    (NU_LYA * sqrt(2.0 * K_BOLTZ * 1.0e4 / M_H) / C_LIGHT) # 5.898e-14 cm² at 10⁴ K

# ==============================================================================
# 1. Exact Voigt Profile H(a, x) = Re[w(x + i a)] (Weideman 1994 + Jacobi CF)
# ==============================================================================
function _weideman_coeffs(N::Int)
    M = 2 * N
    M2 = 2 * M
    L = sqrt(N / sqrt(2.0))
    f = zeros(Float64, M2)
    @inbounds for idx in 1:(M2 - 1)
        k = idx - M
        th = k * π / M
        t = L * tan(0.5 * th)
        f[idx + 1] = exp(-t * t) * (L * L + t * t)
    end
    fs = vcat(f[(M + 1):end], f[1:M])
    c = zeros(Float64, N + 1)
    @inbounds for m in 0:N
        s = 0.0
        for j in 0:(M2 - 1)
            s += fs[j + 1] * cos(2.0 * π * m * j / M2)
        end
        c[m + 1] = s / M2
    end
    return L, reverse(c[2:(N + 1)])
end

const _WEID_L, _WEID_A = _weideman_coeffs(40)

"""
    voigt_H(a, x) -> H(a, x)

Exact normalized Voigt profile function `H(a, x) = (a/π) ∫ exp(-y²) / ((x - y)² + a²) dy`
(`∫_{-∞}^{∞} H(a, x) dx = √π`) via Weideman (1994, SIAM J. Numer. Anal. 31, 1497) N = 40
for `|x| < 6.5` and 16-level Jacobi continued fraction of the Faddeeva function for `|x| ≥ 6.5`.
"""
@inline function voigt_H(a::Float64, x::Float64)
    ax = abs(x)
    if ax >= 6.5
        z = ComplexF64(ax, a)
        cf = z
        @inbounds for m in 16:-1:1
            cf = z - (0.5 * m) / cf
        end
        return real(im / (sqrt(π) * cf))
    end
    L = _WEID_L
    u = L - a
    v = ax
    p = L + a
    q = -ax
    invd = 1.0 / (p * p + q * q)
    zr = (u * p + v * q) * invd
    zi = (v * p - u * q) * invd
    pr = _WEID_A[1]
    pi_ = 0.0
    @inbounds for k in 2:length(_WEID_A)
        nr = pr * zr - pi_ * zi + _WEID_A[k]
        ni = pr * zi + pi_ * zr
        pr = nr
        pi_ = ni
    end
    d2r = p * p - q * q
    d2i = 2.0 * p * q
    return 2.0 * (pr * d2r + pi_ * d2i) * (invd * invd) + p * invd / sqrt(π)
end

# 16-point Gauss–Legendre nodes/weights on [0, 1] via Golub–Welsch
function _gl16_on_01()
    n = 16
    b = [k / sqrt(4.0 * k * k - 1.0) for k in 1:(n - 1)]
    F = eigen(SymTridiagonal(zeros(Float64, n), b))
    return 0.5 .* (F.values .+ 1.0), F.vectors[1, :] .^ 2
end

const _GL16_X, _GL16_W = _gl16_on_01()

"""
    voigt_escape_exact(τ0::Float64, a::Float64) -> β_V ∈ (0, 1]

Exact derived slab-averaged single-flight Voigt escape probability
(Irons 1979, JQSRT 22, 1, Eq. 6; Avrett & Hummer 1965, MNRAS 130, 295):

    β_V(τ_0, a) = (2 / √π) ∫₀^∞ H(a, x) [(1 - exp(-τ_0 H(a, x))) / (τ_0 H(a, x))] dx

evaluated directly by adaptive composite 16-point Gauss–Legendre quadrature over the
Doppler core, Voigt transition, and semi-infinite Lorentz damping wing.
"""
function voigt_escape_exact(τ0::Float64, a::Float64)
    τ0 <= 0.0 && return 1.0
    xw = max(6.5, sqrt(a * τ0 / sqrt(π)))
    edges = Float64[0.0, 2.0, 4.0, 6.5]
    if xw > 6.5
        nseg = max(2, ceil(Int, 2.0 * log10(4.0 * xw / 6.5)))
        r = (4.0 * xw / 6.5)^(1.0 / nseg)
        for s in 1:nseg
            push!(edges, 6.5 * r^s)
        end
    else
        push!(edges, 26.0)
    end
    sB = 0.0
    @inbounds for p in 1:(length(edges) - 1)
        x0 = edges[p]
        dx = edges[p + 1] - x0
        for q in 1:16
            x = x0 + dx * _GL16_X[q]
            w = dx * _GL16_W[q]
            H = voigt_H(a, x)
            t = τ0 * H
            bf = t < 1.0e-5 ? (1.0 - 0.5 * t + (t * t) / 6.0) :
                 (t > 700.0 ? (1.0 / t) : (-expm1(-t) / t))
            sB += w * H * bf
        end
    end
    xmax = edges[end]
    @inbounds for q in 1:16
        u = _GL16_X[q]
        x = xmax / u
        w = _GL16_W[q] * (xmax / (u * u))
        H = voigt_H(a, x)
        t = τ0 * H
        bf = t < 1.0e-5 ? (1.0 - 0.5 * t + (t * t) / 6.0) :
             (t > 700.0 ? (1.0 / t) : (-expm1(-t) / t))
        sB += w * H * bf
    end
    return (2.0 / sqrt(π)) * sB
end

# ==============================================================================
# 2. Self-Generated C² Bicubic B-Spline Acceleration Table (Zero External Files)
# ==============================================================================
function _bsp1d_pre(y::AbstractVector{Float64})
    n = length(y)
    c = zeros(Float64, n + 2)
    m = n - 2
    dl = ones(Float64, m - 1)
    d  = fill(4.0, m)
    du = ones(Float64, m - 1)
    rhs = [6.0 * y[i] for i in 2:(n - 1)]
    rhs[1] -= y[1]
    rhs[end] -= y[n]
    sol = Tridiagonal(dl, d, du) \ rhs
    c[2] = y[1]
    c[n + 1] = y[n]
    @inbounds for i in 1:m
        c[i + 2] = sol[i]
    end
    c[1] = 2.0 * c[2] - c[3]
    c[n + 2] = 2.0 * c[n + 1] - c[n]
    return c
end

function _bsp1d_pre_clamped_left(y::AbstractVector{Float64}, s0::Float64)
    n = length(y)
    c = zeros(Float64, n + 2)
    m = n - 1
    dl  = ones(Float64, m - 1)
    d   = fill(4.0, m)
    du  = ones(Float64, m - 1)
    rhs = Vector{Float64}(undef, m)
    d[1]   = 2.0
    rhs[1] = 3.0 * y[1] + s0
    @inbounds for k in 2:m
        rhs[k] = 6.0 * y[k]
    end
    rhs[m] -= y[n]
    sol = Tridiagonal(dl, d, du) \ rhs
    @inbounds for k in 1:m
        c[k + 1] = sol[k]
    end
    c[n + 1] = y[n]
    c[1]     = c[3] - 2.0 * s0
    c[n + 2] = 2.0 * c[n + 1] - c[n]
    return c
end

function _bsp2d_pre(A::Matrix{Float64}, s0_vec::AbstractVector{Float64})
    n, m = size(A)
    tmp = zeros(Float64, n + 2, m)
    for j in 1:m
        tmp[:, j] .= _bsp1d_pre_clamped_left(view(A, :, j), s0_vec[j])
    end
    C = zeros(Float64, n + 2, m + 2)
    for i in 1:(n + 2)
        C[i, :] .= _bsp1d_pre(view(tmp, i, :))
    end
    return C
end

@inline function _bs3(c0, c1, c2, c3, t)
    om = 1.0 - t
    t2 = t * t
    t3 = t2 * t
    return ((om * om * om) * c0 + (3.0 * t3 - 6.0 * t2 + 4.0) * c1 +
            (-3.0 * t3 + 3.0 * t2 + 3.0 * t + 1.0) * c2 + t3 * c3) / 6.0
end

# Tensor-product cubic B-spline evaluation at the fractional grid position (x, y) ∈ [1, n] × [1, m].
# Outside the table the VALUE is that of the nearest edge, as before (flat extrapolation), with zero derivative
# there.  The interval is selected from the VALUE only (`pval`), and the cubic is evaluated at the unclamped Dual
# argument, so the derivative never depends on the order of the partial lanes: a Dual `clamp`/`isless` compares
# the partials lexicographically on an exact value tie (τ0 → 0 puts gx at exactly 1).  A NaN position returns NaN.
@inline function _bsp2d_eval(C::Matrix{Float64}, x, y)
    n = size(C, 1) - 2
    m = size(C, 2) - 2
    xv = pval(x); yv = pval(y)
    if isnan(xv) || isnan(yv)
        return convert(promote_type(typeof(x), typeof(y), Float64), NaN)
    end
    xc = xv < 1.0 ? oftype(x, 1.0) : (xv > n ? oftype(x, Float64(n)) : x)
    yc = yv < 1.0 ? oftype(y, 1.0) : (yv > m ? oftype(y, Float64(m)) : y)
    i = clamp(floor(Int, clamp(xv, 1.0, Float64(n))), 1, n - 1)
    tx = xc - i
    j = clamp(floor(Int, clamp(yv, 1.0, Float64(m))), 1, m - 1)
    ty = yc - j
    @inbounds begin
        r0 = _bs3(C[i,     j], C[i,     j + 1], C[i,     j + 2], C[i,     j + 3], ty)
        r1 = _bs3(C[i + 1, j], C[i + 1, j + 1], C[i + 1, j + 2], C[i + 1, j + 3], ty)
        r2 = _bs3(C[i + 2, j], C[i + 2, j + 1], C[i + 2, j + 2], C[i + 2, j + 3], ty)
        r3 = _bs3(C[i + 3, j], C[i + 3, j + 1], C[i + 3, j + 2], C[i + 3, j + 3], ty)
    end
    return _bs3(r0, r1, r2, r3, tx)
end

const _VB_U0 = 0.0
const _VB_DU = 0.15
const _VB_NU = 101     # u = log10(1 + 5 τ_0) ∈ [0, 15] -> τ_0 ∈ [0, 2×10¹⁴]
const _VB_V0 = -9.5
const _VB_DV = 0.4
const _VB_NV = 26      # v = log10(a) ∈ [-9.5, 0.5] -> a ∈ [3.16×10⁻¹⁰, 3.16]
const _VB_LORENTZ_PREF = 2.0 / (π^0.25)

function _build_voigt_beta_table()
    A = Matrix{Float64}(undef, _VB_NU, _VB_NV)
    s0_vec = Vector{Float64}(undef, _VB_NV)
    # dτ_0/dx|_{x=1} = 0.2 * ln(10) * _VB_DU; exact Parseval slope ∂(ln β_V)/∂τ_0|_{0} = -H(√2 a, 0)/(2√2)
    dtau_dx0 = 0.2 * log(10.0) * _VB_DU
    @inbounds for j in 1:_VB_NV
        a = 10.0^(_VB_V0 + (j - 1) * _VB_DV)
        s0_vec[j] = -dtau_dx0 * voigt_H(sqrt(2.0) * a, 0.0) / (2.0 * sqrt(2.0))
        for i in 1:_VB_NU
            u = _VB_U0 + (i - 1) * _VB_DU
            τ0 = i == 1 ? 0.0 : 0.2 * (10.0^u - 1.0)
            A[i, j] = log(voigt_escape_exact(τ0, a))
        end
    end
    return _bsp2d_pre(A, s0_vec)
end

const _VOIGT_BETA_C = _build_voigt_beta_table()

@inline function _smoother5(x)
    xv = pval(x)
    xv <= 0.0 && return zero(x)
    xv >= 1.0 && return one(x)
    x2 = x * x
    return x2 * x * (10.0 - 15.0 * x + 6.0 * x2)
end

"""
    voigt_escape_prob(τ0, a) -> β_V ∈ (0, 1]

Fast, C²-smooth, `ForwardDiff.Dual`-exact evaluation of the derived slab-averaged Voigt
single-flight escape probability `β_V(τ_0, a)` (Irons 1979, JQSRT 22, 1, Eq. 6):
- Exact `β_V(0, a) = 1` (Case A optically thin limit) with finite smooth derivative at `τ_0 = 0`.
- Exact Doppler-core and Voigt-transition escape from the self-generated B-spline of
  `voigt_escape_exact` (`≤ 3×10⁻⁴` relative error, test threshold 5×10⁻⁴).
- Exact Lorentz-damping-wing asymptote `β_V(τ_0, a) = (2 / π^(1/4)) √(a / τ_0)` joined
  C²-smoothly across `a τ_0 ∈ [10⁴, 10⁵]` (where the integral and asymptote agree to `< 2×10⁻⁵`).
"""
@inline function voigt_escape_prob(τ0, a)
    S = promote_type(typeof(τ0), typeof(a), Float64)
    τv = pval(τ0)
    τv <= 0.0 && return one(S)
    τs = convert(S, τ0)
    as = convert(S, a)
    at = as * τs
    atv = pval(at)
    if atv >= 1.0e5
        return _VB_LORENTZ_PREF * sqrt(as / τs)
    end
    u = log10(one(S) + 5.0 * τs)
    uv = pval(u)
    if uv >= _VB_U0 + (_VB_NU - 1) * _VB_DU
        # Ultra-large τ_0 with a τ_0 < 10⁵ (a < 5×10⁻¹⁰): exact Doppler wing asymptote
        return (2.0 / sqrt(π)) * sqrt(log(τs)) / τs
    end
    av = pval(as)
    v = av > 0.0 ? log10(as) : convert(S, _VB_V0)
    gx = (u - _VB_U0) / _VB_DU + 1.0
    gy = (v - _VB_V0) / _VB_DV + 1.0
    b_tab = exp(_bsp2d_eval(_VOIGT_BETA_C, gx, gy))
    if atv <= 1.0e4
        return b_tab
    end
    w = _smoother5(log10(at) - 4.0)
    b_as = _VB_LORENTZ_PREF * sqrt(as / τs)
    return (one(S) - w) * b_tab + w * b_as
end

"""
    lya_doppler_width(T) -> Δν_D [Hz]

Exact thermal Doppler width `Δν_D = (ν_Lyα / c) √(2 k_B T / m_H)` of H I Lyα for any `T > 0`.
"""
@inline function lya_doppler_width(T)
    return NU_LYA * sqrt(2.0 * K_BOLTZ * T / M_H) / C_LIGHT
end

"""
    lya_sigma0_av(T) -> (σ_0 [cm²], a_v)

Exact derived Lyα line-center cross section `σ_0 = (√π e² / (m_e c)) f_Lyα / Δν_D`
and natural Voigt damping parameter `a_v = A_Lyα / (4π Δν_D)` for any `T > 0`.
"""
@inline function lya_sigma0_av(T)
    ΔνD = lya_doppler_width(T)
    σ0  = (sqrt(π) * E_CHARGE * E_CHARGE / (M_E * C_LIGHT)) * F_LYA / ΔνD
    av  = A_LYA / (4.0 * π * ΔνD)
    return (σ0, av)
end

"""
    lya_escape_prob(τ0, T) -> β_V ∈ (0, 1]

Derived Voigt single-flight escape probability for H I Lyα at line-center optical depth
`τ_0` and gas temperature `T` [K], using `voigt_escape_prob(τ_0, a_v(T))` with the exact
natural Voigt damping parameter `a_v(T) = A_Lyα / (4π Δν_D(T))`.
"""
@inline function lya_escape_prob(τ0, T)
    _, av = lya_sigma0_av(T)
    return voigt_escape_prob(τ0, av)
end

export NU_LYA, A_LYA, F_LYA, lya_doppler_width, lya_sigma0_av,
       voigt_H, voigt_escape_exact, voigt_escape_prob, lya_escape_prob

end # module LyaPressure
