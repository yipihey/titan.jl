"""
Itoh, Hayashi, Nishikawa & Kohyama (1996, ApJS 102, 411) thermal neutrino cooling rates
for Titan.jl v2: pair annihilation (§2, Table 1), photoneutrino (§3, Table 2), and
plasmon decay (§4, Eqs. 4.1–4.11, Haft et al. 1994).

Omitted processes (see `docs/MISSING_PHYSICS.md`):
- Electron–nucleus bremsstrahlung (§5: weakly degenerate gas + liquid-metal Tables 3–6 +
  crystalline lattice Tables 7–11) and recombination neutrinos (§6) are omitted rather than
  approximated by an unsourced fit (`q_brem` returns 0).

All functions are stateless, smooth, strictly non-negative, free of hard temperature gates,
and generic over `Float64` and `ForwardDiff.Dual` numbers.
"""
module Neutrinos

using ..FermiDirac: pval

# Itoh et al. (1996) Eqs. (2.2)–(2.4)
const SIN2_THETA_W = 0.2319
const CV_E   = 0.5 + 2.0 * SIN2_THETA_W
const CA_E   = 0.5
const CV_MU  = 1.0 - CV_E      # -0.5 + 2 sin²θ_W
const CA_MU  = 1.0 - CA_E      # 0.5  (NOTE: C'_A = 1 - C_A = +0.5; C'_A² = 0.25)
const N_FLAV = 2.0             # μ and τ neutrino flavors

const C_PLUS  = (CV_E^2 + CA_E^2) + N_FLAV * (CV_MU^2 + CA_MU^2)
const C_MINUS = (CV_E^2 - CA_E^2) + N_FLAV * (CV_MU^2 - CA_MU^2)
const CV_TOT2 = CV_E^2 + N_FLAV * CV_MU^2

@inline _sexp(x) = pval(x) < -700.0 ? zero(x) : (pval(x) > 700.0 ? exp(oftype(x, 700.0)) : exp(x))
@inline _smoother5(x) = (x = pval(x) <= 0.0 ? zero(x) : (pval(x) >= 1.0 ? one(x) : x); x * x * x * (10.0 - 15.0 * x + 6.0 * x * x))

# ==============================================================================
# 1. Pair-Annihilation Neutrinos — Itoh et al. (1996) §2, Eqs. (2.5)–(2.10), Table 1
# ==============================================================================
"""
    q_pair(ρ, T, Ye) -> Q_pair [erg cm⁻³ s⁻¹]

Pair-annihilation neutrino emissivity (`e⁺ + e⁻ → ν + ν̄`), Itoh et al. (1996, ApJS 102, 411)
§2, Eqs. (2.5)–(2.10) and Table 1.
- Published validity range: `10⁰ ≤ ρ Y_e ≤ 10¹⁴ g cm⁻³`, `10⁷ ≤ T ≤ 10¹¹ K`.
- Smoothly vanishes at low `T` via `exp(-2/λ)` with no temperature cutoff.
"""
function q_pair(ρ, T, Ye)
    S = promote_type(typeof(ρ), typeof(T), typeof(Ye), Float64)
    (pval(ρ) <= 0.0 || pval(T) <= 0.0 || pval(Ye) <= 0.0) && return zero(S)
    λ  = T / 5.9302e9
    e2 = _sexp(-2.0 / λ)
    pval(e2) <= 0.0 && return zero(S)
    rYe = ρ * Ye
    ξ   = cbrt(rYe * 1.0e-9) / λ
    ξ2  = ξ * ξ
    ξ3  = ξ2 * ξ
    # Table 1: T < 10^10 K vs T >= 10^10 K (narrow C² join over log10 T ∈ [9.95, 10.05])
    w  = _smoother5((log10(T) - 9.95) / 0.10)
    a0 = 6.002e19
    a1 = 2.084e20
    a2 = 1.872e21
    b1 = (1.0 - w) * 9.383e-1  + w * 1.2383
    b2 = (1.0 - w) * (-4.141e-1) + w * (-0.8141)
    b3 = (1.0 - w) * 5.829e-2
    c  = (1.0 - w) * 5.5924    + w * 4.9924

    den = ξ3 + b1 / λ + b2 / (λ * λ) + b3 / (λ * λ * λ)
    f_pair = (a0 + a1 * ξ + a2 * ξ2) * _sexp(-c * ξ) / den
    g_lam  = 1.0 - 13.04 * λ^2 + 133.5 * λ^4 + 1534.0 * λ^6 + 918.6 * λ^8
    q_fac  = (10.7480 * λ^2 + 0.3967 * sqrt(λ) + 1.0050)^(-1.0) *
             (1.0 + rYe / (7.692e7 * λ^3 + 9.715e6 * sqrt(λ)))^(-0.3)
    Q = 0.5 * C_PLUS * (1.0 + (C_MINUS / C_PLUS) * q_fac) * g_lam * e2 * f_pair
    return pval(Q) > 0.0 ? Q : zero(Q)
end

# ==============================================================================
# 2. Photoneutrino Process — Itoh et al. (1996) §3, Eqs. (3.2)–(3.8), Table 2
#    (cross-checked digit-for-digit against Itoh et al. 1989, ApJ 339, 354 Table 2)
# ==============================================================================
# Range 1: 10^7 <= T < 10^8 K
const _PH_C1 = (
    (1.008e11, 0.0,      0.0,       0.0,       0.0,       0.0,       0.0),
    (8.156e10, 9.728e8, -3.806e9,  -4.384e9,  -5.774e9,  -5.249e9,  -5.153e9),
    (1.067e11, -9.782e9, -7.193e9, -6.936e9,  -6.893e9,  -7.041e9,  -7.193e9),
)
const _PH_D1 = (
    (0.0,       0.0,       0.0,       0.0,       0.0),
    (-1.879e10, -9.667e9, -5.602e9,  -3.370e9,  -1.825e9),
    (-2.919e10, -1.185e10, -7.270e9, -4.222e9,  -1.560e9),
)
# Range 2: 10^8 <= T < 10^9 K
const _PH_C2 = (
    (9.889e10, -4.524e8, -6.088e6,  4.269e7,   5.172e7,   4.910e7,   4.388e7),
    (1.813e11, -7.556e9, -3.304e9, -1.031e9,  -1.764e9,  -1.851e9,  -1.928e9),
    (9.750e10,  3.484e10, 5.199e9, -1.695e9,  -2.865e9,  -3.395e9,  -3.418e9),
)
const _PH_D2 = (
    (-1.135e8,  1.256e8,  5.149e7,   3.436e7,   1.005e7),
    ( 1.652e9, -3.119e9, -1.839e9,  -1.458e9,  -8.956e8),
    (-1.548e10, -9.338e9, -5.899e9, -3.035e9,  -1.598e9),
)
# Range 3: 10^9 <= T <= 10^10 K
const _PH_C3 = (
    (9.581e10,  4.107e8,  2.305e8,   2.236e8,   1.580e8,   2.165e8,   1.721e8),
    (1.459e12,  1.314e11, -1.169e11, -1.765e11, -1.867e11, -1.983e11, -1.896e11),
    (2.424e11, -3.669e9,  -8.691e9,  -7.967e9,  -7.932e9,  -7.987e9,  -8.333e9),
)
const _PH_D3 = (
    ( 4.724e8,  2.976e8,  2.242e8,   7.937e7,   4.859e7),
    (-7.094e11, -3.697e11, -2.189e11, -1.273e11, -5.705e10),
    (-2.254e10, -1.551e10, -7.793e9,  -4.489e9,  -2.185e9),
)

@inline function _photo_ai(C::NTuple{3,NTuple{7,Float64}}, D::NTuple{3,NTuple{5,Float64}}, τ)
    # Itoh+96 Eq. (3.7): a_i = 0.5 c_{i0} + Σ_{j=1}^5 [c_{ij} cos(5πjτ/3) + d_{ij} sin(5πjτ/3)] + 0.5 c_{i6} cos(10πτ)
    c10 = cos(10.0 * π * τ)
    k = (5.0 / 3.0) * π * τ
    c1 = cos(k);       s1 = sin(k)
    c2 = cos(2.0 * k); s2 = sin(2.0 * k)
    c3 = cos(3.0 * k); s3 = sin(3.0 * k)
    c4 = cos(4.0 * k); s4 = sin(4.0 * k)
    c5 = cos(5.0 * k); s5 = sin(5.0 * k)
    a0 = 0.5 * C[1][1] + C[1][2]*c1 + D[1][1]*s1 + C[1][3]*c2 + D[1][2]*s2 +
         C[1][4]*c3 + D[1][3]*s3 + C[1][5]*c4 + D[1][4]*s4 + C[1][6]*c5 + D[1][5]*s5 + 0.5 * C[1][7]*c10
    a1 = 0.5 * C[2][1] + C[2][2]*c1 + D[2][1]*s1 + C[2][3]*c2 + D[2][2]*s2 +
         C[2][4]*c3 + D[2][3]*s3 + C[2][5]*c4 + D[2][4]*s4 + C[2][6]*c5 + D[2][5]*s5 + 0.5 * C[2][7]*c10
    a2 = 0.5 * C[3][1] + C[3][2]*c1 + D[3][1]*s1 + C[3][3]*c2 + D[3][2]*s2 +
         C[3][4]*c3 + D[3][3]*s3 + C[3][5]*c4 + D[3][4]*s4 + C[3][6]*c5 + D[3][5]*s5 + 0.5 * C[3][7]*c10
    return (a0, a1, a2)
end

"""
    q_photo(ρ, T, Ye) -> Q_photo [erg cm⁻³ s⁻¹]

Photoneutrino emissivity (`γ + e± → e± + ν + ν̄`), Itoh et al. (1996, ApJS 102, 411)
§3, Eqs. (3.2)–(3.8) and Table 2.
- Published validity range: `10⁰ ≤ ρ Y_e ≤ 10¹¹ g cm⁻³`, `10⁷ ≤ T ≤ 10¹⁰ K` (Fourier
  coefficients held at their boundary values outside `[10⁷, 10¹⁰] K` while the `λ⁵` factor
  drives `Q_photo → 0` smoothly as `T⁸` at low `T`).
"""
function q_photo(ρ, T, Ye)
    S = promote_type(typeof(ρ), typeof(T), typeof(Ye), Float64)
    (pval(ρ) <= 0.0 || pval(T) <= 0.0 || pval(Ye) <= 0.0) && return zero(S)
    λ   = T / 5.9302e9
    rYe = ρ * Ye
    ξ   = cbrt(rYe * 1.0e-9) / λ
    ξ2  = ξ * ξ
    ξ3  = ξ2 * ξ
    lT  = log10(T)
    lTv = pval(lT)

    # Itoh+96 Eq. (3.6) & Eq. (3.8) with Table 2 Fourier series
    if lTv < 7.0
        a0, a1, a2 = _photo_ai(_PH_C1, _PH_D1, zero(lT))
        c_ph = oftype(lT, 0.5654)
    elseif lTv < 8.0
        τ = lT - 7.0
        a0, a1, a2 = _photo_ai(_PH_C1, _PH_D1, τ)
        c_ph = 0.5654 + τ
    elseif lTv < 9.0
        τ = lT - 8.0
        a0, a1, a2 = _photo_ai(_PH_C2, _PH_D2, τ)
        c_ph = oftype(lT, 1.5654)
    elseif lTv <= 10.0
        τ = lT - 9.0
        a0, a1, a2 = _photo_ai(_PH_C3, _PH_D3, τ)
        c_ph = oftype(lT, 1.5654)
    else
        a0, a1, a2 = _photo_ai(_PH_C3, _PH_D3, one(lT))
        c_ph = oftype(lT, 1.5654)
    end

    # Itoh+96 Eqs. (3.4)–(3.5)
    b1 = 6.290e-3; b2 = 7.483e-3; b3 = 3.061e-4
    f_ph = (a0 + a1 * ξ + a2 * ξ2) * _sexp(-c_ph * ξ) / (ξ3 + b1 / λ + b2 / (λ * λ) + b3 / (λ * λ * λ))
    # Itoh+96 Eq. (3.3)
    d_q = 1.875e8 * λ + 1.653e8 * λ^2 + 8.499e8 * λ^3 - 1.604e8 * λ^4
    q_f = pval(d_q) > 0.0 ?
          0.666 * (1.0 + 2.045 * λ)^(-2.066) / (1.0 + rYe / d_q) : zero(S)
    Q = 0.5 * C_PLUS * (1.0 - (C_MINUS / C_PLUS) * q_f) * rYe * (λ^5) * f_ph
    return pval(Q) > 0.0 ? Q : zero(Q)
end

# ==============================================================================
# 3. Plasma Neutrino Process — Itoh et al. (1996) §4, Eqs. (4.1)–(4.11)
#    (reproducing Haft, Raffelt & Weiss 1994 Eqs. 23–27 verbatim)
# ==============================================================================
"""
    q_plasma(ρ, T, Ye) -> Q_plasma [erg cm⁻³ s⁻¹]

Plasmon-decay neutrino emissivity (`γ* → ν + ν̄`), Itoh et al. (1996, ApJS 102, 411)
§4, Eqs. (4.1)–(4.11) / Haft, Raffelt & Weiss (1994, ApJ 425, 222) Eqs. (23)–(27).
- Published validity range: `10⁰ ≤ ρ Y_e ≤ 10¹⁴ g cm⁻³`, `10⁷ ≤ T ≤ 10¹¹ K` (below `T_F`).
- Smoothly vanishes as `T³ ρ³ → 0` at low `T, ρ` with no temperature cutoff.
"""
function q_plasma(ρ, T, Ye)
    S = promote_type(typeof(ρ), typeof(T), typeof(Ye), Float64)
    (pval(ρ) <= 0.0 || pval(T) <= 0.0 || pval(Ye) <= 0.0) && return zero(S)
    λ   = T / 5.9302e9
    rYe = ρ * Ye
    # Itoh+96 Eq. (4.6)
    γ2  = 1.1095e11 * rYe / (T * T * sqrt(1.0 + (1.019e-6 * rYe)^(2.0 / 3.0)))
    γ   = sqrt(γ2)
    eg  = _sexp(-γ)
    pval(eg) <= 0.0 && return zero(S)
    # Itoh+96 Eqs. (4.7)–(4.8)
    sγ  = sqrt(γ)
    fT  = 2.4 + 0.6 * sγ + 0.51 * γ + 1.25 * γ * sγ
    fL  = (8.6 * γ2 + 1.35 * γ^3.5) / (225.0 - 17.0 * γ + γ2)
    # Itoh+96 Eqs. (4.9)–(4.11)
    l2r = log10(2.0 * rYe)
    lT  = log10(T)
    x   = (1.0 / 6.0) * (17.5 + l2r - 3.0 * lT)
    y   = (1.0 / 6.0) * (-24.5 + l2r + 3.0 * lT)
    f_xy = if pval(abs(x)) > 0.7 || pval(y) < 0.0
        one(x)
    else
        z_arg = y - 1.6 + 1.25 * x
        m_arg = pval(z_arg) < 0.0 ? z_arg : zero(z_arg)
        ratio = m_arg / (0.57 - 0.25 * x)
        1.05 + (0.39 - 1.25 * x - 0.35 * sin(4.5 * x) - 0.3 * exp(-(4.5 * x + 0.9)^2)) *
               exp(-ratio * ratio)
    end
    Q = 3.00e21 * (λ^9) * (γ^6) * eg * (fT + fL) * f_xy * CV_TOT2
    return pval(Q) > 0.0 ? Q : zero(Q)
end

# ==============================================================================
# 4. Bremsstrahlung Neutrino Process (Omitted — see docs/MISSING_PHYSICS.md)
# ==============================================================================
"""
    q_brem(ρ, T, Ye, z2y) -> 0

Electron–nucleus neutrino-pair bremsstrahlung (Itoh et al. 1996 §5, Tables 3–11) is
currently omitted rather than approximated by an unsourced degeneracy blend.
See `docs/MISSING_PHYSICS.md`.
"""
@inline function q_brem(ρ, T, Ye, z2y)
    return zero(promote_type(typeof(ρ), typeof(T), typeof(Ye), typeof(z2y), Float64))
end

"""
    eps_nu(ρ, T, Ye, z2y) -> ε_ν [erg g⁻¹ s⁻¹]

Total thermal neutrino cooling rate per unit mass (`q_pair + q_photo + q_plasma` / `ρ`,
Itoh et al. 1996, ApJS 102, 411 §§2–4).
"""
function eps_nu(ρ, T, Ye, z2y)
    S = promote_type(typeof(ρ), typeof(T), typeof(Ye), typeof(z2y), Float64)
    (pval(ρ) <= 0.0 || pval(T) <= 0.0) && return zero(S)
    Q = q_pair(ρ, T, Ye) + q_photo(ρ, T, Ye) + q_plasma(ρ, T, Ye)
    return Q / ρ
end

export q_pair, q_photo, q_plasma, q_brem, eps_nu

end # module Neutrinos
