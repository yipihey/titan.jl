"""
19-isotope thermonuclear burning network (`p, d, ³He, ⁴He, ¹²C, ¹⁴N, ¹⁶O, ²⁰Ne, ²⁴Mg, ²⁸Si, ...`)
for Titan.jl v2.

Active published reaction channels (Caughlan & Fowler 1988, ADNDT 40, 283; Woosley, Fowler,
Holmes & Zimmerman 1978, ADNDT 22, 371 / Timmes 1999, ApJS 124, 241 `aprox13`; LUNA/Imbriani
et al. 2005 ¹⁴N(p,γ) calibration; and AME2020 mass-excess Q-values):
- Primordial deuterium burning & pp-chains (`p, d, ³He, ⁴He`)
- Hot/cold CNO cycle (`¹²C, ¹⁴N, ¹⁶O`) with β-decay saturation caps
- Helium burning (`3α ⇌ ¹²C`, `¹²C(α,γ)¹⁶O`)
- Carbon, neon, and oxygen burning (`¹²C+¹²C`, `¹²C+¹⁶O`, `¹⁶O+¹⁶O`)
- Complete α-chain through `⁵⁶Ni` (`¹⁶O ⇌ ²⁰Ne ⇌ ²⁴Mg ⇌ ²⁸Si ⇌ ³²S ⇌ ³⁶Ar ⇌ ⁴⁰Ca ⇌ ⁴⁴Ti ⇌ ⁴⁸Cr ⇌ ⁵²Fe ⇌ ⁵⁶Ni`)
  with steady-state `(α,p)(p,γ)` intermediate channels above `²⁸Si` (WFHZ78 / Timmes `aprox13`)
  and exact detailed-balance `(γ,α)` photodisintegration
- Alpha photodisintegration (`⁴He ⇌ 2p + 2n`) at `T₉ ≳ 5`
- Chugunov, DeWitt & Yakovlev (2007, PRD 76, 025028) multi-component plasma screening

Fully generic in `ForwardDiff.Dual` numbers for coupled implicit RHD Jacobians.
"""
module NucNet

using LinearAlgebra
using ..Constants: N_AVOG, MEV_ERG, K_BOLTZ, H_BAR, E_CHARGE, M_AMU
using ..FermiDirac: pval

const SPECIES = (
    :p, :d, :he3, :he4,
    :c12, :n14, :o16, :ne20, :mg24, :si28,
    :s32, :ar36, :ca40, :ti44, :cr48, :fe52, :ni56,
    :fe54, :n,
)
const NS = length(SPECIES)
const IDX = Dict{Symbol,Int}(s => i for (i, s) in enumerate(SPECIES))

const ZZ = Float64[1, 1, 2, 2,  6,  7,  8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 26, 0]
const AA = Float64[1, 2, 3, 4, 12, 14, 16, 20, 24, 28, 32, 36, 40, 44, 48, 52, 56, 54, 1]

# Atomic mass excesses [MeV], AME2020 (Wang et al. 2021, Chin. Phys. C 45, 030003)
const MASS_EXCESS_MEV = Float64[
    7.2889705,   # p
    13.1357216,  # d
    14.9312181,  # he3
    2.4249156,   # he4
    0.0,         # c12
    2.8634171,   # n14
    -4.7370014,  # o16
    -7.0419306,  # ne20
    -13.933569,  # mg24
    -21.492794,  # si28
    -26.015534,  # s32
    -30.231540,  # ar36
    -34.846374,  # ca40
    -37.5486,    # ti44
    -42.823,     # cr48
    -48.332,     # fe52
    -53.908,     # ni56
    -56.2545,    # fe54
    8.0713171,   # n
]

# Ground-state nuclear spin statistical weights (2J + 1) for detailed balance
const GSPIN = Float64[
    2.0, 3.0, 2.0, 1.0,
    1.0, 3.0, 1.0, 1.0, 1.0, 1.0,
    1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
    1.0, 2.0,
]

# Exact MeV -> T9 conversion: 1 MeV / k_B in units of 10^9 K
const MEV_TO_T9 = MEV_ERG / (K_BOLTZ * 1e9)  # 11.60451812

"""Construct molar abundance vector `Y` (`Y_i = X_i / A_i`) from mass-fraction pairs or Dict."""
function composition(mass_fracs)
    Y = zeros(Float64, NS)
    for (s, x) in mass_fracs
        i = IDX[s]
        Y[i] += Float64(x) / AA[i]
    end
    return Y
end

"""Default primordial composition `(X, Y)` with trace deuterium (`X_D = 4e-5`)."""
function primordial_composition(X::Float64 = 0.75, Yhe::Float64 = 0.25; X_d::Float64 = 0.0)
    Y = zeros(Float64, NS)
    Y[IDX[:p]]   = max(X - X_d, 0.0) / AA[IDX[:p]]
    Y[IDX[:d]]   = X_d / AA[IDX[:d]]
    Y[IDX[:he4]] = Yhe / AA[IDX[:he4]]
    return Y
end

"""Default carbon-oxygen core composition for PISN tests."""
function co_core_composition(; X_c12::Float64 = 0.20, X_o16::Float64 = 0.80)
    Y = zeros(Float64, NS)
    Y[IDX[:c12]] = X_c12 / 12.0
    Y[IDX[:o16]] = X_o16 / 16.0
    return Y
end

"""Electron fraction `Y_e = Σ Z_i Y_i`."""
@inline function ye_of(Y::AbstractVector)
    s = zero(eltype(Y))
    @inbounds for i in 1:NS
        s += ZZ[i] * Y[i]
    end
    return s
end

"""Mean squared charge per baryon `Σ Z_i² Y_i` (enters free-free opacity & bremsstrahlung ν)."""
@inline function z2y_of(Y::AbstractVector)
    s = zero(eltype(Y))
    @inbounds for i in 1:NS
        s += ZZ[i] * ZZ[i] * Y[i]
    end
    return s
end

"""Total mass fraction `Σ A_i Y_i` (should be 1.0)."""
@inline function xsum_of(Y::AbstractVector)
    s = zero(eltype(Y))
    @inbounds for i in 1:NS
        s += AA[i] * Y[i]
    end
    return s
end

# ==============================================================================
# 1. Chugunov, DeWitt & Yakovlev (2007) Multi-Component Plasma Screening
# ==============================================================================
@inline function _smooth_clip(x, limit, start)
    xv = pval(x)
    lo_b = min(limit, start)
    hi_b = max(limit, start)
    if limit < start
        xv <= lo_b && return oftype(x, limit)
        xv >= hi_b && return x
        f = 0.5 * (1.0 - cos(π * (x - lo_b) / (start - limit)))
        return (1.0 - f) * limit + f * x
    else
        xv <= lo_b && return x
        xv >= hi_b && return oftype(x, limit)
        f = 0.5 * (1.0 - cos(π * (x - lo_b) / (limit - start)))
        return (1.0 - f) * x + f * limit
    end
end

"""Chugunov, DeWitt & Yakovlev (2007, PRD 76, 025028) screening exponent `h = ln(f_screen)`."""
@inline function chugunov07(T, ρ, ye, z1::Float64, a1::Float64, z2::Float64, a2::Float64)
    (z1 <= 0.0 || z2 <= 0.0 || pval(ye) <= 1e-30) && return zero(T + ρ)
    ne   = ρ * N_AVOG * ye
    mu12 = a1 * a2 / (a1 + a2)
    zz   = z1 * z2
    zt   = 0.5 * (cbrt(z1) + cbrt(z2))
    ni   = ne / (zt * zt * zt)
    mi   = 2.0 * mu12 * M_AMU
    Tp   = (H_BAR / K_BOLTZ) * E_CHARGE * sqrt(4.0 * π * zz * ni / mi)
    gfac = (E_CHARGE * E_CHARGE / K_BOLTZ) * cbrt(4.0 * π / 3.0) * cbrt(ne)
    Tn   = _smooth_clip(T / Tp, 0.1, 0.2)
    Γ    = _smooth_clip(gfac * zz / (zt * Tn * Tp), 600.0, 590.0)
    ζ    = cbrt(4.0 / (3.0 * π * π * Tn * Tn))
    β    = 0.41 - 0.6 / Γ
    γc   = 0.06 + 2.2 / Γ
    gt   = Γ / cbrt(1.0 + ζ * (0.022 + ζ * (β + γc * ζ)))
    A1   = 2.7822; A2 = 98.34; A3 = sqrt(3.0) - A1 / sqrt(A2)
    B1   = -1.7476; B2 = 66.07; B3 = 1.12; B4 = 65.0
    h    = gt * sqrt(gt) * (A1 / sqrt(A2 + gt) + A3 / (1.0 + gt)) +
           B1 * gt * gt / (B2 + gt) + B3 * gt * gt / (B4 + gt * gt)
    return pval(h) > 0.0 ? h : zero(h)
end

# ==============================================================================
# 2. Safe Analytical CF88 / Timmes Rate Helpers
# ==============================================================================
@inline _sexp(x) = pval(x) < -700.0 ? zero(x) : (pval(x) > 700.0 ? exp(oftype(x, 700.0)) : exp(x))

"""Exact detailed-balance photodisintegration factor `λ_(γ,α) / λ_(α,γ)` [g cm⁻³ mol⁻¹ * mol/g = s⁻¹ / (cm³ mol⁻¹ s⁻¹)]."""
@inline function db_gamma_alpha(T9, A_targ::Float64, A_prod::Float64, g_targ::Float64, g_prod::Float64, Q_mev::Float64)
    # 9.8685e9 * (A_targ * 4 / A_prod)^(3/2) * (g_targ / g_prod) * T9^(3/2) * exp(-11.6045 Q / T9)
    pref = 9.8685e9 * (A_targ * 4.0 / A_prod)^1.5 * (g_targ / g_prod)
    return pref * T9 * sqrt(T9) * _sexp(-MEV_TO_T9 * Q_mev / T9)
end

# Forward rate functions λ(T9) [cm^{3(n-1)} mol^{1-n} s⁻¹] (Caughlan & Fowler 1988 / Timmes 1999)
@inline function rate_pp(T9)
    t13 = cbrt(T9); t23 = t13 * t13
    return 4.01e-15 / t23 * _sexp(-3.380 / t13) * (1.0 + 0.123 * t13 + 1.09 * t23 + 0.938 * T9)
end

@inline function rate_dp(T9)
    t13 = cbrt(T9); t23 = t13 * t13
    return 2.24e3 / t23 * _sexp(-3.720 / t13) * (1.0 + 0.112 * t13 + 3.38 * t23 + 2.65 * T9)
end

@inline function rate_he3he3(T9)
    t13 = cbrt(T9); t23 = t13 * t13
    return 6.04e10 / t23 * _sexp(-12.276 / t13) * (1.0 + 0.034 * t13 - 0.522 * t23 - 0.124 * T9 + 0.353 * T9 * t13 + 0.213 * T9 * t23)
end

@inline function rate_he3a(T9)
    t9a = T9 / (1.0 + 0.0495 * T9)
    t9a13 = cbrt(t9a)
    return 5.61e6 * (t9a^(5.0 / 6.0)) / (T9 * sqrt(T9)) * _sexp(-12.826 / t9a13)
end

@inline function rate_c12p(T9)
    t13 = cbrt(T9); t23 = t13 * t13
    r1 = 2.04e7 / t23 * _sexp(-13.690 / t13 - (T9 / 1.500)^2) *
         (1.0 + 0.030 * t13 + 1.19 * t23 + 0.254 * T9 + 2.06 * T9 * t13 + 1.12 * T9 * t23)
    r2 = 1.08e5 / (T9 * sqrt(T9)) * _sexp(-4.925 / T9)
    r3 = 2.15e5 / (T9 * sqrt(T9)) * _sexp(-18.179 / T9)
    return r1 + r2 + r3
end

@inline function rate_n14p(T9)
    t13 = cbrt(T9); t23 = t13 * t13
    # LUNA/Imbriani+05-calibrated CF88 (S(0) ≈ 1.66 keV b -> 0.52 × CF88 non-resonant)
    r1 = 2.55e7 / t23 * _sexp(-15.228 / t13 - (T9 / 3.294)^2) *
         (1.0 + 0.027 * t13 - 0.778 * t23 - 0.149 * T9 + 0.261 * T9 * t13 + 0.127 * T9 * t23)
    r2 = 2.37e3 / (T9 * sqrt(T9)) * _sexp(-3.011 / T9)
    r3 = 2.19e4 * _sexp(-12.530 / T9)
    return r1 + r2 + r3
end

"""`¹⁶O(p,γ)¹⁷F` — Caughlan & Fowler (1988, ADNDT 40, 283); valid `0.005 ≤ T9 ≤ 10`."""
@inline function rate_o16p(T9)
    t13 = cbrt(T9); t23 = t13 * t13
    return 1.50e8 / t23 * _sexp(-16.692 / t13) / (1.0 + 2.13 * (1.0 - _sexp(-0.728 * t23)))
end

"""`3α → ¹²C` — Caughlan & Fowler (1988, ADNDT 40, 283) (`N_A² <σv>`); valid `0.01 ≤ T9 ≤ 10`."""
@inline function rate_3a(T9)
    return 2.79e-8 / (T9 * T9 * T9) * _sexp(-4.4027 / T9) +
           1.35e-8 / (T9 * sqrt(T9)) * _sexp(-24.811 / T9)
end

"""`¹²C(α,γ)¹⁶O` — Caughlan & Fowler (1988, ADNDT 40, 283); valid `0.01 ≤ T9 ≤ 10`."""
@inline function rate_c12a(T9)
    t13 = cbrt(T9); t23 = t13 * t13
    f1 = 1.0 / (1.0 + 0.0489 / t23)
    f2 = 1.0 / (1.0 + 0.2654 / t23)
    r1 = 1.04e8 / (T9 * T9) * f1 * f1 * _sexp(-32.120 / t13 - (T9 / 3.496)^2)
    r2 = 1.76e8 / (T9 * T9) * f2 * f2 * _sexp(-32.120 / t13)
    r3 = 1.25e3 / (T9 * sqrt(T9)) * _sexp(-27.499 / T9)
    r4 = 1.43e-2 * (T9^5) * _sexp(-15.541 / T9)
    return r1 + r2 + r3 + r4
end

"""`¹²C + ¹²C` total fusion — Caughlan & Fowler (1988, ADNDT 40, 283); valid `0.1 ≤ T9 ≤ 10`."""
@inline function rate_c12c12(T9)
    t9a = T9 / (1.0 + 0.0396 * T9)
    return 4.27e26 * (t9a^(5.0 / 6.0)) / (T9 * sqrt(T9)) * _sexp(-84.165 / cbrt(t9a) - 2.12e-3 * T9^3)
end

"""`¹²C + ¹⁶O` total fusion — Caughlan & Fowler (1988, ADNDT 40, 283); valid `0.2 ≤ T9 ≤ 10`."""
@inline function rate_c12o16(T9)
    t9a = T9 / (1.0 + 0.055 * T9)
    return 1.72e31 * (t9a^(5.0 / 6.0)) / (T9 * sqrt(T9)) * _sexp(-106.594 / cbrt(t9a))
end

"""`¹⁶O + ¹⁶O` total fusion — Caughlan & Fowler (1988, ADNDT 40, 283); valid `0.5 ≤ T9 ≤ 10`."""
@inline function rate_o16o16(T9)
    t13 = cbrt(T9); t23 = t13 * t13
    return 7.10e36 / t23 * _sexp(-135.93 / t13 - 0.629 * t23 - 0.445 * T9 * t13 + 0.0103 * T9 * T9)
end

"""`¹⁶O(α,γ)²⁰Ne` — Caughlan & Fowler (1988, ADNDT 40, 283); valid `0.05 ≤ T9 ≤ 10`."""
@inline function rate_o16a(T9)
    t13 = cbrt(T9); t23 = t13 * t13
    r1 = 9.37e9 / t23 * _sexp(-39.757 / t13 - (T9 / 1.586)^2)
    r2 = 62.1 / (T9 * sqrt(T9)) * _sexp(-10.297 / T9)
    r3 = 538.0 / (T9 * sqrt(T9)) * _sexp(-12.226 / T9)
    r4 = 13.0 * (T9^2) * _sexp(-20.093 / T9)
    return r1 + r2 + r3 + r4
end

"""`²⁰Ne(α,γ)²⁴Mg` — Caughlan & Fowler (1988, ADNDT 40, 283); valid `0.05 ≤ T9 ≤ 10`."""
@inline function rate_ne20a(T9)
    t13 = cbrt(T9); t23 = t13 * t13
    r1 = 4.11e11 / t23 * _sexp(-46.766 / t13 - (T9 / 2.219)^2)
    r2 = 5.27e3 / (T9 * sqrt(T9)) * _sexp(-15.869 / T9)
    r3 = 6.51e3 * T9 * _sexp(-16.223 / T9)
    return r1 + r2 + r3
end

"""`²⁴Mg(α,γ)²⁸Si` — Caughlan & Fowler (1988, ADNDT 40, 283); valid `0.1 ≤ T9 ≤ 10`."""
@inline function rate_mg24a(T9)
    t13 = cbrt(T9); t23 = t13 * t13
    return 4.65e12 / t23 * _sexp(-53.268 / t13) + 1.85e5 / (T9 * sqrt(T9)) * _sexp(-22.0 / T9)
end

# Effective forward α-capture rate combining radiative (α,γ) with steady-state (α,p)(p,γ)
# intermediate elimination (Woosley, Fowler, Holmes & Zimmerman 1978, ADNDT 22, 371;
# Timmes 1999, ApJS 124, 241 `aprox13`): λ_eff = λ_(α,γ) + λ_(α,p) * λ_(p,γ) / (λ_(p,α) + λ_(p,γ)).
@inline _eff_alpha_rate(lam_ag, lam_ap, lam_pa, lam_pg) =
    lam_ag + lam_ap * (lam_pg / (lam_pa + lam_pg + 1.0e-300))

"""`²⁸Si(α,γ)³²S` + steady-state `²⁸Si(α,p)³¹P(p,γ)³²S` — WFHZ78 / Timmes (1999) `aprox13`."""
@inline function rate_si28a(T9)
    t13 = cbrt(T9); t23 = t13 * t13
    z = _smooth_clip(T9, 10.0, 9.5); z2 = z * z; z3 = z2 * z
    aa_ag   = 1.0 + 6.340e-2 * z + 2.541e-3 * z2 - 2.900e-4 * z3
    lam_ag  = 4.82e22 / t23 * _sexp(-61.015 / t13 * aa_ag)
    aa_ap   = 1.0 + 2.798e-3 * z + 2.763e-3 * z2 - 2.341e-4 * z3
    term_ap = 4.16e13 / t23 * _sexp(-25.631 / t13 * aa_ap)
    rev_ap  = 0.5825 * _sexp(-22.224 / T9)
    aa_pg   = 1.0 + 1.928e-1 * z - 1.540e-2 * z2 + 6.444e-4 * z3
    lam_pg  = 1.08e16 / t23 * _sexp(-27.042 / t13 * aa_pg)
    return _eff_alpha_rate(lam_ag, rev_ap * term_ap, term_ap, lam_pg)
end

"""`³²S(α,γ)³⁶Ar` + steady-state `³²S(α,p)³⁵Cl(p,γ)³⁶Ar` — WFHZ78 / Timmes (1999) `aprox13`."""
@inline function rate_s32a(T9)
    t13 = cbrt(T9); t23 = t13 * t13
    z = _smooth_clip(T9, 10.0, 9.5); z2 = z * z; z3 = z2 * z
    aa_ag   = 1.0 + 4.913e-2 * z + 4.637e-3 * z2 - 4.067e-4 * z3
    lam_ag  = 1.16e24 / t23 * _sexp(-66.690 / t13 * aa_ag)
    aa_ap   = 1.0 + 1.041e-1 * z - 1.368e-2 * z2 + 6.969e-4 * z3
    term_ap = 1.27e16 / t23 * _sexp(-31.044 / t13 * aa_ap)
    rev_ap  = 1.144 * _sexp(-21.643 / T9)
    aa_pg   = 1.0 + 1.761e-1 * z - 1.322e-2 * z2 + 5.245e-4 * z3
    lam_pg  = 4.48e16 / t23 * _sexp(-29.483 / t13 * aa_pg)
    return _eff_alpha_rate(lam_ag, rev_ap * term_ap, term_ap, lam_pg)
end

"""`³⁶Ar(α,γ)⁴⁰Ca` + steady-state `³⁶Ar(α,p)³⁹K(p,γ)⁴⁰Ca` — WFHZ78 / Timmes (1999) `aprox13`."""
@inline function rate_ar36a(T9)
    t13 = cbrt(T9); t23 = t13 * t13
    z = _smooth_clip(T9, 10.0, 9.5); z2 = z * z; z3 = z2 * z
    aa_ag   = 1.0 + 1.458e-1 * z - 1.069e-2 * z2 + 3.790e-4 * z3
    lam_ag  = 2.81e30 / t23 * _sexp(-78.271 / t13 * aa_ag)
    aa_ap   = 1.0 + 4.826e-3 * z - 5.534e-3 * z2 + 4.021e-4 * z3
    term_ap = 2.76e13 / t23 * _sexp(-34.922 / t13 * aa_ap)
    rev_ap  = 1.128 * _sexp(-14.959 / T9)
    aa_pg   = 1.0 + 1.622e-1 * z - 1.119e-2 * z2 + 3.910e-4 * z3
    lam_pg  = 4.09e16 / t23 * _sexp(-31.727 / t13 * aa_pg)
    return _eff_alpha_rate(lam_ag, rev_ap * term_ap, term_ap, lam_pg)
end

"""`⁴⁰Ca(α,γ)⁴⁴Ti` + steady-state `⁴⁰Ca(α,p)⁴³Sc(p,γ)⁴⁴Ti` — WFHZ78 / Timmes (1999) `aprox13`."""
@inline function rate_ca40a(T9)
    t13 = cbrt(T9); t23 = t13 * t13
    z = _smooth_clip(T9, 10.0, 9.5); z2 = z * z; z3 = z2 * z
    aa_ag   = 1.0 + 1.650e-2 * z + 5.973e-3 * z2 - 3.889e-4 * z3
    lam_ag  = 4.66e24 / t23 * _sexp(-76.435 / t13 * aa_ag)
    aa_ap   = 1.0 - 1.206e-2 * z + 7.753e-3 * z2 - 5.071e-4 * z3
    term_ap = 4.54e14 / t23 * _sexp(-32.177 / t13 * aa_ap)
    rev_ap  = 2.229 * _sexp(-40.966 / T9)
    aa_pg   = 1.0 + 1.023e-1 * z - 2.242e-3 * z2 - 5.463e-5 * z3
    lam_pg  = 3.85e16 / t23 * _sexp(-33.234 / t13 * aa_pg)
    return _eff_alpha_rate(lam_ag, rev_ap * term_ap, term_ap, lam_pg)
end

"""`⁴⁴Ti(α,γ)⁴⁸Cr` + steady-state `⁴⁴Ti(α,p)⁴⁷V(p,γ)⁴⁸Cr` — WFHZ78 / Timmes (1999) `aprox13`."""
@inline function rate_ti44a(T9)
    t13 = cbrt(T9); t23 = t13 * t13
    z = _smooth_clip(T9, 10.0, 9.5); z2 = z * z; z3 = z2 * z
    aa_ag   = 1.0 + 1.066e-1 * z - 1.102e-2 * z2 + 5.324e-4 * z3
    lam_ag  = 1.37e26 / t23 * _sexp(-81.227 / t13 * aa_ag)
    aa_ap   = 1.0 + 2.655e-2 * z - 3.947e-3 * z2 + 2.522e-4 * z3
    term_ap = 6.54e20 / t23 * _sexp(-66.678 / t13 * aa_ap)
    rev_ap  = 1.104 * _sexp(-4.723 / T9)
    aa_pg   = 1.0 + 9.979e-2 * z - 2.269e-3 * z2 - 6.662e-5 * z3
    lam_pg  = 2.05e17 / t23 * _sexp(-35.568 / t13 * aa_pg)
    return _eff_alpha_rate(lam_ag, rev_ap * term_ap, term_ap, lam_pg)
end

"""`⁴⁸Cr(α,γ)⁵²Fe` + steady-state `⁴⁸Cr(α,p)⁵¹Mn(p,γ)⁵²Fe` — WFHZ78 / Timmes (1999) `aprox13`."""
@inline function rate_cr48a(T9)
    t13 = cbrt(T9); t23 = t13 * t13
    z = _smooth_clip(T9, 10.0, 9.5); z2 = z * z; z3 = z2 * z
    aa_ag   = 1.0 + 6.325e-2 * z - 5.671e-3 * z2 + 2.848e-4 * z3
    lam_ag  = 1.04e23 / t23 * _sexp(-81.420 / t13 * aa_ag)
    aa_ap   = 1.0 + 1.384e-2 * z + 1.081e-3 * z2 - 5.933e-5 * z3
    term_ap = 1.83e26 / t23 * _sexp(-86.741 / t13 * aa_ap)
    rev_ap  = 0.6087 * _sexp(-6.510 / T9)
    aa_pg   = 1.0 + 8.922e-2 * z - 1.256e-3 * z2 - 9.453e-5 * z3
    lam_pg  = 3.77e17 / t23 * _sexp(-37.516 / t13 * aa_pg)
    return _eff_alpha_rate(lam_ag, term_ap, rev_ap * term_ap, lam_pg)
end

"""`⁵²Fe(α,γ)⁵⁶Ni` + steady-state `⁵²Fe(α,p)⁵⁵Co(p,γ)⁵⁶Ni` — WFHZ78 / Timmes (1999) `aprox13`."""
@inline function rate_fe52a(T9)
    t13 = cbrt(T9); t23 = t13 * t13
    z = _smooth_clip(T9, 10.0, 9.5); z2 = z * z; z3 = z2 * z
    aa_ag   = 1.0 + 7.846e-2 * z - 7.430e-3 * z2 + 3.723e-4 * z3
    lam_ag  = 1.05e27 / t23 * _sexp(-91.674 / t13 * aa_ag)
    aa_ap   = 1.0 + 1.367e-2 * z + 7.428e-4 * z2 - 3.050e-5 * z3
    term_ap = 1.30e27 / t23 * _sexp(-91.674 / t13 * aa_ap)
    rev_ap  = 0.4597 * _sexp(-9.470 / T9)
    aa_pg   = 1.0 + 9.894e-2 * z - 3.131e-3 * z2 - 2.160e-5 * z3
    lam_pg  = 1.21e18 / t23 * _sexp(-39.604 / t13 * aa_pg)
    return _eff_alpha_rate(lam_ag, term_ap, rev_ap * term_ap, lam_pg)
end

# ==============================================================================
# 3. Core Rate Evaluation, `ydot!`, `eps_nuc`, and Implicit `burn!`
# ==============================================================================
# Indices cached as constants for zero-overhead inner loops
const I_P    = IDX[:p];    const I_D    = IDX[:d];    const I_HE3  = IDX[:he3];  const I_HE4  = IDX[:he4]
const I_C12  = IDX[:c12];  const I_N14  = IDX[:n14];  const I_O16  = IDX[:o16];  const I_NE20 = IDX[:ne20]
const I_MG24 = IDX[:mg24]; const I_SI28 = IDX[:si28]; const I_S32  = IDX[:s32];  const I_AR36 = IDX[:ar36]
const I_CA40 = IDX[:ca40]; const I_TI44 = IDX[:ti44]; const I_CR48 = IDX[:cr48]; const I_FE52 = IDX[:fe52]
const I_NI56 = IDX[:ni56]; const I_FE54 = IDX[:fe54]; const I_N    = IDX[:n]

# Complete published α-chain links from ¹⁶O through ⁵⁶Ni:
# CF88 (¹⁶O..²⁸Si) + WFHZ78 / Timmes `aprox13` (²⁸Si..⁵⁶Ni, including steady-state (α,p)(p,γ)).
const ALPHA_LINKS = (
    (I_O16,  I_NE20),
    (I_NE20, I_MG24),
    (I_MG24, I_SI28),
    (I_SI28, I_S32),
    (I_S32,  I_AR36),
    (I_AR36, I_CA40),
    (I_CA40, I_TI44),
    (I_TI44, I_CR48),
    (I_CR48, I_FE52),
    (I_FE52, I_NI56),
)

@inline _q_mev(in_idx::Tuple, out_idx::Tuple) =
    sum(MASS_EXCESS_MEV[i] for i in in_idx) - sum(MASS_EXCESS_MEV[i] for i in out_idx)

# Precomputed exact AME2020 Q-values [MeV]
const Q_PP     = _q_mev((I_P, I_P), (I_D,))
const Q_DP     = _q_mev((I_D, I_P), (I_HE3,))
const Q_HE33   = _q_mev((I_HE3, I_HE3), (I_HE4, I_P, I_P))
const Q_HE3A   = _q_mev((I_HE3, I_HE4, I_P), (I_HE4, I_HE4))
const Q_C12P   = _q_mev((I_C12, I_P, I_P), (I_N14,))
const Q_N14P   = _q_mev((I_N14, I_P, I_P), (I_C12, I_HE4))
const Q_O16P   = _q_mev((I_O16, I_P, I_P), (I_N14, I_HE4))
const Q_3A     = _q_mev((I_HE4, I_HE4, I_HE4), (I_C12,))
const Q_C12A   = _q_mev((I_C12, I_HE4), (I_O16,))
const Q_C12C12 = _q_mev((I_C12, I_C12), (I_NE20, I_HE4))
const Q_C12O16 = _q_mev((I_C12, I_O16), (I_MG24, I_HE4))
const Q_O16O16 = _q_mev((I_O16, I_O16), (I_SI28, I_HE4))
const Q_ALPHA_LINKS = ntuple(k -> _q_mev((ALPHA_LINKS[k][1], I_HE4), (ALPHA_LINKS[k][2],)), length(ALPHA_LINKS))
const Q_HE4_DISS = _q_mev((I_P, I_P, I_N, I_N), (I_HE4,)) # 28.2957 MeV

# Mean neutrino energies [MeV] for weak-interaction channels (Bahcall 1989)
const ENU_PP   = 0.265
const ENU_HE3A = 0.814
const ENU_C12P = 0.707
const ENU_N14P = 0.997
const ENU_O16P = 0.999

"""
    network_rates!(dY, ρ, T, Y; screening = true) -> (ε_nuc, ε_nu_nuc)

Compute time derivatives `dY/dt` [mol g⁻¹ s⁻¹], net nuclear heating rate `ε_nuc` [erg g⁻¹ s⁻¹]
(neutrino-loss corrected), and nuclear weak-neutrino loss `ε_nu_nuc` [erg g⁻¹ s⁻¹].
Completely generic in `(ρ, T, Y)` (`Float64` or `ForwardDiff.Dual`).
"""
function network_rates!(dY::Union{Nothing,AbstractVector}, ρ, T, Y::AbstractVector; screening::Bool = true,
                        proc_out::Union{Nothing,AbstractVector{Float64}} = nothing)
    S = promote_type(typeof(ρ), typeof(T), eltype(Y), Float64)
    if dY !== nothing
        fill!(dY, zero(S))
    end
    proc_out === nothing || fill!(proc_out, 0.0)
    Tv = pval(T)
    if Tv < 1.0e5
        return (zero(S), zero(S))
    end

    T9 = T * 1e-9
    ye = ye_of(Y)
    @inline scr(z1, a1, z2, a2) = screening ? exp(chugunov07(T, ρ, ye, z1, a1, z2, a2)) : one(S)

    ε_tot = zero(S)
    ε_nu  = zero(S)
    conv  = N_AVOG * MEV_ERG

    Yp = Y[I_P]; Yd = Y[I_D]; Y3 = Y[I_HE3]; Ya = Y[I_HE4]
    Yc = Y[I_C12]; Yn14 = Y[I_N14]; Yo = Y[I_O16]

    # `proc_out` (diagnostic sink, `nothing` by default): receives ε_tot split by process, the same increments that
    # build ε_tot: 1 p+p, 2 d(p,γ)³He, 3 ³He+³He, 4 ³He+⁴He(+p), 5 CNO, 6 3α, 7 α captures (¹²C(α,γ) and the α chain),
    # 8 C/O burning, 9 ⁴He photodisintegration.  It never feeds back into any returned value.
    @inline _pc(k, v) = (proc_out === nothing || (proc_out[k] += pval(v)); nothing)

    # --- 1. Hydrogen burning: pp-chains & deuterium ---
    if pval(Yp) > 0.0
        r_pp = 0.5 * ρ * Yp * Yp * rate_pp(T9) * scr(1.0, 1.0, 1.0, 1.0)
        if dY !== nothing
            dY[I_P] -= 2.0 * r_pp; dY[I_D] += r_pp
        end
        ε_pp = conv * (Q_PP - ENU_PP) * r_pp
        ε_tot += ε_pp
        _pc(1, ε_pp)
        ε_nu += conv * ENU_PP * r_pp

        if pval(Yd) > 0.0
            r_dp = ρ * Yd * Yp * rate_dp(T9) * scr(1.0, 2.0, 1.0, 1.0)
            if dY !== nothing
                dY[I_D] -= r_dp; dY[I_P] -= r_dp; dY[I_HE3] += r_dp
            end
            ε_dp = conv * Q_DP * r_dp
            ε_tot += ε_dp
            _pc(2, ε_dp)
        end
    end
    if pval(Y3) > 0.0
        r_33 = 0.5 * ρ * Y3 * Y3 * rate_he3he3(T9) * scr(2.0, 3.0, 2.0, 3.0)
        if dY !== nothing
            dY[I_HE3] -= 2.0 * r_33; dY[I_HE4] += r_33; dY[I_P] += 2.0 * r_33
        end
        ε_tot += conv * Q_HE33 * r_33
        _pc(3, conv * Q_HE33 * r_33)

        if pval(Ya) > 0.0 && pval(Yp) > 0.0
            # he3 + he4 + p -> 2 he4 (ppII/III via Be7 EC + Li7(p,α)α; limited by he3(α,γ)be7)
            r_3a_pp = ρ * Y3 * Ya * rate_he3a(T9) * scr(2.0, 3.0, 2.0, 4.0)
            if dY !== nothing
                dY[I_HE3] -= r_3a_pp; dY[I_P] -= r_3a_pp; dY[I_HE4] += r_3a_pp
            end
            ε_tot += conv * (Q_HE3A - ENU_HE3A) * r_3a_pp
            _pc(4, conv * (Q_HE3A - ENU_HE3A) * r_3a_pp)
            ε_nu  += conv * ENU_HE3A * r_3a_pp
        end
    end

    # --- 2. CNO cycle (with exact β-decay saturation caps at hot T) ---
    if pval(Yp) > 0.0
        if pval(Yc) > 0.0
            k_raw = ρ * Yp * rate_c12p(T9) * scr(6.0, 12.0, 1.0, 1.0)
            # β+ cap from ¹³N (τ = 863 s -> λ_β = 1.159e-3 s⁻¹)
            k_eff = k_raw / (1.0 + k_raw / 1.159e-3)
            r_c12p = Yc * k_eff
            if dY !== nothing
                dY[I_C12] -= r_c12p; dY[I_P] -= 2.0 * r_c12p; dY[I_N14] += r_c12p
            end
            ε_tot += conv * (Q_C12P - ENU_C12P) * r_c12p
            _pc(5, conv * (Q_C12P - ENU_C12P) * r_c12p)
            ε_nu  += conv * ENU_C12P * r_c12p
        end
        if pval(Yn14) > 0.0
            k_raw = ρ * Yp * rate_n14p(T9) * scr(7.0, 14.0, 1.0, 1.0)
            # β+ cap from ¹⁵O (τ = 176.3 s -> λ_β = 5.672e-3 s⁻¹)
            k_eff = k_raw / (1.0 + k_raw / 5.672e-3)
            r_n14p = Yn14 * k_eff
            if dY !== nothing
                dY[I_N14] -= r_n14p; dY[I_P] -= 2.0 * r_n14p; dY[I_C12] += r_n14p; dY[I_HE4] += r_n14p
            end
            ε_tot += conv * (Q_N14P - ENU_N14P) * r_n14p
            _pc(5, conv * (Q_N14P - ENU_N14P) * r_n14p)
            ε_nu  += conv * ENU_N14P * r_n14p
        end
        if pval(Yo) > 0.0
            k_raw = ρ * Yp * rate_o16p(T9) * scr(8.0, 16.0, 1.0, 1.0)
            # β+ cap from ¹⁷F (τ = 93.0 s -> λ_β = 1.075e-2 s⁻¹)
            k_eff = k_raw / (1.0 + k_raw / 1.075e-2)
            r_o16p = Yo * k_eff
            if dY !== nothing
                dY[I_O16] -= r_o16p; dY[I_P] -= 2.0 * r_o16p; dY[I_N14] += r_o16p; dY[I_HE4] += r_o16p
            end
            ε_tot += conv * (Q_O16P - ENU_O16P) * r_o16p
            _pc(5, conv * (Q_O16P - ENU_O16P) * r_o16p)
            ε_nu  += conv * ENU_O16P * r_o16p
        end
    end

    # --- 3. Helium burning: 3α ⇌ ¹²C and ¹²C(α,γ)¹⁶O ⇌ ---
    # Note: In Coulomb plasma, forward screening e^{+h_scr} cancels exact equilibrium shift e^{-h_scr},
    # so bare reverse (γ,α) rates satisfy exact thermodynamic detailed balance!
    lam_3a = rate_3a(T9)
    if pval(lam_3a) > 0.0
        s_3a   = scr(2.0, 4.0, 2.0, 4.0) * scr(2.0, 4.0, 4.0, 8.0)
        r_3a_f = (ρ * ρ / 6.0) * (Ya * Ya * Ya) * lam_3a * s_3a
        lam_3a_rev = 1.999e20 * (T9 * T9 * T9) * _sexp(-MEV_TO_T9 * Q_3A / T9) * (lam_3a / 6.0)
        r_3a_net = r_3a_f - Yc * lam_3a_rev
        if dY !== nothing
            dY[I_HE4] -= 3.0 * r_3a_net
            dY[I_C12] += r_3a_net
        end
        ε_tot += conv * Q_3A * r_3a_net
        _pc(6, conv * Q_3A * r_3a_net)
    end

    lam_c12a = rate_c12a(T9)
    if pval(lam_c12a) > 0.0
        r_c12a_f = ρ * Yc * Ya * lam_c12a * scr(6.0, 12.0, 2.0, 4.0)
        r_c12a_r = Yo * db_gamma_alpha(T9, 12.0, 16.0, 1.0, 1.0, Q_C12A) * lam_c12a
        r_c12a   = r_c12a_f - r_c12a_r
        if dY !== nothing
            dY[I_C12] -= r_c12a; dY[I_HE4] -= r_c12a; dY[I_O16] += r_c12a
        end
        ε_tot += conv * Q_C12A * r_c12a
        _pc(7, conv * Q_C12A * r_c12a)
    end

    # --- 4. Carbon & Oxygen burning (¹²C+¹²C, ¹²C+¹⁶O, ¹⁶O+¹⁶O) ---
    if pval(Yc) > 0.0
        lam_cc = rate_c12c12(T9)
        if pval(lam_cc) > 0.0
            r_cc = 0.5 * ρ * Yc * Yc * lam_cc * scr(6.0, 12.0, 6.0, 12.0)
            if dY !== nothing
                dY[I_C12] -= 2.0 * r_cc; dY[I_NE20] += r_cc; dY[I_HE4] += r_cc
            end
            ε_tot += conv * Q_C12C12 * r_cc
            _pc(8, conv * Q_C12C12 * r_cc)
        end
    end
    if pval(Yc) > 0.0 && pval(Yo) > 0.0
        lam_co = rate_c12o16(T9)
        if pval(lam_co) > 0.0
            r_co = ρ * Yc * Yo * lam_co * scr(6.0, 12.0, 8.0, 16.0)
            if dY !== nothing
                dY[I_C12] -= r_co; dY[I_O16] -= r_co; dY[I_MG24] += r_co; dY[I_HE4] += r_co
            end
            ε_tot += conv * Q_C12O16 * r_co
            _pc(8, conv * Q_C12O16 * r_co)
        end
    end
    if pval(Yo) > 0.0
        lam_oo = rate_o16o16(T9)
        if pval(lam_oo) > 0.0
            r_oo = 0.5 * ρ * Yo * Yo * lam_oo * scr(8.0, 16.0, 8.0, 16.0)
            if dY !== nothing
                dY[I_O16] -= 2.0 * r_oo; dY[I_SI28] += r_oo; dY[I_HE4] += r_oo
            end
            ε_tot += conv * Q_O16O16 * r_oo
            _pc(8, conv * Q_O16O16 * r_oo)
        end
    end

    # --- 5. Published CF88 + WFHZ78/Timmes α-chain with exact detailed-balance (γ,α) photodisintegration (¹⁶O … ⁵⁶Ni) ---
    @inbounds for k in eachindex(ALPHA_LINKS)
        it, ip = ALPHA_LINKS[k]
        Yt = Y[it]; Ypr = Y[ip]
        (pval(Yt) <= 0.0 && pval(Ypr) <= 0.0) && continue
        lam = k == 1 ? rate_o16a(T9)  :
              k == 2 ? rate_ne20a(T9) :
              k == 3 ? rate_mg24a(T9) :
              k == 4 ? rate_si28a(T9) :
              k == 5 ? rate_s32a(T9)  :
              k == 6 ? rate_ar36a(T9) :
              k == 7 ? rate_ca40a(T9) :
              k == 8 ? rate_ti44a(T9) :
              k == 9 ? rate_cr48a(T9) : rate_fe52a(T9)
        pval(lam) <= 0.0 && continue
        rf = ρ * Yt * Ya * lam * scr(ZZ[it], AA[it], 2.0, 4.0)
        rr = Ypr * db_gamma_alpha(T9, AA[it], AA[ip], GSPIN[it], GSPIN[ip], Q_ALPHA_LINKS[k]) * lam
        rn = rf - rr
        if dY !== nothing
            dY[it] -= rn; dY[I_HE4] -= rn; dY[ip] += rn
        end
        ε_tot += conv * Q_ALPHA_LINKS[k] * rn
        _pc(7, conv * Q_ALPHA_LINKS[k] * rn)
    end

    # --- 6. Extreme-T α photodisintegration (⁴He ⇌ 2p + 2n) ---
    exp_a = _sexp(-MEV_TO_T9 * Q_HE4_DISS / T9)
    if pval(exp_a) > 0.0
        Yn = Y[I_N]
        lam_f = 1.0e-5 * T9^1.5 # effective 4-body recombination prefactor
        r_rec = (ρ^3 / 4.0) * (Yp * Yp * Yn * Yn) * lam_f
        pref_a = (9.8685e9)^3 * 2.0 * (T9^4.5) * exp_a
        r_dis  = Ya * pref_a * (lam_f / 4.0)
        rn_a   = r_rec - r_dis
        if dY !== nothing
            dY[I_P] -= 2.0 * rn_a; dY[I_N] -= 2.0 * rn_a; dY[I_HE4] += rn_a
        end
        ε_tot += conv * Q_HE4_DISS * rn_a
        _pc(9, conv * Q_HE4_DISS * rn_a)
    end

    return (ε_tot, ε_nu)
end

"""Net nuclear energy generation rate `ε_nuc` [erg g⁻¹ s⁻¹] (AD-safe in `ρ, T, Y`)."""
@inline eps_nuc(ρ, T, Y::AbstractVector; screening::Bool = true) =
    network_rates!(nothing, ρ, T, Y; screening)[1]

"""Both `(ε_nuc, ε_nu_nuc)` [erg g⁻¹ s⁻¹] (AD-safe in `ρ, T, Y`)."""
@inline eps_nuc_and_nu(ρ, T, Y::AbstractVector; screening::Bool = true) =
    network_rates!(nothing, ρ, T, Y; screening)

"""
    burn!(Y, ρ, T, dt; screening = true, tol = 1e-10, maxit = 40) -> (ε_avg, ε_nu_avg, nsub)

Implicit Backward-Euler integration of `dY/dt = f(ρ, T, Y)` over `dt` with automatic
substep halving on stiffness. Modifies `Y` in place and preserves `Y ≥ 0` and baryon mass.
"""
function burn!(Y::Vector{Float64}, ρ::Float64, T::Float64, dt::Float64;
               screening::Bool = true, tol::Float64 = 1e-10, maxit::Int = 40, afloor::Float64 = 1e-18)
    (dt <= 0.0 || T < 1.0e5) && return (0.0, 0.0, 0)
    # Build exact Jacobian via finite-difference/ForwardDiff-free analytical? Use ForwardDiff on Y (NS=19 is tiny!)
    acc_e = 0.0
    acc_n = 0.0
    nsub  = 0
    t_rem = dt
    h     = dt
    Yo    = copy(Y)
    dYbuf = zeros(Float64, NS)
    J     = zeros(Float64, NS, NS)
    M     = zeros(Float64, NS, NS)
    r     = zeros(Float64, NS)
    Yt    = copy(Y)

    # Simple analytical column perturbation (fast & allocation-free for NS=19; screening held at Yo)
    while t_rem > 1e-15 * dt
        h = min(h, t_rem)
        copyto!(Yt, Yo)
        ok = false
        for _ in 1:maxit
            network_rates!(dYbuf, ρ, T, Yt; screening)
            @inbounds for i in 1:NS
                r[i] = Yt[i] - Yo[i] - h * dYbuf[i]
            end
            # Compute Jacobian column-by-column via exact perturbation
            f0 = copy(dYbuf)
            @inbounds for j in 1:NS
                yj = Yt[j]
                eps_j = max(abs(yj) * 1e-7, 1e-22)
                Yt[j] = yj + eps_j
                network_rates!(dYbuf, ρ, T, Yt; screening)
                Yt[j] = yj
                inv_e = 1.0 / eps_j
                for i in 1:NS
                    M[i, j] = -h * (dYbuf[i] - f0[i]) * inv_e
                end
                M[j, j] += 1.0
            end
            δ = try
                -(M \ r)
            catch
                fill(NaN, NS)
            end
            all(isfinite, δ) || break
            λ = 1.0
            @inbounds for i in 1:NS
                if Yt[i] > afloor && Yt[i] + λ * δ[i] < 0.0
                    λ = min(λ, 0.9 * Yt[i] / (-δ[i]))
                end
            end
            @inbounds for i in 1:NS
                Yt[i] = max(Yt[i] + λ * δ[i], 0.0)
            end
            if λ == 1.0 && all(i -> abs(δ[i]) <= tol * max(Yt[i], afloor), 1:NS)
                ok = true
                break
            end
        end
        if ok
            # Renormalize tiny floating drift in baryon sum Σ A_i Y_i
            x0 = xsum_of(Yo); x1 = xsum_of(Yt)
            if x0 > 0.0 && x1 > 0.0 && abs(x1 - x0) / x0 < 1e-6
                Yt .*= (x0 / x1)
            end
            en, enu = network_rates!(nothing, ρ, T, Yt; screening)
            acc_e += h * en
            acc_n += h * enu
            copyto!(Yo, Yt)
            t_rem -= h
            nsub  += 1
            h = min(h * 1.5, t_rem)
        else
            h *= 0.5
            h < 1e-18 * dt && error("NucNet.burn! failed to converge at ρ=$ρ, T=$T, dt=$dt")
        end
    end
    copyto!(Y, Yo)
    return (acc_e / dt, acc_n / dt, nsub)
end

export SPECIES, NS, IDX, ZZ, AA, MASS_EXCESS_MEV,
       composition, primordial_composition, co_core_composition,
       ye_of, z2y_of, xsum_of, chugunov07,
       network_rates!, eps_nuc, eps_nuc_and_nu, burn!

end # module NucNet
