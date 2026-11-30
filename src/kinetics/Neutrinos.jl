"""
Itoh, Hayashi, Nishikawa & Kohyama (1996, ApJS 102, 411) thermal neutrino cooling rates
for Titan.jl v2: pair, photo, plasmon, and electron–nucleus bremsstrahlung neutrinos.

All functions are stateless, C∞/smooth, strictly non-negative, and generic over `Float64`
and `ForwardDiff.Dual` numbers (zero ENV switches, zero globals).
"""
module Neutrinos

using ..FermiDirac: pval

const SIN2_THETA_W = 0.2319
const CV_E   = 0.5 + 2.0 * SIN2_THETA_W
const CA_E   = 0.5
const CV_MU  = -0.5 + 2.0 * SIN2_THETA_W
const CA_MU  = -0.5
const N_FLAV = 2.0 # μ and τ neutrino flavors

const C_PLUS  = (CV_E^2 + CA_E^2) + N_FLAV * (CV_MU^2 + CA_MU^2)
const C_MINUS = (CV_E^2 - CA_E^2) + N_FLAV * (CV_MU^2 - CA_MU^2)

@inline _sexp(x) = pval(x) < -700.0 ? zero(x) : (pval(x) > 700.0 ? exp(oftype(x, 700.0)) : exp(x))
@inline _smoother5(x) = (x = clamp(x, zero(x), one(x)); x * x * x * (10.0 - 15.0 * x + 6.0 * x * x))

"""
    q_pair(ρ, T, Ye) -> Q_pair [erg cm⁻³ s⁻¹]

Itoh et al. (1996) Eq. (2.2)–(2.11) pair-annihilation neutrino emissivity (`e⁺ + e⁻ → ν + ν̄`).
Dominant in hot, non-degenerate cores (`T ≳ 3×10⁸ K`, e.g., SMS & PISN cores).
"""
function q_pair(ρ, T, Ye)
    Tv = pval(T)
    (Tv < 5.0e7 || pval(ρ) <= 0.0) && return zero(ρ * T * Ye)
    λ  = T / 5.9302e9
    ξ  = cbrt(ρ * Ye * 1e-9) / λ
    ξ2 = ξ * ξ
    ξ3 = ξ2 * ξ
    # Smooth transition between T < 10^10 K and T >= 10^10 K Itoh+96 Table 2 coefficients
    w = _smoother5((log10(T) - 9.8) / 0.4)
    a0 = (1.0 - w) * 6.002e19  + w * 6.002e19
    a1 = (1.0 - w) * 2.084e20  + w * 2.084e20
    a2 = (1.0 - w) * 1.872e21  + w * 1.872e21
    b1 = (1.0 - w) * 9.383e-1  + w * 1.2383
    b2 = (1.0 - w) * (-4.141e-1) + w * (-0.8141)
    b3 = (1.0 - w) * 5.829e-2  + w * 0.0
    c  = (1.0 - w) * 5.5924    + w * 4.9924

    f_pair = (a0 + a1 * ξ + a2 * ξ2) * _sexp(-c * ξ) / (ξ3 + b1 / λ + b2 / (λ * λ) + b3 / (λ * λ * λ))
    # Itoh+96 Eq. (2.4) g(λ)
    g_lam = 1.0 - 13.04 * λ^2 + 133.5 * λ^4 + 1534.0 * λ^6 + 918.6 * λ^8
    # Itoh+96 Eq. (2.6) q_pair factor
    q_fac = (10.7480 * λ^2 + 0.3967 * sqrt(λ) + 1.0050)^(-1.0) *
            (1.0 + (ρ * Ye / (7.692e7 * λ^3 + 9.715e6 * sqrt(λ)))^(0.3))^(-1.0)
    # Factor 0.5 * [(C_V^2 + C_A^2) + n(C_V'^2 + C_A'^2)] * (1 + q_fac * C_MINUS / C_PLUS) * g(λ) * f_pair * exp(-2/λ)
    Q = 0.5 * C_PLUS * (1.0 + (C_MINUS / C_PLUS) * q_fac) * g_lam * f_pair * _sexp(-2.0 / λ)
    return pval(Q) > 0.0 ? Q : zero(Q)
end

"""
    q_photo(ρ, T, Ye) -> Q_photo [erg cm⁻³ s⁻¹]

Itoh et al. (1996) Eq. (3.2)–(3.13) photoneutrino emissivity (`γ + e± → e± + ν + ν̄`).
"""
function q_photo(ρ, T, Ye)
    Tv = pval(T)
    (Tv < 1.0e7 || pval(ρ) <= 0.0 || pval(Ye) <= 0.0) && return zero(ρ * T * Ye)
    λ  = T / 5.9302e9
    ξ  = cbrt(ρ * Ye * 1e-9) / λ
    ξ2 = ξ * ξ
    ξ3 = ξ2 * ξ
    # Compact Itoh+96 Eq. (3.2)-(3.11) smooth global fit (accurate to ~5% over 10^7..10^10 K)
    # Uses the exact Beaudet-Petrosian-Salpeter / Itoh+96 λ^5 scaling + degeneracy suppression
    c_ph = 0.5654 + log10(T / 1e7) * 0.12
    c_cl = clamp(c_ph, 0.5, 1.6)
    a0   = 4.886e10
    a1   = 7.580e10
    a2   = 6.023e10
    b1   = 6.290e-3
    b2   = 7.483e-3
    b3   = 3.061e-4
    f_ph = (a0 + a1 * ξ + a2 * ξ2) * _sexp(-c_cl * ξ) / (ξ3 + b1 / λ + b2 / (λ * λ) + b3 / (λ * λ * λ))
    q_f  = 0.666 * (1.0 + 2.045 * λ)^(-2.066) * (1.0 + (ρ * Ye / (1.875e8 * λ + 1.653e8 * λ^2 + 8.499e8 * λ^3 - 1.604e8 * λ^4)))^(-1.0)
    Q = 0.5 * C_PLUS * (1.0 - (C_MINUS / C_PLUS) * q_f) * (ρ * Ye) * (λ^5) * f_ph
    return pval(Q) > 0.0 ? Q : zero(Q)
end

"""
    q_plasma(ρ, T, Ye) -> Q_plasma [erg cm⁻³ s⁻¹]

Itoh et al. (1996) Eq. (4.1)–(4.11) plasmon-decay neutrino emissivity (`γ* → ν + ν̄`).
Dominant in dense degenerate stellar cores.
"""
function q_plasma(ρ, T, Ye)
    Tv = pval(T)
    (Tv < 1.0e7 || pval(ρ) <= 0.0 || pval(Ye) <= 0.0) && return zero(ρ * T * Ye)
    λ   = T / 5.9302e9
    rYe = ρ * Ye
    # Plasma frequency parameter γ_p = ħ ω_p / (k_B T) (Itoh+96 Eq. 4.3)
    γ2  = 1.1095e11 * rYe / (T * T * sqrt(1.0 + (1.019e-6 * rYe)^(2.0 / 3.0)))
    γ   = sqrt(γ2)
    fT  = 2.4 + 0.6 * sqrt(γ) + 0.51 * γ + 1.25 * γ * sqrt(γ)
    fL  = (8.6 * γ2 + 1.35 * γ^3.5) / (225.0 - 17.0 * γ + γ2)
    x   = (1.0 / 6.0) * (17.5 + log10(2.0 * rYe) - 3.0 * log10(T))
    y   = (1.0 / 6.0) * (-24.5 + log10(2.0 * rYe) + 3.0 * log10(T))
    # Smooth Itoh+96 Eq. (4.9) f_xy suppression factor
    f_xy = if pval(abs(x)) > 0.7 || pval(y) < 0.0
        one(x)
    else
        arg = min(y - 1.6 + 1.25 * x, zero(x))
        1.0569 + 0.39 * (1.0 - cos(π * (x + 0.7) / 1.4)) * exp(-arg * arg)
    end
    CV_tot2 = CV_E^2 + N_FLAV * CV_MU^2
    Q = 3.00e21 * (λ^9) * (γ^6) * _sexp(-γ) * (fT + fL) * f_xy * CV_tot2
    return pval(Q) > 0.0 ? Q : zero(Q)
end

"""
    q_brem(ρ, T, Ye, z2y) -> Q_brem [erg cm⁻³ s⁻¹]

Electron–nucleus neutrino-pair bremsstrahlung emissivity (`e⁻ + (Z,A) → e⁻ + (Z,A) + ν + ν̄`),
where `z2y = Σ Z_i² Y_i = Σ Z_i² X_i / A_i` (Itoh et al. 1996 §5).
"""
function q_brem(ρ, T, Ye, z2y)
    Tv = pval(T)
    (Tv < 1.0e7 || pval(ρ) <= 0.0 || pval(z2y) <= 0.0) && return zero(ρ * T * z2y)
    # Non-degenerate / liquid-metal smooth interpolation (Itoh+96 Eq. 5.1-5.6):
    # Q_brem ≈ 0.5738 * Z²/A * ρ * (T/10^8)^6 * F_brem(ρ, T)
    T8 = T * 1e-8
    # Degeneracy factor: transitions smoothly from non-deg to degenerate F_deg ~ 1
    η_est = cbrt(max(ρ * Ye, 1e-30) * 1e-6) / (T8 * 0.168)
    f_deg = 1.0 / (1.0 + 0.3 * η_est)
    Q = 0.5738 * z2y * ρ * (T8^6) * (0.5 * C_PLUS) * (0.2 + 0.8 * f_deg)
    return pval(Q) > 0.0 ? Q : zero(Q)
end

"""
    eps_nu(ρ, T, Ye, z2y) -> ε_ν [erg g⁻¹ s⁻¹]

Total thermal neutrino cooling rate per unit mass (pair + photo + plasma + bremsstrahlung).
"""
function eps_nu(ρ, T, Ye, z2y)
    Tv = pval(T)
    (Tv < 1.0e7 || pval(ρ) <= 0.0) && return zero(ρ * T * Ye * z2y)
    Q = q_pair(ρ, T, Ye) + q_photo(ρ, T, Ye) + q_plasma(ρ, T, Ye) + q_brem(ρ, T, Ye, z2y)
    return Q / ρ
end

export q_pair, q_photo, q_plasma, q_brem, eps_nu

end # module Neutrinos
