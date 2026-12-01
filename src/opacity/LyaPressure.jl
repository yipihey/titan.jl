"""
Derived Lyman-α atomic line-profile parameters (`Δν_D`, `σ_0`, `a_v`) and single-flight
escape probability for Titan.jl v2.

Removed unsourced fits (see `docs/MISSING_PHYSICS.md`):
- The previous ad-hoc resonant force-multiplier fit (`0.35`, `M_cap = 300`, `f_band = 0.15`)
  and ad-hoc wing escape fit (`1.6`, `0.2`) and `+10 K` temperature floor have been removed.
- Full multi-frequency resonant Lyα radiation pressure (Fokker–Planck / MCRT, e.g. Smith
  et al. 2017) is listed under `docs/MISSING_PHYSICS.md`.
"""
module LyaPressure

using ..Constants: C_LIGHT, H_PLANCK, K_BOLTZ, M_H, CHI_H_ERG, E_CHARGE, M_E
using ..FermiDirac: pval

const NU_LYA      = 0.75 * CHI_H_ERG / H_PLANCK          # 2.466e15 Hz (1215.67 Å)
const A_LYA       = 6.265e8                              # Einstein A_{2p→1s} [s⁻¹]
const F_LYA       = 0.416197                             # oscillator strength f_{1s→2p}
const SIGMA_0_REF = (sqrt(π) * E_CHARGE^2 / (M_E * C_LIGHT)) * F_LYA /
                    (NU_LYA * sqrt(2.0 * K_BOLTZ * 1.0e4 / M_H) / C_LIGHT) # 5.898e-14 cm² at 10⁴ K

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
    lya_escape_prob(τ0, T) -> β ∈ (0, 1]

Exact derived Sobolev / homogeneous-slab single-flight escape probability
`β(τ_0) = (1 - exp(-τ_0)) / τ_0` (using its exact Taylor series `1 - τ_0/2 + τ_0²/6`
for `τ_0 < 10⁻⁴`). Smooth and AD-safe for all `τ_0 ≥ 0`.
"""
@inline function lya_escape_prob(τ0, T)
    S = promote_type(typeof(τ0), typeof(T), Float64)
    τv = pval(τ0)
    τv <= 0.0 && return one(S)
    if τv < 1.0e-4
        return one(S) - 0.5 * τ0 + (τ0 * τ0) / 6.0
    elseif τv > 700.0
        return one(S) / τ0
    end
    return -expm1(-τ0) / τ0
end

export NU_LYA, A_LYA, F_LYA, lya_doppler_width, lya_sigma0_av, lya_escape_prob

end # module LyaPressure
