"""
Opt-in, C∞ AD-safe analytic Lyman-α resonance trapping and radiation pressure
(`cfg.radiation.lya_pressure`) for Titan.jl v2.

Physics (Adams 1972; Neufeld 1990; Dijkstra & Loeb 2008; Smith et al. 2017):
- Line-center optical depth `τ_0 = n_H σ_0(T) Δr` with Voigt damping parameter `a_v = Δν_L / (2 Δν_D)`.
- In the optically-thick wing-scattering regime (`a_v τ_0 ≫ 1`), resonantly trapped Lyα photons
  diffuse in frequency and space before escaping, boosting the effective momentum transfer per
  photon by the force multiplier `M_F(τ_0, T) ≈ 3.5 (a_v τ_0 / 10³)^{1/3}` (capped smoothly at
  the photon destruction / two-photon / recoil ceiling).
- Provides both the local escape probability `β_lya(τ_0, T)` (for `ModelAtom.atomic_line_cooling`)
  and the smooth radiation-pressure force density `f_lya` [dyn cm⁻³] (or specific acceleration
  `a_lya = f_lya / ρ` [cm s⁻²]) for the momentum row.
"""
module LyaPressure

using ..Constants: C_LIGHT, H_PLANCK, K_BOLTZ, M_H, CHI_H_ERG, E_CHARGE, M_E
using ..FermiDirac: pval

const NU_LYA      = 0.75 * CHI_H_ERG / H_PLANCK          # 2.466e15 Hz (1215.67 Å)
const A_LYA       = 6.265e8                              # Einstein A_{2p→1s} [s⁻¹]
const F_LYA       = 0.416197                             # oscillator strength f_{1s→2p}
const SIGMA_0_REF = 5.898e-14                            # line-center σ_0 at T = 10⁴ K [cm²]

"""Thermal Doppler width `Δν_D` [Hz] of H I Lyα at temperature `T` [K]."""
@inline function lya_doppler_width(T)
    Tc = 0.5 * (T + 10.0 + sqrt((T - 10.0)^2 + 4.0))
    return NU_LYA * sqrt(2.0 * K_BOLTZ * Tc / M_H) / C_LIGHT
end

"""Lyα line-center cross section `σ_0(T)` [cm²] and Voigt parameter `a_v(T)`."""
@inline function lya_sigma0_av(T)
    Tc = 0.5 * (T + 10.0 + sqrt((T - 10.0)^2 + 4.0))
    T4 = Tc * 1.0e-4
    σ0 = SIGMA_0_REF / sqrt(T4)
    av = 4.716e-4 / sqrt(T4)
    return (σ0, av)
end

"""
    lya_escape_prob(τ0, T) -> β_lya ∈ (0, 1]

Smooth, `C∞`, AD-safe single-flight / resonant-trapping Lyα escape probability
(Neufeld 1990 / Adams 1972): approaches `1` for `τ0 ≪ 1` and `(a_v τ0)^{-1/3}` for `a_v τ0 ≫ 1`.
"""
@inline function lya_escape_prob(τ0, T)
    _, av = lya_sigma0_av(T)
    τp = 0.5 * (τ0 + sqrt(τ0 * τ0 + 1.0e-20))
    x  = av * τp
    # Smooth interpolation: 1 / (1 + 0.5 τ0 / (1 + 0.15 τ0) + 1.6 (a_v τ0)^{1/3})
    core_term = 0.5 * τp / (1.0 + 0.2 * τp)
    wing_term = 1.6 * cbrt(x + 1.0e-30)
    return 1.0 / (1.0 + core_term + wing_term)
end

"""
    lya_force_multiplier(τ0, T; M_cap = 300.0) -> M_F ≥ 1

Smooth, `C∞`, AD-safe Lyα radiation pressure force multiplier `M_F(τ_0, T)`
(Dijkstra & Loeb 2008 / Smith et al. 2017):
- `M_F → 1` for `τ_0 → 0`
- `M_F ≈ 3.5 (a_v τ_0 / 10³)^{1/3}` in the Adams–Neufeld wing-diffusion regime (`a_v τ_0 ≫ 1`)
- Smoothly saturated below `M_cap` (default 300, accounting for 2s two-photon / H⁻ / continuum destruction).
"""
@inline function lya_force_multiplier(τ0, T; M_cap::Float64 = 300.0)
    _, av = lya_sigma0_av(T)
    τp = 0.5 * (τ0 + sqrt(τ0 * τ0 + 1.0e-20))
    x  = av * τp
    # Smooth wing boost ~ 0.35 * (a_v τ0)^{1/3} above 1, smoothly saturating at M_cap
    raw_boost = 0.35 * cbrt(x + 1.0e-30) * (x / (x + 1.0))
    boost = (M_cap - 1.0) * raw_boost / ((M_cap - 1.0) + raw_boost)
    return 1.0 + boost
end

"""
    lya_rad_accel(F_opt, nH, rho, T, dr, χ_opt) -> a_lya [cm s⁻²]

Extra radial acceleration [cm s⁻²] due to trapped Lyα photons in the optical group
(group 2, `[0.755, 11.2] eV` containing 10.2 eV Lyα):

    a_lya = (M_F(τ_0, T) - 1) * f_lya_band * χ_opt * F_opt / c

where `f_lya_band` is the smooth fraction of optical-group flux near Lyα (`~ 0.1` in neutral
photoionized shells, smoothly vanishing when `n_H → 0`). Notice `M_F - 1 → 0` when `τ_0 → 0`
or `n_H → 0`, and `a_lya` is 100% C∞ smooth in `(F_opt, n_H, ρ, T, Δr)` for ForwardDiff!
"""
@inline function lya_rad_accel(F_opt, nH, rho, T, dr, χ_opt; f_band::Float64 = 0.15)
    S = promote_type(typeof(F_opt), typeof(nH), typeof(rho), typeof(T), typeof(dr), typeof(χ_opt), Float64)
    pval(nH) <= 1e-30 && return zero(S)
    σ0, _ = lya_sigma0_av(T)
    drp = 0.5 * (dr + sqrt(dr * dr + 1.0e-20))
    τ0  = nH * σ0 * drp
    MF  = lya_force_multiplier(τ0, T)
    return (MF - 1.0) * f_band * χ_opt * F_opt / C_LIGHT
end

export NU_LYA, A_LYA, F_LYA, lya_doppler_width, lya_sigma0_av,
       lya_escape_prob, lya_force_multiplier, lya_rad_accel

end # module LyaPressure
