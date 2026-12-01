"""
Unified, Maxwell-consistent analytical Helmholtz free-energy EOS for Titan.jl v2.

Covers primordial and metal-enriched astrophysical gas across
`ρ = 10⁻²⁴ … 10⁸ g cm⁻³`, `T = 10 … 10¹⁰ K`, and arbitrary composition `(X, Y, Z)` or
full nuclear abundance vectors `Y_nuc` (H, He, C, N, O, Ne, Mg, Si, …, ⁵⁶Ni):

    f_tot(T, {n_i}) = f_id,heavy + f_int+ub + f_id,e± + f_Coul + f_HS + f_rep   [erg cm⁻³]

Key properties:
- Single source of truth for both non-LTE kinetics (`delta_mu_ex`) and LTE equilibrium
  (`eos_lte`, `eos_full_ion`, `LteCache`), guaranteeing zero jump in the non-LTE → LTE limit.
- Zero module-level mutable globals and zero ENV lookups.
- Arbitrary `(X, Y, Z)` energy zero offset `u_offset(X)` (cold H₂ + neutral He ground state).
- Generalized heavy-ion moments `HeavyIons` supporting arbitrary `NucNet` cores (including
  O/Si/Ni pair-instability cores with relativistic `e±` pairs and `Γ₁ < 4/3`).
- Trace primordial ions (`H⁻, H₂⁺, Li, Li⁺, D, D⁺, HD`) included in `f_total` and `eos_nonlte_dens`.
"""
module FreeEnergyEOS

using ForwardDiff
using LinearAlgebra
using ..Constants: K_BOLTZ, H_PLANCK, H_BAR, C_LIGHT, EV_ERG, E_CHARGE, A_RAD, A_BOHR,
                   M_E, M_P, M_H, M_D, M_HE, M_AMU, N_AVOG,
                   CHI_HM_ERG, CHI_H_ERG, CHI_HE1_ERG, CHI_HE2_ERG,
                   D0_H2_ERG, D0_H2P_ERG, D0_HD_ERG
using ..FermiDirac
using ..FermiDirac: pval, electron_f, electron_pe

const HA_ERG = E_CHARGE^2 / A_BOHR
const RY_ERG = 0.5 * HA_ERG

# Ground-state energies [erg] (energy zero: H⁺ = 0, He = 0, D⁺ = 0, Li⁺ = 0)
const E0_H    = -CHI_H_ERG
const E0_HP   = 0.0
const E0_H2   = -(2.0 * CHI_H_ERG + D0_H2_ERG)
const E0_HM   = -(CHI_H_ERG + CHI_HM_ERG)
const E0_H2P  = -(CHI_H_ERG + D0_H2P_ERG)
const E0_HE   = 0.0
const E0_HEP  = CHI_HE1_ERG
const E0_HEPP = CHI_HE1_ERG + CHI_HE2_ERG
const E0_LI   = -5.39171476 * EV_ERG
const E0_LIP  = 0.0
const E0_D    = -CHI_H_ERG
const E0_DP   = 0.0
const E0_HD   = -(2.0 * CHI_H_ERG + D0_HD_ERG)

"""Exact cold molecular-H₂ + neutral-He energy offset [erg g⁻¹] for arbitrary hydrogen mass fraction `X`."""
@inline u_offset(X::Real) = (X / M_H) * (CHI_H_ERG + 0.5 * D0_H2_ERG)

# ==============================================================================
# 1. Potekhin & Chabrier (2000, PRE 62, 8554) ion-ion OCP & ion-electron screening
# ==============================================================================
const PC_A1   = -0.907347
const PC_A2   = 0.62849
const PC_A3   = -sqrt(3.0) / 2.0 - PC_A1 / sqrt(PC_A2)
const PC_B1   = 4.50e-3
const PC_B2   = 170.0
const PC_B3   = -8.4e-5
const PC_B4   = 3.70e-3
const PC_CINF = (18.0 / 175.0) * (12.0 / π)^(2.0 / 3.0)

"""Potekhin & Chabrier (2000) eq. (16): liquid OCP reduced excess free energy `f_ii(Γ)`."""
@inline function f_ii_pc00(Γ)
    sG = sqrt(Γ)
    if pval(Γ) < 1e-6
        t = Γ / PC_A2
        term1 = PC_A1 * (sG * Γ / sqrt(PC_A2)) * (2.0 / 3.0 - t * (0.2 - t * (3.0 / 28.0)))
        term2 = 2.0 * PC_A3 * (sG * Γ) * (1.0 / 3.0 - Γ * (0.2 - Γ / 7.0))
        term3 = PC_B1 * (Γ * Γ / (2.0 * PC_B2))
        term4 = 0.5 * PC_B3 * log1p(Γ * Γ / PC_B4)
        return term1 + term2 + term3 + term4
    end
    q  = sG / sqrt(PC_A2)
    t1 = PC_A1 * (sqrt(Γ * (PC_A2 + Γ)) - PC_A2 * asinh(q))
    t2 = 2.0 * PC_A3 * (sG - atan(sG))
    t3 = PC_B1 * (Γ - PC_B2 * log1p(Γ / PC_B2))
    t4 = 0.5 * PC_B3 * log1p(Γ * Γ / PC_B4)
    return t1 + t2 + t3 + t4
end

"""Potekhin & Chabrier (2000) eqs. (22)-(24): ion-electron screening `f_ie(Γ_e, r_s, x_r, Z)`."""
@inline function f_ie_pc00(Γe, rs, xr, Z)
    Zeff = pval(Z) < 1.0 ? one(Z) : Z
    cDH  = (Zeff / sqrt(3.0)) * ((1.0 + Zeff)^1.5 - 1.0 - Zeff^1.5)
    Z13  = cbrt(Zeff)
    sZ   = sqrt(Zeff)
    cTF  = PC_CINF * Zeff * Zeff * Z13 * (1.0 - 1.0 / Z13 + 0.2 / sZ)
    a    = 1.11 * Zeff^0.475
    lnZ  = log(Zeff)
    b    = 0.2 + 0.078 * lnZ * lnZ
    ν    = 1.16 + 0.08 * lnZ
    sGe  = sqrt(Γe)
    Geν  = Γe^ν
    zrs  = Zeff / rs
    g1   = 1.0 + 0.78 / (21.0 + Γe * zrs * zrs * zrs) * sqrt(Γe / Zeff)
    rs2_over_den = pval(rs) > 1.0 ? 1.0 / (6.0 + 1.0 / (rs * rs)) : (rs * rs) / (1.0 + 6.0 * rs * rs)
    g2_over_rs   = 1.0 / rs + ((Zeff - 1.0) / 9.0) * (1.0 + 1.0 / (0.001 * Zeff * Zeff + 2.0 * Γe)) * rs2_over_den
    xr2  = xr * xr
    if pval(xr) > 10.0
        ix = 1.0 / xr
        h1 = (0.2 + ix * ix) / (0.2 + 0.37 / sZ + 0.18 * ix / sqrt(sZ) + ix * ix)
    else
        h1 = (1.0 + 0.2 * xr2) / (1.0 + 0.18 * xr / sqrt(sZ) + 0.37 * xr2 / sZ + 0.2 * xr2)
    end
    h2  = 1.0 / sqrt(1.0 + xr2)
    num = cDH * sGe + cTF * a * Geν * g1 * h1
    den = 1.0 + (b * sGe + a * Geν * g2_over_rs) * h2
    return -Γe * num / den
end

# ==============================================================================
# 2. Karasiev, Sjostrom, Dufty & Trickey (2014) electron exchange-correlation f_ee
# ==============================================================================
const K_LAM = cbrt(4.0 / (9.0 * π))
const K_B1 = 0.283997; const K_B2 = 48.932154; const K_B3 = 0.370919; const K_B4 = 61.095357
const K_B5 = sqrt(1.5) / K_LAM * K_B3
const K_C1 = 0.870089; const K_C2 = 0.193077;  const K_C3 = 2.414644
const K_D1 = 0.579824; const K_D2 = 94.537454; const K_D3 = 97.839603; const K_D4 = 59.939999; const K_D5 = 24.388037
const K_E1 = 0.212036; const K_E2 = 16.731249; const K_E3 = 28.485792; const K_E4 = 34.028876; const K_E5 = 17.235515

@inline function f_ee_ksdt(rs, t, Γe)
    tv = pval(t)
    if tv > 1.0
        u = 1.0 / t; u2 = u * u; u4 = u2 * u2
        su = sqrt(u)
        tu = tanh(u); tsu = tanh(su)
        a = 0.610887 * tu * (1.7035 - 0.09227 * u + 3.04363 * u2 + 0.75 * u4) / (5.1105 + 8.31051 * u2 + u4)
        b = tsu * (K_B3 + K_B2 * u2 + K_B1 * u4) / (K_B5 + K_B4 * u2 + u4)
        d = tsu * (K_D3 + K_D2 * u2 + K_D1 * u4) / (K_D5 + K_D4 * u2 + u4)
        e = tu * (K_E3 + K_E2 * u2 + K_E1 * u4) / (K_E5 + K_E4 * u2 + u4)
        c = (K_C1 + K_C2 * exp(-K_C3 * u)) * e
    else
        t2 = t * t; t4 = t2 * t2
        invt = 1.0 / t
        tu  = tv < 1e-2 ? one(t) : tanh(invt)
        tsu = tv < 1e-4 ? one(t) : tanh(sqrt(invt))
        a = 0.610887 * tu * (0.75 + 3.04363 * t2 - 0.09227 * t * t2 + 1.7035 * t4) / (1.0 + 8.31051 * t2 + 5.1105 * t4)
        b = tsu * (K_B1 + K_B2 * t2 + K_B3 * t4) / (1.0 + K_B4 * t2 + K_B5 * t4)
        d = tsu * (K_D1 + K_D2 * t2 + K_D3 * t4) / (1.0 + K_D4 * t2 + K_D5 * t4)
        e = tu * (K_E1 + K_E2 * t2 + K_E3 * t4) / (1.0 + K_E4 * t2 + K_E5 * t4)
        c = (K_C1 + K_C2 * (tv < 1e-3 ? zero(t) : exp(-K_C3 * invt))) * e
    end
    srs = sqrt(rs)
    return -Γe * (a + b * srs + c * rs) / (1.0 + d * srs + e * rs)
end

# ==============================================================================
# 3. Generalized Heavy-Ion Summary (Arbitrary Z > 2 NucNet composition)
# ==============================================================================
# Heavy metals (Z > 2) are treated as fully ionized nuclei (charge Z_i) with
# bare-ion PC00/KSDT14 Coulomb screening and fixed atomic binding energy χ_i.
# Partial ionization stages for Z > 2 are not solved in the free-energy
# minimizer (see docs/MISSING_PHYSICS.md). Because n_e,I is independent of T
# and linear in ρ, eos_nonlte_dens matches f_total to machine precision in both
# pressure and internal energy for any Z ≥ 0.

@inline _lam3(m, T) = (H_PLANCK * H_PLANCK / (2.0 * π * m * K_BOLTZ * T))^1.5
# IEEE-754 guard: for n ≤ 1e-100 cm⁻³, n kT < 10⁻¹¹⁴ erg cm⁻³ while ∂(log n)/∂n = 1/n overflows subnormal Float64
@inline _fid_term(n, m, T, gnuc::Float64) =
    pval(n) > 1.0e-100 ? n * (log(n) + log(_lam3(m, T) / gnuc) - 1.0) : zero(n * T)

"""
Compact summary of all heavy ions (`Z > 2`, e.g., C, N, O, Ne, Mg, Si, …, ⁵⁶Ni)
for `f_total`, `f_coulomb`, and `eos_nonlte_dens`. Zero heap allocations!
"""
struct HeavyIons{T}
    active::Bool
    n_I::T           # total heavy-ion number density [cm⁻³]
    n_I_ion::T       # ionized heavy-ion number density [cm⁻³]
    ne_I::T          # free electrons contributed by heavy ions [cm⁻³]
    zbar_I::T        # mean ion charge ne_I / n_I_ion (≥ 1)
    z53_I::T         # linear-mixing effective charge (Σ n_k Z_k^{5/3} / n_I_ion)^{3/5}
    f_id_I::T        # translational + binding free energy [erg cm⁻³]
    e_ion_I::T       # exact ionization internal energy Σ n_k χ_k [erg cm⁻³]
    de_ion_dlnT::T   # 0 (retained for struct layout compatibility)
end

function empty_heavy_ions(::Type{T}) where {T}
    z = zero(T)
    return HeavyIons{T}(false, z, z, z, one(T), one(T), z, z, z)
end

@inline function scale_heavy_ions(hi::HeavyIons{T}, λ) where {T}
    !hi.active && return hi
    nI   = λ * hi.n_I
    nIi  = λ * hi.n_I_ion
    neI  = λ * hi.ne_I
    S    = typeof(nI)
    z0   = zero(S)
    zb   = S(hi.zbar_I)
    z53  = S(hi.z53_I)
    return HeavyIons{S}(true, nI, nIi, neI, zb, z53, z0, z0, z0)
end

# Default CNO mixture for (X, Y, Z) calls without a nuclear network (NIST ASD total binding energies)
const CNO_FRACS = (0.20, 0.06, 0.74)
const CNO_M     = (12.011 * M_AMU, 14.007 * M_AMU, 15.999 * M_AMU)
const CNO_Z     = (6.0, 7.0, 8.0)
const CNO_CHI   = (489.99 * EV_ERG, 667.05 * EV_ERG, 871.41 * EV_ERG)

"""
    cno_heavy_ions(ρ, T, Z; fully_ionized=true) -> HeavyIons

Build `HeavyIons` for a fully ionized CNO metallicity mass fraction `Z` at `(ρ, T)`
using NIST ASD total atomic binding energies. Partial ionization stages for `Z > 2`
are not modeled (see `docs/MISSING_PHYSICS.md`).
"""
function cno_heavy_ions(ρ, T, Z::Float64; fully_ionized::Bool = true)
    S = promote_type(typeof(ρ), typeof(T), Float64)
    if Z <= 0.0
        return empty_heavy_ions(S)
    end
    kT = K_BOLTZ * T
    n_I = zero(S); n_I_ion = zero(S); ne_I = zero(S); z53_sum = zero(S)
    f_id = zero(S); e_ion = zero(S)
    for i in 1:3
        ni = ρ * Z * CNO_FRACS[i] / CNO_M[i]
        zi = CNO_Z[i]
        chi_i = CNO_CHI[i]
        n_I     += ni
        n_I_ion += ni
        ne_I    += zi * ni
        z53_sum += ni * zi^(5.0 / 3.0)
        f_id    += kT * _fid_term(ni, CNO_M[i], T, 1.0)
        e_ion   += ni * chi_i
    end
    zbar = pval(n_I_ion) > 0.0 ? ne_I / n_I_ion : S(7.5)
    z53  = pval(n_I_ion) > 0.0 ? (z53_sum / n_I_ion)^0.6 : S(7.5)
    return HeavyIons{S}(true, n_I, n_I_ion, ne_I, zbar, z53, f_id, e_ion, zero(S))
end

"""
    nuc_heavy_ions(ρ, T, Y_nuc, Z_vec, A_vec; fully_ionized=true, include_light=false) -> HeavyIons

Build fully ionized `HeavyIons` from an arbitrary nuclear molar-abundance vector
`Y_nuc` (`Y_i = X_i / A_i`) for all isotopes with `Z_i > 2` (or all isotopes if
`include_light = true`).
"""
function nuc_heavy_ions(ρ, T, Y_nuc::AbstractVector, Z_vec::AbstractVector{Float64},
                        A_vec::AbstractVector{Float64};
                        fully_ionized::Bool = true, include_light::Bool = false)
    S = promote_type(typeof(ρ), typeof(T), eltype(Y_nuc), Float64)
    kT = K_BOLTZ * T
    n_I = zero(S); n_I_ion = zero(S); ne_I = zero(S); z53_sum = zero(S)
    f_id = zero(S); e_ion = zero(S)
    any_active = false
    @inbounds for i in eachindex(Y_nuc)
        zi = Z_vec[i]
        if !include_light && zi <= 2.0
            continue
        end
        yi = Y_nuc[i]
        pval(yi) <= 0.0 && continue
        any_active = true
        ni = ρ * N_AVOG * yi
        mi = A_vec[i] * M_AMU
        # Thomas-Fermi total atomic binding energy approximation: χ_Z ≈ 15.73 Z^{7/3} eV (for Z > 2)
        chi_i = zi > 2.0 ? (15.73 * zi^(7.0 / 3.0) * EV_ERG) : zero(Float64)
        n_I     += ni
        n_I_ion += ni
        ne_I    += zi * ni
        z53_sum += ni * (zi > 0.0 ? zi^(5.0 / 3.0) : 0.0)
        f_id    += kT * _fid_term(ni, mi, T, 1.0)
        e_ion   += ni * chi_i
    end
    !any_active && return empty_heavy_ions(S)
    zbar = pval(n_I_ion) > 0.0 ? max(ne_I / n_I_ion, one(S)) : one(S)
    z53  = pval(n_I_ion) > 0.0 && pval(z53_sum) > 0.0 ? (z53_sum / n_I_ion)^0.6 : one(S)
    return HeavyIons{S}(true, n_I, n_I_ion, ne_I, zbar, z53, f_id, e_ion, zero(S))
end

"""Combined non-ideal Coulomb free energy density `f_Coul = (F_ee + F_ii + F_ie) / V` [erg cm⁻³]."""
function f_coulomb(ne, nHp, nHep, nHepp, hi::HeavyIons, T; n_extra1 = zero(ne))
    # IEEE-754 guard: for ne ≤ 1e-30 cm⁻³, Γ_e < 1e-15 (|f_coul/f_id| < 1e-25) while t = T/T_F ∝ ne^(-2/3) overflows t³
    pval(ne) <= 1.0e-30 && return zero(ne * T)
    kT = K_BOLTZ * T
    ae = cbrt(3.0 / (4.0 * π * ne))
    rs = ae / A_BOHR
    Γe = E_CHARGE * E_CHARGE / (ae * kT)
    pF = H_BAR * cbrt(3.0 * π * π * ne)
    xr = pF / (M_E * C_LIGHT)
    TF_nr = (pF * pF) / (2.0 * M_E * K_BOLTZ)
    t  = T / TF_nr
    f  = ne * f_ee_ksdt(rs, t, Γe)

    # Z = 1 singly-charged ions (H⁺, He⁺, plus trace D⁺, H₂⁺, Li⁺)
    nZ1 = nHp + nHep + n_extra1
    if pval(nZ1) >= 0.0
        f += nZ1 * (f_ii_pc00(Γe) + f_ie_pc00(Γe, rs, xr, 1.0))
    end
    # Z = 2 ions (He²⁺)
    if pval(nHepp) >= 0.0
        Γ2 = Γe * 2.0 * cbrt(4.0)
        f += nHepp * (f_ii_pc00(Γ2) + f_ie_pc00(Γe, rs, xr, 2.0))
    end
    # Arbitrary heavy ions (Z > 2) via exact linear-mixing effective charge
    if hi.active && pval(hi.n_I_ion) > 0.0
        Γ_I = Γe * hi.z53_I * cbrt(hi.z53_I * hi.z53_I)
        f += hi.n_I_ion * (f_ii_pc00(Γ_I) + f_ie_pc00(Γe, rs, xr, hi.zbar_I))
    end
    return kT * f
end

# ==============================================================================
# 4. Dense Neutral Fluid: C∞ Density-Softened BMCSL + Soft-Core Repulsion
# ==============================================================================
struct HSPar
    d0_H::Float64;  T_H::Float64;  c1_H::Float64;  c2_H::Float64;  dmin_H::Float64
    d0_H2::Float64; T_H2::Float64; c1_H2::Float64; c2_H2::Float64; dmin_H2::Float64
    d0_He::Float64; T_He::Float64; c1_He::Float64; c2_He::Float64; dmin_He::Float64
    η_star::Float64
    ε_rep_eV::Float64
    dc_H2::Float64; dc_H::Float64; dc_He::Float64
    α_ub_H::Float64; α_ub_He::Float64; α_ub_H2::Float64
end

const DEFAULT_HSPAR = HSPar(
    4.6, 3.25e4, 4.0, 0.5, 0.9,
    5.6, 1.8e4,  1.6, 0.5, 1.3,
    4.5, 4.0e4,  2.2, 0.5, 0.9,
    0.50,
    18.0,
    2.45, 1.85, 1.95,
    1.0, 1.0, 1.0,
)

@inline function _d_soft(T, d0, T0, c1, c2, dmin)
    t = T / T0
    d = d0 / (1.0 + log1p(c1 * sqrt(t)) + t / (1.0 + log1p(c2 * t)))
    return A_BOHR * (dmin + 0.5 * (d - dmin) + 0.5 * sqrt((d - dmin)^2 + (0.15 * dmin)^2))
end

@inline d_H(T, p::HSPar = DEFAULT_HSPAR)  = _d_soft(T, p.d0_H,  p.T_H,  p.c1_H,  p.c2_H,  p.dmin_H)
@inline d_H2(T, p::HSPar = DEFAULT_HSPAR) = _d_soft(T, p.d0_H2, p.T_H2, p.c1_H2, p.c2_H2, p.dmin_H2)
@inline d_He(T, p::HSPar = DEFAULT_HSPAR) = _d_soft(T, p.d0_He, p.T_He, p.c1_He, p.c2_He, p.dmin_He)

@inline function _bmcsl_h(x)
    omx = 1.0 - x
    if pval(x) < 1e-3
        num = 1.5 - x * (1.0/3.0 + x * (1.0/12.0 + x * (1.0/30.0 + x * (1.0/60.0 + x * (1.0/105.0 + x / 168.0)))))
        return num / (omx * omx)
    end
    return (x + omx * omx * log1p(-x)) / (x * x * omx * omx)
end

function f_hs_bmcsl(nH2, nH, nHe, nHp, nHep, nHepp, T; par::HSPar = DEFAULT_HSPAR)
    ξ0 = nH2 + nH + nHe
    d2 = d_H2(T, par); d1 = d_H(T, par); dhe = d_He(T, par)
    ξ1_0 = 0.5 * (nH2 * d2 + nH * d1 + nHe * dhe)
    ξ2_0 = π * (nH2 * d2 * d2 + nH * d1 * d1 + nHe * dhe * dhe)
    η0   = (π / 6.0) * (nH2 * d2^3 + nH * d1^3 + nHe * dhe^3)
    q     = η0 / par.η_star
    inv_f = 1.0 / sqrt(1.0 + q * q)
    s     = cbrt(inv_f)
    ξ1    = s * ξ1_0
    ξ2    = s * s * ξ2_0
    η     = inv_f * η0
    Φ     = -ξ0 * log1p(-η) + ξ1 * ξ2 / (1.0 - η) + (ξ2 * ξ2 * ξ2 / (36.0 * π)) * _bmcsl_h(η)
    v2 = (π / 6.0) * (par.dc_H2 * A_BOHR)^3
    v1 = (π / 6.0) * (par.dc_H  * A_BOHR)^3
    vh = (π / 6.0) * (par.dc_He * A_BOHR)^3
    ηc = nH2 * v2 + nH * v1 + nHe * vh + nHp * (0.5 * v2) + (nHep + nHepp) * vh
    f_rep = (par.ε_rep_eV * EV_ERG) * ξ0 * ηc * ηc
    return K_BOLTZ * T * Φ + f_rep
end

# ==============================================================================
# 5. Internal Partition Functions & Self-Consistent Potekhin (1996) Unbounding
# ==============================================================================
const NH_LV  = 50
const NHE_LV = 35

const HI_DATA = [(CHI_H_ERG * (1.0 - 1.0 / n^2), 4.0 * n^2,
                  (4.0 * π / 3.0) * (A_BOHR * n * sqrt((7.0 * n^2 + 5.0) / 4.0))^3) for n in 1:NH_LV]

const _CHIANTI_HE1_ELVLC = normpath(joinpath(@__DIR__, "..", "..", "data", "chianti", "he_1.elvlc"))

const HEI_DATA = let
    v1 = (4.0 * π / 3.0) * (0.78 * A_BOHR)^3
    _v_he1_n(n::Int) = n == 1 ? v1 : (4.0 * π / 3.0) * (A_BOHR * n * sqrt((7.0 * n^2 + 5.0) / 4.0))^3
    lv = Tuple{Float64,Float64,Float64}[]
    if isfile(_CHIANTI_HE1_ELVLC)
        # Group fine-structure levels into LS terms identically to ModelAtom.build_he1
        hc = H_PLANCK * C_LIGHT
        tkeys = Tuple{String,Int,String}[]
        tid   = Dict{Tuple{String,Int,String},Int}()
        gT = Float64[]; ET = Float64[]; nT = Int[]
        for ln in eachline(_CHIANTI_HE1_ELVLC)
            strip(ln) == "-1" && break
            p = split(ln); length(p) < 7 && continue
            idx = parse(Int, p[1])
            conf = String(p[2])
            mult = parse(Int, p[end - 4])
            Lsym = String(p[end - 3])
            Jval = parse(Float64, p[end - 2])
            Eo = parse(Float64, p[end - 1])
            Et = parse(Float64, p[end])
            Ecm = (Eo > 0.0 || idx == 1) ? Eo : Et
            k = (conf, mult, Lsym)
            if !haskey(tid, k)
                push!(tkeys, k)
                tid[k] = length(tkeys)
                push!(gT, 0.0); push!(ET, 0.0)
                m = match(r"(\d+)[spdfghi]\d*$", conf)
                push!(nT, parse(Int, m.captures[1]))
            end
            t = tid[k]
            g = 2.0 * Jval + 1.0
            gT[t] += g
            ET[t] += g * Ecm * hc
        end
        for t in eachindex(tkeys)
            push!(lv, (ET[t] / gT[t], gT[t], _v_he1_n(nT[t])))
        end
        for n in 6:NHE_LV
            push!(lv, (CHI_HE1_ERG - RY_ERG / n^2, 4.0 * n^2, _v_he1_n(n)))
        end
    else
        v2 = _v_he1_n(2)
        append!(lv, Tuple{Float64,Float64,Float64}[
            (0.0, 1.0, v1),
            (19.8196 * EV_ERG, 3.0, v2), (20.6158 * EV_ERG, 1.0, v2),
            (20.9641 * EV_ERG, 9.0, v2), (21.2180 * EV_ERG, 3.0, v2),
        ])
        for n in 3:NHE_LV
            push!(lv, (CHI_HE1_ERG - RY_ERG / n^2, 4.0 * n^2, _v_he1_n(n)))
        end
    end
    lv
end

const HEII_DATA = [(CHI_HE2_ERG * (1.0 - 1.0 / n^2), 2.0 * n^2,
                    (4.0 * π / 3.0) * (0.5 * A_BOHR * n * sqrt((7.0 * n^2 + 5.0) / 4.0))^3) for n in 1:NHE_LV]

# Bound ro-vibrational level list of X¹Σ⁺_g H₂ from Huber & Herzberg (1979) Dunham
# constants (yields 258 bound states vs 302 in ExoMol RACPPK; Z_Dunham / Z_ExoMol = 0.979
# at 4000 K and 0.954 at 6000 K; see docs/MISSING_PHYSICS.md).
const H2_BOUND_LEVELS = let
    ωe   = 4401.213
    ωexe = 121.336
    ωeye = 0.8129
    Be   = 60.8530
    αe   = 3.0622
    γe   = 0.0577
    De   = 0.0471
    βe   = -0.0027
    D0_cm = 36118.0696
    E00 = 0.5 * ωe - 0.25 * ωexe + 0.125 * ωeye
    Es = Float64[]
    gs = Float64[]
    hc = H_PLANCK * C_LIGHT
    for v in 0:14
        vp = v + 0.5
        Gv = ωe * vp - ωexe * vp^2 + ωeye * vp^3 - E00
        Gv >= D0_cm && break
        Bv = max(Be - αe * vp + γe * vp^2, 0.0)
        Dv = max(De + βe * vp, 0.0)
        E_prev = Gv - 1.0
        for J in 0:35
            jj = Float64(J * (J + 1))
            Evj = Gv + Bv * jj - Dv * jj * jj
            # Stop past dissociation threshold or centrifugal turnover
            (Evj >= D0_cm || Evj <= E_prev) && break
            E_prev = Evj
            push!(Es, Evj * hc)
            push!(gs, (iseven(J) ? 1.0 : 3.0) * (2.0 * J + 1.0))
        end
    end
    (E = Es, g = gs)
end

const V_H2_UNIT = (4.0 * π / 3.0) * (1.48 * A_BOHR)^3

"""
    lnZ_atom(data, T, nc, α3)

Log of Potekhin-unbounded atomic partition function `ln Z_w(T, n_c)`.
Also used directly by `ModelAtom` so level unbounding matches EOS identically.
"""
function lnZ_atom(data::Vector{Tuple{Float64,Float64,Float64}}, T, nc, α3::Float64 = 1.0)
    kT = K_BOLTZ * T
    v1 = data[1][3]
    shift = -nc * α3 * v1
    s = zero(T + nc)
    @inbounds for i in eachindex(data)
        Ei, gi, vi = data[i]
        arg = -Ei / kT - nc * α3 * (vi - v1)
        pval(arg) > -700.0 && (s += gi * exp(arg))
    end
    return shift + log(s)
end

"""Log of Potekhin-unbounded H₂ ro-vibrational partition function `ln Z_w,H2(T, n_c)`."""
function lnZ_H2(T, nc; par::HSPar = DEFAULT_HSPAR)
    α3 = par.α_ub_H2^3
    kT = K_BOLTZ * T
    ub = -nc * α3 * V_H2_UNIT
    s = zero(T)
    Es = H2_BOUND_LEVELS.E
    gs = H2_BOUND_LEVELS.g
    @inbounds for i in eachindex(Es)
        arg = -Es[i] / kT
        pval(arg) > -700.0 && (s += gs[i] * exp(arg))
    end
    return ub + log(s)
end

"""Potekhin occupation-probability log-ratio `ln(w_n / w_1) = -n_c α³ (v_n - v_1)` (zero underflow!)."""
@inline function potekhin_ln_w_ratio(data::Vector{Tuple{Float64,Float64,Float64}}, n_idx::Int, nc, α3::Float64 = 1.0)
    return -nc * α3 * (data[n_idx][3] - data[1][3])
end

# ==============================================================================
# 6. Master Helmholtz Free Energy Density f_total & f_excess
# ==============================================================================
function f_nontrans_no_e(T, nH2, nH, nHp, nHe, nHep, nHepp;
                         nHm = zero(nH), nH2p = zero(nH), nLi = zero(nH), nLip = zero(nH),
                         nD = zero(nH), nDp = zero(nH), nHD = zero(nH),
                         hi::HeavyIons = empty_heavy_ions(promote_type(typeof(T), typeof(nH), Float64)),
                         coulomb::Bool = true, hs::Bool = true, par::HSPar = DEFAULT_HSPAR)
    kT = K_BOLTZ * T
    n_extra1 = nH2p + nLip + nDp
    ne = nHp + nHep + 2.0 * nHepp + n_extra1 - nHm + hi.ne_I
    nc = max(ne, zero(ne)) + nH + nH2 + nHe + nHep + nD + nHD
    f_int = hi.e_ion_I +
        nH2  * (E0_H2  - kT * lnZ_H2(T, nc; par)) +
        nH   * (E0_H   - kT * lnZ_atom(HI_DATA, T, nc, par.α_ub_H^3)) +
        nHe  * (E0_HE  - kT * lnZ_atom(HEI_DATA, T, nc, par.α_ub_He^3)) +
        nHep * (E0_HEP - kT * lnZ_atom(HEII_DATA, T, nc, par.α_ub_He^3)) +
        nHepp * E0_HEPP +
        nHm  * E0_HM +
        nH2p * (E0_H2P - kT * log(max(T / 42.7, one(T)))) +
        nLi  * E0_LI +
        nLip * E0_LIP +
        nD   * (E0_D - kT * lnZ_atom(HI_DATA, T, nc, par.α_ub_H^3)) +
        nHD  * (E0_HD - kT * lnZ_H2(T, nc; par))
    f_c = coulomb ? f_coulomb(ne, nHp, nHep, nHepp, hi, T; n_extra1) : zero(f_int)
    f_h = hs ? f_hs_bmcsl(nH2 + nHD, nH + nD, nHe, nHp + nDp, nHep, nHepp, T; par) : zero(f_int)
    return f_int + f_c + f_h
end

"""
    f_total(T, nH2, nH, nHp, nHe, nHep, nHepp; ...) -> f [erg cm⁻³]

Total Helmholtz free energy density of primordial/metal gas.
"""
function f_total(T, nH2, nH, nHp, nHe, nHep, nHepp;
                 nHm = zero(nH), nH2p = zero(nH), nLi = zero(nH), nLip = zero(nH),
                 nD = zero(nH), nDp = zero(nH), nHD = zero(nH),
                 hi::HeavyIons = empty_heavy_ions(promote_type(typeof(T), typeof(nH), Float64)),
                 pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                 par::HSPar = DEFAULT_HSPAR)
    kT = K_BOLTZ * T
    f_id = kT * (
        _fid_term(nH2,   2.0 * M_H,       T, 1.0) +
        _fid_term(nH,    M_H,             T, 1.0) +
        _fid_term(nHp,   M_P,             T, 2.0) +
        _fid_term(nHe,   M_HE,            T, 1.0) +
        _fid_term(nHep,  M_HE - M_E,      T, 1.0) +
        _fid_term(nHepp, M_HE - 2.0 * M_E, T, 1.0) +
        _fid_term(nHm,   M_H + M_E,       T, 1.0) +
        _fid_term(nH2p,  2.0 * M_H - M_E, T, 2.0) +
        _fid_term(nLi,   6.941 * M_AMU,   T, 2.0) +
        _fid_term(nLip,  6.941 * M_AMU,   T, 1.0) +
        _fid_term(nD,    M_D,             T, 1.0) +
        _fid_term(nDp,   M_D - M_E,       T, 3.0) +
        _fid_term(nHD,   M_H + M_D,       T, 1.0)
    ) + hi.f_id_I
    n_extra1 = nH2p + nLip + nDp
    ne = nHp + nHep + 2.0 * nHepp + n_extra1 - nHm + hi.ne_I
    f_e = (pval(ne) > 1e-100 || (pairs && pval(T) > 5e7)) ? electron_f(max(ne, zero(ne)), T; pairs)[1] : zero(f_id)
    f_nt = f_nontrans_no_e(T, nH2, nH, nHp, nHe, nHep, nHepp;
                           nHm, nH2p, nLi, nLip, nD, nDp, nHD, hi, coulomb, hs, par)
    return f_id + f_e + f_nt
end

# Ideal unperturbed partition functions (for non-LTE chemical-potential shift reference)
@inline function _lnZ_ideal(data::Vector{Tuple{Float64,Float64,Float64}}, T)
    kT = K_BOLTZ * T
    s = zero(T)
    @inbounds for i in eachindex(data)
        arg = -data[i][1] / kT
        pval(arg) > -700.0 && (s += data[i][2] * exp(arg))
    end
    return log(s)
end

"""
    f_excess_7(T, nH2, nH, nHp, nHe, nHep, nHepp, ne; ...) -> f_ex [erg cm⁻³]

Excess (non-ideal) Helmholtz free energy density with independent `ne` variable, relative
to the ideal Boltzmann unperturbed gas (same `HI_DATA`, `HEI_DATA`, `HEII_DATA`, `H2_BOUND_LEVELS`).
Partial derivatives `∂f_ex/∂n_i / (k_B T)` give exact dimensionless chemical-potential shifts
`Δμ_i^ex / (k_B T)` for `PrimordialNet` detailed balance, guaranteeing exact convergence to
`FreeEnergyEOS.equilibrate` in the LTE limit!
"""
function f_excess_7(T, nH2, nH, nHp, nHe, nHep, nHepp, ne;
                    hi::HeavyIons = empty_heavy_ions(promote_type(typeof(T), typeof(nH), Float64)),
                    pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                    par::HSPar = DEFAULT_HSPAR)
    kT = K_BOLTZ * T
    nc = max(ne, zero(ne)) + nH + nH2 + nHe + nHep
    z0 = zero(nc)
    f_ub_shift =
        nH2  * kT * (lnZ_H2(T, z0; par) - lnZ_H2(T, nc; par)) +
        nH   * kT * (_lnZ_ideal(HI_DATA, T)   - lnZ_atom(HI_DATA,   T, nc, par.α_ub_H^3)) +
        nHe  * kT * (_lnZ_ideal(HEI_DATA, T)  - lnZ_atom(HEI_DATA,  T, nc, par.α_ub_He^3)) +
        nHep * kT * (_lnZ_ideal(HEII_DATA, T) - lnZ_atom(HEII_DATA, T, nc, par.α_ub_He^3))
    f_e_ex = if pval(ne) > 1e-100 || (pairs && pval(T) > 5e7)
        fe_full, _, _, _ = electron_f(max(ne, zero(ne)), T; pairs)
        nQe = 2.0 / _lam3(M_E, T)
        fe_boltz = pval(ne) > 1e-100 ? ne * kT * (log(ne) - log(nQe) - 1.0) : zero(fe_full)
        fe_full - fe_boltz
    else
        zero(f_ub_shift)
    end
    f_c = coulomb ? f_coulomb(ne, nHp, nHep, nHepp, hi, T) : zero(f_ub_shift)
    f_h = hs ? f_hs_bmcsl(nH2, nH, nHe, nHp, nHep, nHepp, T; par) : zero(f_ub_shift)
    return f_ub_shift + f_e_ex + f_c + f_h
end

@inline function _atom_g_gp(data::Vector{Tuple{Float64,Float64,Float64}}, T, nc, α3::Float64 = 1.0)
    kT = K_BOLTZ * T
    v1 = data[1][3]
    z_id = zero(T + nc)
    z_ub = zero(T + nc)
    dv   = zero(T + nc)
    @inbounds for i in eachindex(data)
        Ei, gi, vi = data[i]
        arg0 = -Ei / kT
        if pval(arg0) > -700.0
            t0 = gi * exp(arg0)
            z_id += t0
            arg = arg0 - nc * α3 * (vi - v1)
            if pval(arg) > -700.0
                t = gi * exp(arg)
                z_ub += t
                dv   += t * (vi - v1)
            end
        end
    end
    g  = nc * α3 * v1 + log(z_id) - log(z_ub)
    gp = α3 * (v1 + dv / z_ub)
    return g, gp
end

"""
    delta_mu_ex_7(T, nH2, nH, nHp, nHe, nHep, nHepp, ne; ...) -> NTuple{7}

Dimensionless non-ideal chemical potential shifts `(Δμ_H2, Δμ_H, Δμ_Hp, Δμ_He, Δμ_Hep, Δμ_Hepp, Δμ_e) / (k_B T)`.
Uses exact analytical unbounding & Fermi–Dirac electron derivatives plus single-pass non-`Real`
`SDual{7,T}` for Coulomb and hard-sphere terms — ZERO nested ForwardDiff tags!
"""
function delta_mu_ex_7(T, nH2, nH, nHp, nHe, nHep, nHepp, ne;
                       hi::HeavyIons = empty_heavy_ions(promote_type(typeof(T), typeof(nH), Float64)),
                       pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                       par::HSPar = DEFAULT_HSPAR)
    ET = promote_type(typeof(T), typeof(nH2), typeof(nH), typeof(nHp),
                      typeof(nHe), typeof(nHep), typeof(nHepp), typeof(ne), Float64)
    kT  = K_BOLTZ * T
    ikT = one(ET) / kT
    ne_pos = pval(ne) > 0.0 ? convert(ET, ne) : zero(ET)
    nc  = ne_pos + nH + nH2 + nHe + nHep

    # 1. Analytical Potekhin unbounding shift derivatives
    gp_H2 = convert(ET, par.α_ub_H2^3 * V_H2_UNIT)
    g_H2  = nc * gp_H2
    g_H,   gp_H   = _atom_g_gp(HI_DATA,   T, nc, par.α_ub_H^3)
    g_He,  gp_He  = _atom_g_gp(HEI_DATA,  T, nc, par.α_ub_He^3)
    g_Hep, gp_Hep = _atom_g_gp(HEII_DATA, T, nc, par.α_ub_He^3)
    S_nc = nH2 * gp_H2 + nH * gp_H + nHe * gp_He + nHep * gp_Hep

    d1 = g_H2 + S_nc
    d2 = g_H  + S_nc
    d3 = zero(ET)
    d4 = g_He + S_nc
    d5 = g_Hep + S_nc
    d6 = zero(ET)
    d7 = pval(ne) > 0.0 ? S_nc : zero(ET)

    # 2. Exact analytical Fermi–Dirac / relativistic e± excess electron chemical potential
    if pval(ne) > 1e-100
        _, μe, _, _ = electron_f(ne_pos, T; pairs)
        nQe = 2.0 / _lam3(M_E, T)
        d7 += μe * ikT - log(ne_pos / nQe)
    end

    # 3. Single-pass non-Real SDual{7,ET} for Coulomb + BMCSL hard-sphere excess free energy
    need_c = coulomb && pval(ne) > 1e-30
    need_h = hs
    if need_c || need_h
        s1 = _sdual_var(Val(7), convert(ET, nH2),   1)
        s2 = _sdual_var(Val(7), convert(ET, nH),    2)
        s3 = _sdual_var(Val(7), convert(ET, nHp),   3)
        s4 = _sdual_var(Val(7), convert(ET, nHe),   4)
        s5 = _sdual_var(Val(7), convert(ET, nHep),  5)
        s6 = _sdual_var(Val(7), convert(ET, nHepp), 6)
        s7 = _sdual_var(Val(7), convert(ET, ne),    7)
        t_s = _sdual_const(Val(7), convert(ET, T))
        hi_s = _sdual_heavy_ions(Val(7), hi, ET)
        fc = need_c ? f_coulomb(s7, s3, s5, s6, hi_s, t_s) : zero(SDual{7,ET})
        fh = need_h ? f_hs_bmcsl(s1, s2, s4, s3, s5, s6, t_s; par) : zero(SDual{7,ET})
        fs = fc + fh
        d1 += fs.d[1] * ikT
        d2 += fs.d[2] * ikT
        d3 += fs.d[3] * ikT
        d4 += fs.d[4] * ikT
        d5 += fs.d[5] * ikT
        d6 += fs.d[6] * ikT
        d7 += fs.d[7] * ikT
    end
    return (d1, d2, d3, d4, d5, d6, d7)
end

# ==============================================================================
# 7. Exact Equilibrium Solver: R(z) = Δμ/(k_B T) = 0 + IFT Derivatives
# ==============================================================================
@inline function _lse2(a, b)
    m = max(a, b)
    pval(m) == -Inf && return m
    return m + log(exp(a - m) + exp(b - m))
end

function _unpack_z_full(z, nH_tot, nHe_tot, neZ)
    T0 = typeof(z[1] + nH_tot + nHe_tot + neZ)
    mH_ = max(zero(z[1]), z[1], z[2])
    a0 = exp(-mH_); a2 = exp(z[1] - mH_); ap = exp(z[2] - mH_)
    sH = a0 + a2 + ap
    nH  = nH_tot * (a0 / sH)
    nH2 = 0.5 * nH_tot * (a2 / sH)
    nHp = nH_tot * (ap / sH)
    ln_nH  = pval(nH_tot) > 0.0 ? log(nH_tot) - mH_ - log(sH) : convert(T0, -1e6)
    ln_nHp = ln_nH + z[2]

    z34  = z[3] + z[4]
    mHe_ = max(zero(z[3]), z[3], z34)
    b0 = exp(-mHe_); b1 = exp(z[3] - mHe_); b2 = exp(z34 - mHe_)
    sHe = b0 + b1 + b2
    nHe   = nHe_tot * (b0 / sHe)
    nHep  = nHe_tot * (b1 / sHe)
    nHepp = nHe_tot * (b2 / sHe)
    ln_nHe   = pval(nHe_tot) > 0.0 ? log(nHe_tot) - mHe_ - log(sHe) : convert(T0, -1e6)
    ln_nHep  = ln_nHe + z[3]
    ln_nHepp = ln_nHe + z34

    ln_ne = convert(T0, -1e6)
    if pval(nH_tot) > 0.0
        ln_ne = ln_nHp
    end
    if pval(nHe_tot) > 0.0
        ln_he_e = _lse2(ln_nHep, ln_nHepp + log(2.0))
        ln_ne = pval(nH_tot) > 0.0 ? _lse2(ln_ne, ln_he_e) : ln_he_e
    end
    if pval(neZ) > 0.0
        ln_ne = _lse2(ln_ne, log(neZ))
    end
    return nH2, nH, nHp, nHe, nHep, nHepp, ln_nH, ln_ne
end

function _chem_resid(z, ρ, T, X::Float64, Y::Float64, Z::Float64;
                     pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                     par::HSPar = DEFAULT_HSPAR)
    nH_tot  = ρ * X / M_H
    nHe_tot = ρ * Y / M_HE
    hi = cno_heavy_ions(ρ, T, Z)
    nH2, nH, nHp, nHe, nHep, nHepp, ln_nH, ln_ne = _unpack_z_full(z, nH_tot, nHe_tot, hi.ne_I)
    kT = K_BOLTZ * T
    nvec = [nH2, nH, nHp, nHe, nHep, nHepp]
    g_nt = ForwardDiff.gradient(v -> f_nontrans_no_e(T, v[1], v[2], v[3], v[4], v[5], v[6];
                                                     hi, coulomb, hs, par), nvec)
    if pval(ln_ne) > -400.0 || pval(T) > 5e7
        ne_use = pval(ln_ne) > -700.0 ? exp(ln_ne) : zero(ln_ne)
        _, μe, _, _ = electron_f(ne_use, T; pairs)
        μe_kT = μe / kT
    else
        μe_kT = ln_ne - log(2.0 / _lam3(M_E, T))
    end
    lH = _lam3(M_H, T); lH2 = _lam3(2.0 * M_H, T); lp = _lam3(M_P, T)
    lHe = _lam3(M_HE, T); lHep = _lam3(M_HE - M_E, T); lHepp = _lam3(M_HE - 2.0 * M_E, T)
    r1 = X > 0.0 ? ((z[1] - log(2.0) - ln_nH) + log(lH2 / (lH * lH)) + (g_nt[1] - 2.0 * g_nt[2]) / kT) : z[1]
    r2 = X > 0.0 ? (z[2] - log(2.0) + log(lp / lH) + μe_kT + (g_nt[3] - g_nt[2]) / kT) : z[2]
    r3 = Y > 0.0 ? (z[3] + log(lHep / lHe) + μe_kT + (g_nt[5] - g_nt[4]) / kT) : z[3]
    r4 = Y > 0.0 ? (z[4] + log(lHepp / lHep) + μe_kT + (g_nt[6] - g_nt[5]) / kT) : z[4]
    return [r1, r2, r3, r4]
end

function _init_z(ρ::Float64, T::Float64, X::Float64, Y::Float64, Z::Float64; par::HSPar = DEFAULT_HSPAR)
    nH_tot = ρ * X / M_H; nHe_tot = ρ * Y / M_HE
    kT = K_BOLTZ * T
    lH = _lam3(M_H, T); lH2 = _lam3(2.0 * M_H, T); le = _lam3(M_E, T)
    lnZH  = lnZ_atom(HI_DATA, T, 0.0, 1.0); lnZH2 = lnZ_H2(T, 0.0; par)
    lnZHe = lnZ_atom(HEI_DATA, T, 0.0, 1.0); lnZHep = lnZ_atom(HEII_DATA, T, 0.0, 1.0)
    lnKH2 = log(lH2 / (lH * lH)) + 2.0 * lnZH - lnZH2 - D0_H2_ERG / kT
    lnSH  = log(4.0 / le) - lnZH - CHI_H_ERG / kT
    lnS1  = log(2.0 / le) + lnZHep - lnZHe - CHI_HE1_ERG / kT
    lnS2  = log(2.0 / le) - lnZHep - CHI_HE2_ERG / kT
    hi = cno_heavy_ions(ρ, T, Z)
    neZ = hi.ne_I
    nemax = max(nH_tot + 2.0 * nHe_tot + neZ, 1e-30)
    lo = log(nemax) - 1000.0; hi_b = log(nemax) + 2.0
    function q_diff(lne)
        ne = exp(clamp(lne, -700.0, 700.0))
        r_p = exp(clamp(lnSH - lne, -300.0, 300.0))
        b = 1.0 + r_p
        invK = exp(clamp(-lnKH2, -300.0, 300.0))
        nH_ = nH_tot > 0.0 ? (2.0 * nH_tot / (b + sqrt(b * b + 8.0 * invK * nH_tot))) : 0.0
        nHp_ = nH_ * r_p
        r1 = exp(clamp(lnS1 - lne, -300.0, 300.0))
        r2 = exp(clamp(lnS2 - lne, -300.0, 300.0))
        f0 = 1.0 / (1.0 + r1 * (1.0 + r2))
        nHep_ = nHe_tot * f0 * r1; nHepp_ = nHep_ * r2
        return (nHp_ + nHep_ + 2.0 * nHepp_ + neZ) - ne
    end
    if q_diff(lo) <= 0.0
        lne = lo
    else
        for _ in 1:100
            m = 0.5 * (lo + hi_b)
            q_diff(m) > 0.0 ? (lo = m) : (hi_b = m)
            hi_b - lo < 1e-11 && break
        end
        lne = 0.5 * (lo + hi_b)
    end
    r_p  = exp(clamp(lnSH - lne, -300.0, 300.0))
    b    = 1.0 + r_p
    invK = exp(clamp(-lnKH2, -300.0, 300.0))
    nH_  = nH_tot > 0.0 ? (2.0 * nH_tot / (b + sqrt(b * b + 8.0 * invK * nH_tot))) : 1e-30
    z1 = X > 0.0 ? (log(2.0) - lnKH2 + log(max(nH_, 1e-300))) : 0.0
    z2 = X > 0.0 ? (lnSH - lne) : 0.0
    z3 = Y > 0.0 ? (lnS1 - lne) : 0.0
    z4 = Y > 0.0 ? (lnS2 - lne) : 0.0
    return [z1, z2, z3, z4]
end

function _solve_newton(z_start::Vector{Float64}, ρ::Float64, T::Float64, X::Float64, Y::Float64, Z::Float64;
                       pairs::Bool = true, coulomb::Bool = true, hs::Bool = true, par::HSPar = DEFAULT_HSPAR)
    nH_tot = ρ * X / M_H; nHe_tot = ρ * Y / M_HE
    hi = cno_heavy_ions(ρ, T, Z)
    rf(zv) = _chem_resid(zv, ρ, T, X, Y, Z; pairs, coulomb, hs, par)
    z = copy(z_start)
    ok = false
    rnorm = Inf
    res = ForwardDiff.DiffResults.JacobianResult(z)
    for _ in 1:100
        ForwardDiff.jacobian!(res, rf, z)
        R = ForwardDiff.DiffResults.value(res)
        J = ForwardDiff.DiffResults.jacobian(res)
        rnorm = maximum(abs, R)
        tol = 1e-10 * max(1.0, maximum(abs, z))
        if rnorm < tol
            ok = true; break
        end
        ϕ = 0.5 * sum(abs2, R)
        δ = try
            -(J \ R)
        catch
            fill(NaN, 4)
        end
        gϕ = J' * R
        if !all(isfinite, δ) || dot(gϕ, δ) >= 0.0
            A = J' * J
            λ = max(1e-6 * tr(A), 1e-10)
            δ = -((A + λ * I) \ gϕ)
        end
        # Direction-preserving step cap (never componentwise, which destroys J δ = -R!)
        mδ = maximum(abs, δ)
        cap = maximum(abs, z) > 40.0 ? 1.0e6 : max(20.0, 2.0 * maximum(abs, z))
        mδ > cap && (δ .*= cap / mδ)
        α = 1.0
        slope = dot(gϕ, δ)
        moved = false
        for _ in 1:30
            zt = z .+ α .* δ
            Rt = rf(zt)
            if all(isfinite, Rt)
                ϕt = 0.5 * sum(abs2, Rt)
                if ϕt < ϕ + 1e-4 * α * slope || ϕt < (1.0 - 1e-8) * ϕ
                    z = zt; moved = true; break
                end
            end
            α *= 0.5
        end
        if !moved
            A = J' * J
            for λ in (1e-3, 1e-1, 10.0)
                δ2 = -((A + λ * max(tr(A), 1.0) * I) \ gϕ)
                m2 = maximum(abs, δ2); m2 > 4.0 && (δ2 .*= 4.0 / m2)
                zt = z .+ δ2
                Rt = rf(zt)
                if all(isfinite, Rt) && 0.5 * sum(abs2, Rt) < ϕ
                    z = zt; moved = true; break
                end
            end
            !moved && break
        end
    end
    nH2, nH, nHp, nHe, nHep, nHepp, _, _ = _unpack_z_full(z, nH_tot, nHe_tot, hi.ne_I)
    fval = f_total(T, nH2, nH, nHp, nHe, nHep, nHepp; hi, pairs, coulomb, hs, par)
    return z, ok, rnorm, fval
end

"""Solve exact chemical equilibrium `R(z) = Δμ/(k_B T) = 0` for `f_total` at `(ρ, T)`."""
function equilibrate(ρ::Float64, T::Float64; X::Float64 = 0.75, Y::Float64 = 0.25, Z::Float64 = 0.0,
                     pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                     z0 = nothing, par::HSPar = DEFAULT_HSPAR)
    z_init = z0 === nothing ? _init_z(ρ, T, X, Y, Z; par) : copy(z0)
    z, ok, rnorm, fval = _solve_newton(z_init, ρ, T, X, Y, Z; pairs, coulomb, hs, par)
    if (z0 === nothing && ρ > 0.2) || !ok
        for z_seed in (
            [X > 0.0 ? -1.0 : 0.0,  X > 0.0 ? 0.5 : 0.0,  Y > 0.0 ? -5.0 : 0.0,  Y > 0.0 ? -10.0 : 0.0],
            [X > 0.0 ? -15.0 : 0.0, X > 0.0 ? 8.0 : 0.0,  Y > 0.0 ? 4.0 : 0.0,   Y > 0.0 ? 2.0 : 0.0],
            [X > 0.0 ? -35.0 : 0.0, X > 0.0 ? 30.0 : 0.0, Y > 0.0 ? 30.0 : 0.0,  Y > 0.0 ? 30.0 : 0.0],
            [X > 0.0 ? 10.0 : 0.0,  X > 0.0 ? 10.0 : 0.0, Y > 0.0 ? 10.0 : 0.0,  Y > 0.0 ? -10.0 : 0.0],
            [X > 0.0 ? -5.0 : 0.0,  X > 0.0 ? -2.0 : 0.0, Y > 0.0 ? -5.0 : 0.0,  Y > 0.0 ? -10.0 : 0.0],
        )
            zi, oki, ri, fi = _solve_newton(z_seed, ρ, T, X, Y, Z; pairs, coulomb, hs, par)
            if oki && (!ok || fi < fval)
                z, ok, rnorm, fval = zi, oki, ri, fi
            end
        end
    end
    nH_tot = ρ * X / M_H; nHe_tot = ρ * Y / M_HE
    hi = cno_heavy_ions(ρ, T, Z)
    nH2, nH, nHp, nHe, nHep, nHepp, _, _ = _unpack_z_full(z, nH_tot, nHe_tot, hi.ne_I)
    ne = nHp + nHep + 2.0 * nHepp + hi.ne_I
    return (; nH2, nH, nHp, nHe, nHep, nHepp, ne, hi, z, ok, rnorm, f = fval)
end

function _pes_from_z(ρ, T, z, X::Float64, Y::Float64, Z::Float64;
                     pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                     radiation::Bool = false, par::HSPar = DEFAULT_HSPAR)
    nH_tot = ρ * X / M_H; nHe_tot = ρ * Y / M_HE
    hi = cno_heavy_ions(ρ, T, Z)
    nH2, nH, nHp, nHe, nHep, nHepp, _, _ = _unpack_z_full(z, nH_tot, nHe_tot, hi.ne_I)
    S_ad = promote_type(typeof(ρ), typeof(T), eltype(z), Float64)
    λ1   = one(S_ad)
    t1   = convert(S_ad, T)
    f0 = f_total(T, nH2, nH, nHp, nHe, nHep, nHepp; hi, pairs, coulomb, hs, par)
    df_dλ = ForwardDiff.derivative(λ -> f_total(T, λ * nH2, λ * nH, λ * nHp, λ * nHe, λ * nHep, λ * nHepp;
                                                hi = cno_heavy_ions(λ * ρ, T, Z),
                                                pairs, coulomb, hs, par), λ1)
    p_gas = df_dλ - f0
    df_dT = ForwardDiff.derivative(t -> f_total(t, nH2, nH, nHp, nHe, nHep, nHepp;
                                                hi = cno_heavy_ions(ρ, t, Z),
                                                pairs, coulomb, hs, par), t1)
    s_gas = -df_dT / ρ
    e_gas = (f0 - T * df_dT) / ρ
    if radiation
        p_rad = A_RAD * T^4 / 3.0
        e_rad = A_RAD * T^4 / ρ
        s_rad = 4.0 * A_RAD * T^3 / (3.0 * ρ)
        return p_gas + p_rad, e_gas + e_rad, s_gas + s_rad
    end
    return p_gas, e_gas, s_gas
end

"""
    eos_lte(ρ, T; X=0.75, Y=0.25, Z=0.0, pairs=true, coulomb=true, hs=true, radiation=false)

Full Maxwell-consistent LTE EOS at `(ρ, T, X, Y, Z)` via `f_total` + exact IFT derivatives.
"""
function eos_lte(ρ::Float64, T::Float64; X::Float64 = 0.75, Y::Float64 = 0.25, Z::Float64 = 0.0,
                 pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                 radiation::Bool = false, par::HSPar = DEFAULT_HSPAR)
    eq = equilibrate(ρ, T; X, Y, Z, pairs, coulomb, hs, par)
    z  = eq.z
    rf_z(zv) = _chem_resid(zv, ρ, T, X, Y, Z; pairs, coulomb, hs, par)
    J      = ForwardDiff.jacobian(rf_z, z)
    dR_dlr = ForwardDiff.derivative(lr -> _chem_resid(z, exp(lr), T, X, Y, Z; pairs, coulomb, hs, par), log(ρ))
    dR_dlt = ForwardDiff.derivative(lt -> _chem_resid(z, ρ, exp(lt), X, Y, Z; pairs, coulomb, hs, par), log(T))
    dz_dlr = -(J \ dR_dlr)
    dz_dlt = -(J \ dR_dlt)

    Ttag = typeof(ForwardDiff.Tag(_pes_from_z, Float64))
    lr_d = ForwardDiff.Dual{Ttag}(log(ρ), 1.0, 0.0)
    lt_d = ForwardDiff.Dual{Ttag}(log(T), 0.0, 1.0)
    z_d  = [ForwardDiff.Dual{Ttag}(z[i], dz_dlr[i], dz_dlt[i]) for i in 1:4]
    Pd, ed, sd = _pes_from_z(exp(lr_d), exp(lt_d), z_d, X, Y, Z; pairs, coulomb, hs, radiation, par)
    P_ = ForwardDiff.value(Pd); e_ = ForwardDiff.value(ed); s_ = ForwardDiff.value(sd)
    dP_dlr, dP_dlt = ForwardDiff.partials(Pd).values
    de_dlr, de_dlt = ForwardDiff.partials(ed).values
    ds_dlr, ds_dlt = ForwardDiff.partials(sd).values
    χρ   = dP_dlr / P_
    χT   = dP_dlt / P_
    cV   = de_dlt / T
    dedρ = de_dlr / ρ
    Sρ   = ds_dlr; ST = ds_dlt
    ∇ad  = 1.0 / (χT - χρ * ST / Sρ)
    Γ1   = χρ - χT * Sρ / ST
    δ    = χT / χρ
    cP   = ST - Sρ * δ
    nH_tot = ρ * X / M_H; nHe_tot = ρ * Y / M_HE
    xHp   = nH_tot > 0.0 ? eq.nHp / nH_tot : 0.0
    fH2   = nH_tot > 0.0 ? 2.0 * eq.nH2 / nH_tot : 0.0
    xHep  = nHe_tot > 0.0 ? eq.nHep / nHe_tot : 0.0
    xHepp = nHe_tot > 0.0 ? eq.nHepp / nHe_tot : 0.0
    return (; P = P_, e = e_, s = s_, cV, cVs = ST, dedρ, χρ, χT, Γ1, ∇ad, δ, cP,
              cs = sqrt(max(Γ1 * P_ / ρ, 0.0)), ne = eq.ne, xHp, fH2, xHep, xHepp, ok = eq.ok)
end

# ==============================================================================
# 8. Fast, Exact Non-LTE & Fully-Ionised EOS Directly from f_total
# ==============================================================================
function _atom_ep(data::Vector{Tuple{Float64,Float64,Float64}}, T, nc, α3::Float64 = 1.0)
    kT = K_BOLTZ * T; v1 = data[1][3]
    z = zero(T + nc); e = zero(T + nc); dv = zero(T + nc)
    @inbounds for i in eachindex(data)
        Ei, gi, vi = data[i]
        arg = -Ei / kT - nc * α3 * (vi - v1)
        if pval(arg) > -700.0
            t = gi * exp(arg)
            z += t; e += t * Ei; dv += t * (vi - v1)
        end
    end
    return e / z, nc * α3 * (v1 + dv / z)
end

function _h2_ep(T, nc; par::HSPar = DEFAULT_HSPAR)
    α3 = par.α_ub_H2^3
    kT = K_BOLTZ * T
    zp = zero(T); ep = zero(T)
    Es = H2_BOUND_LEVELS.E
    gs = H2_BOUND_LEVELS.g
    @inbounds for i in eachindex(Es)
        arg = -Es[i] / kT
        if pval(arg) > -700.0
            t = gs[i] * exp(arg)
            zp += t; ep += t * Es[i]
        end
    end
    return ep / zp, nc * α3 * V_H2_UNIT
end

# Lightweight non-Real N-component dual number (v, d::NTuple{N,T}) for single-pass
# Coulomb + hard-sphere differentiation (N=2 in eos_nonlte_dens, N=7 in delta_mu_ex_7)
# with ZERO ForwardDiff tag nesting!
struct SDual{N,T}
    v::T
    d::NTuple{N,T}
end

@inline _sdual_const(::Val{N}, x::T) where {N,T} = SDual{N,T}(x, ntuple(_ -> zero(T), Val(N)))
@inline _sdual_var(::Val{N}, x::T, k::Int) where {N,T} = SDual{N,T}(x, ntuple(i -> i == k ? one(T) : zero(T), Val(N)))
@inline function _sdual_heavy_ions(::Val{N}, hi::HeavyIons, ::Type{ET}) where {N,ET}
    !hi.active && return empty_heavy_ions(SDual{N,ET})
    c(x) = _sdual_const(Val(N), convert(ET, x))
    return HeavyIons{SDual{N,ET}}(true, c(hi.n_I), c(hi.n_I_ion), c(hi.ne_I),
                                  c(hi.zbar_I), c(hi.z53_I), c(hi.f_id_I), c(hi.e_ion_I), c(hi.de_ion_dlnT))
end

@inline Base.zero(::Type{SDual{N,T}}) where {N,T} = SDual{N,T}(zero(T), ntuple(_ -> zero(T), Val(N)))
@inline Base.zero(::SDual{N,T}) where {N,T}       = SDual{N,T}(zero(T), ntuple(_ -> zero(T), Val(N)))
@inline Base.one(::Type{SDual{N,T}}) where {N,T}  = SDual{N,T}(one(T),  ntuple(_ -> zero(T), Val(N)))
@inline Base.one(::SDual{N,T}) where {N,T}        = SDual{N,T}(one(T),  ntuple(_ -> zero(T), Val(N)))
@inline Base.convert(::Type{SDual{N,T}}, x::SDual{N,T}) where {N,T} = x
@inline Base.convert(::Type{SDual{N,T}}, x::Real) where {N,T} = _sdual_const(Val(N), convert(T, x))
@inline SDual{N,T}(x::SDual{N,T}) where {N,T} = x
@inline SDual{N,T}(x::Real) where {N,T} = _sdual_const(Val(N), convert(T, x))

@inline Base.:+(a::SDual{N}, b::SDual{N}) where {N} = SDual(a.v + b.v, ntuple(i -> a.d[i] + b.d[i], Val(N)))
@inline Base.:+(a::SDual{N}, b::Real)     where {N} = SDual(a.v + b, a.d)
@inline Base.:+(a::Real, b::SDual{N})     where {N} = SDual(a + b.v, b.d)
@inline Base.:-(a::SDual{N})              where {N} = SDual(-a.v, ntuple(i -> -a.d[i], Val(N)))
@inline Base.:-(a::SDual{N}, b::SDual{N}) where {N} = SDual(a.v - b.v, ntuple(i -> a.d[i] - b.d[i], Val(N)))
@inline Base.:-(a::SDual{N}, b::Real)     where {N} = SDual(a.v - b, a.d)
@inline Base.:-(a::Real, b::SDual{N})     where {N} = SDual(a - b.v, ntuple(i -> -b.d[i], Val(N)))
@inline Base.:*(a::SDual{N}, b::SDual{N}) where {N} = SDual(a.v * b.v, ntuple(i -> a.d[i] * b.v + a.v * b.d[i], Val(N)))
@inline Base.:*(a::SDual{N}, b::Real)     where {N} = SDual(a.v * b, ntuple(i -> a.d[i] * b, Val(N)))
@inline Base.:*(a::Real, b::SDual{N})     where {N} = SDual(a * b.v, ntuple(i -> a * b.d[i], Val(N)))
@inline function Base.:/(a::SDual{N}, b::SDual{N}) where {N}
    iv = inv(b.v); q = a.v * iv
    return SDual(q, ntuple(i -> (a.d[i] - q * b.d[i]) * iv, Val(N)))
end
@inline Base.:/(a::SDual{N}, b::Real) where {N} = (iv = inv(b); SDual(a.v * iv, ntuple(i -> a.d[i] * iv, Val(N))))
@inline function Base.:/(a::Real, b::SDual{N}) where {N}
    iv = inv(b.v); q = a * iv; f = -q * iv
    return SDual(q, ntuple(i -> f * b.d[i], Val(N)))
end
@inline function Base.sqrt(a::SDual{N}) where {N}
    s = sqrt(a.v); f = 0.5 / s
    return SDual(s, ntuple(i -> f * a.d[i], Val(N)))
end
@inline function Base.cbrt(a::SDual{N}) where {N}
    c = cbrt(a.v); f = (1.0 / 3.0) / (c * c)
    return SDual(c, ntuple(i -> f * a.d[i], Val(N)))
end
@inline function Base.log(a::SDual{N}) where {N}
    iv = inv(a.v)
    return SDual(log(a.v), ntuple(i -> iv * a.d[i], Val(N)))
end
@inline function Base.log1p(a::SDual{N}) where {N}
    iv = inv(one(a.v) + a.v)
    return SDual(log1p(a.v), ntuple(i -> iv * a.d[i], Val(N)))
end
@inline function Base.exp(a::SDual{N}) where {N}
    e = exp(a.v)
    return SDual(e, ntuple(i -> e * a.d[i], Val(N)))
end
@inline function Base.tanh(a::SDual{N}) where {N}
    t = tanh(a.v); f = one(t) - t * t
    return SDual(t, ntuple(i -> f * a.d[i], Val(N)))
end
@inline function Base.atan(a::SDual{N}) where {N}
    f = inv(one(a.v) + a.v * a.v)
    return SDual(atan(a.v), ntuple(i -> f * a.d[i], Val(N)))
end
@inline function Base.asinh(a::SDual{N}) where {N}
    f = inv(sqrt(one(a.v) + a.v * a.v))
    return SDual(asinh(a.v), ntuple(i -> f * a.d[i], Val(N)))
end
@inline function Base.:^(a::SDual{N}, p::Real) where {N}
    v = a.v^p
    f = p * (a.v^(p - 1))
    return SDual(v, ntuple(i -> f * a.d[i], Val(N)))
end
@inline function Base.:^(a::SDual{N}, p::Int) where {N}
    v = a.v^p
    f = p * (a.v^(p - 1))
    return SDual(v, ntuple(i -> f * a.d[i], Val(N)))
end
@inline function Base.:^(a::SDual{N}, b::SDual{N}) where {N}
    v = a.v^b.v
    lv = log(a.v)
    fa = b.v * v / a.v
    fb = v * lv
    return SDual(v, ntuple(i -> fa * a.d[i] + fb * b.d[i], Val(N)))
end

FermiDirac.pval(x::SDual) = pval(x.v)

"""
    eos_nonlte_dens(ρ, T, nH2, nH, nHp, nHe, nHep, nHepp; ...) -> (u, p)

Exact non-LTE specific internal energy `u` [erg g⁻¹] and gas pressure `p` [dyn cm⁻²]
derived analytically from `f_total`. Matches `eos_lte` to machine precision at equilibrium
and is nested-ForwardDiff safe.
"""
function eos_nonlte_dens(ρ, T, nH2, nH, nHp, nHe, nHep, nHepp;
                         nHm = zero(ρ), nH2p = zero(ρ), nLi = zero(ρ), nLip = zero(ρ),
                         nD = zero(ρ), nDp = zero(ρ), nHD = zero(ρ),
                         hi::HeavyIons = empty_heavy_ions(promote_type(typeof(ρ), typeof(T), Float64)),
                         pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                         par::HSPar = DEFAULT_HSPAR,
                         cr_E_exc = nothing, cr_P_ub = nothing)
    kT = K_BOLTZ * T
    n_heavy = nH2 + nH + nHp + nHe + nHep + nHepp + nHm + nH2p + nLi + nLip + nD + nDp + nHD + hi.n_I
    E_heavy = (1.5 * (n_heavy - nH2p) + 2.5 * nH2p) * kT +
              nH2 * E0_H2 + nH * E0_H + nHp * E0_HP + nHm * E0_HM + nH2p * E0_H2P +
              nHe * E0_HE + nHep * E0_HEP + nHepp * E0_HEPP +
              nLi * E0_LI + nLip * E0_LIP + nD * E0_D + nDp * E0_DP + nHD * E0_HD +
              (hi.e_ion_I - hi.de_ion_dlnT)
    n_extra1 = nH2p + nLip + nDp
    ne = nHp + nHep + 2.0 * nHepp + n_extra1 - nHm + hi.ne_I
    ne_pos = pval(ne) > 0.0 ? ne : zero(ne)
    nc = ne_pos + nH + nH2 + nHe + nHep + nD + nHD

    p_ub = zero(n_heavy * kT)
    if pval(nH2 + nHD) > 0.0
        e2, u2 = _h2_ep(T, nc; par)
        E_heavy += (nH2 + nHD) * e2
        p_ub += (nH2 + nHD) * u2 * kT
    end
    if cr_E_exc !== nothing && cr_P_ub !== nothing
        E_heavy += cr_E_exc
        p_ub    += cr_P_ub
        if pval(nD) > 0.0
            e1, u1 = _atom_ep(HI_DATA, T, nc, par.α_ub_H^3)
            E_heavy += nD * e1
            p_ub += nD * u1 * kT
        end
    else
        if pval(nH + nD) > 0.0
            e1, u1 = _atom_ep(HI_DATA, T, nc, par.α_ub_H^3)
            E_heavy += (nH + nD) * e1
            p_ub += (nH + nD) * u1 * kT
        end
        if pval(nHe) > 0.0
            eh0, uh0 = _atom_ep(HEI_DATA, T, nc, par.α_ub_He^3)
            E_heavy += nHe * eh0
            p_ub += nHe * uh0 * kT
        end
        if pval(nHep) > 0.0
            eh1, uh1 = _atom_ep(HEII_DATA, T, nc, par.α_ub_He^3)
            E_heavy += nHep * eh1
            p_ub += nHep * uh1 * kT
        end
    end
    p = n_heavy * kT + p_ub
    E = E_heavy

    Pe, Ee = electron_pe(ne_pos, T; pairs)
    p += Pe; E += Ee

    n_neut_hs = nH2 + nH + nHe + nD + nHD
    if (coulomb && pval(ne_pos) > 0.0) || (hs && pval(n_neut_hs) > 0.0)
        S_sd = promote_type(typeof(ρ), typeof(T), typeof(ne_pos), Float64)
        λ_s = _sdual_var(Val(2), one(S_sd), 1)
        t_s = _sdual_var(Val(2), convert(S_sd, T), 2)
        fc = (coulomb && pval(ne_pos) > 0.0) ?
            f_coulomb(λ_s * ne_pos, λ_s * nHp, λ_s * nHep, λ_s * nHepp,
                      scale_heavy_ions(hi, λ_s), t_s; n_extra1 = λ_s * n_extra1) : zero(SDual{2,S_sd})
        fh = (hs && pval(n_neut_hs) > 0.0) ?
            f_hs_bmcsl(λ_s * (nH2 + nHD), λ_s * (nH + nD), λ_s * nHe, λ_s * (nHp + nDp),
                       λ_s * nHep, λ_s * nHepp, t_s; par) : zero(SDual{2,S_sd})
        f_s = fc + fh
        p += f_s.d[1] - f_s.v
        E += f_s.v - T * f_s.d[2]
    end
    return E / ρ, p
end

"""
    eos_full_ion(ρ, T, X, Y, Z; ...) -> (u, p)

Exact fully-ionized limit of `f_total` for `(X, Y, Z)` (H⁺, He²⁺, bare CNO, relativistic `e±` pairs, PC00+KSDT14).
"""
function eos_full_ion(ρ, T, X::Float64, Y::Float64, Z::Float64 = 0.0;
                      pairs::Bool = true, coulomb::Bool = true, par::HSPar = DEFAULT_HSPAR)
    z = zero(ρ)
    nHp   = ρ * X / M_H
    nHepp = ρ * Y / M_HE
    hi    = cno_heavy_ions(ρ, T, Z; fully_ionized = true)
    return eos_nonlte_dens(ρ, T, z, z, nHp, z, z, nHepp; hi, pairs, coulomb, hs = false, par)
end

"""
    eos_full_ion_nuc(ρ, T, Y_nuc, Z_vec, A_vec; ...) -> (u, p)

Exact fully-ionized limit of `f_total` for an arbitrary `NucNet` molar-abundance vector `Y_nuc`
(handles H, He, C, O, Ne, Mg, Si, …, ⁵⁶Ni + relativistic `e±` pairs + PC00/KSDT14 Coulomb).
"""
function eos_full_ion_nuc(ρ, T, Y_nuc::AbstractVector, Z_vec::AbstractVector{Float64},
                          A_vec::AbstractVector{Float64};
                          pairs::Bool = true, coulomb::Bool = true, par::HSPar = DEFAULT_HSPAR)
    S = promote_type(typeof(ρ), typeof(T), eltype(Y_nuc), Float64)
    z = zero(S)
    nHp = z; nHepp = z; n_n = z
    @inbounds for i in eachindex(Y_nuc)
        yi = Y_nuc[i]
        pval(yi) <= 1e-30 && continue
        zi = Z_vec[i]
        ni = ρ * N_AVOG * yi
        if zi == 0.0
            n_n += ni
        elseif zi == 1.0
            nHp += ni
        elseif zi == 2.0
            nHepp += ni
        end
    end
    hi = nuc_heavy_ions(ρ, T, Y_nuc, Z_vec, A_vec; fully_ionized = true, include_light = false)
    u, p = eos_nonlte_dens(ρ, T, z, z, nHp, z, z, nHepp; hi, pairs, coulomb, hs = false, par)
    if pval(n_n) > 0.0
        kT = K_BOLTZ * T
        p += n_n * kT
        u += (1.5 * n_n * kT) / ρ
    end
    return u, p
end

"""
    thermo_from_up(up_fn, ρ, T; radiation = false) -> NamedTuple

Compute exact thermodynamic derivatives `(P, e, cV, cP, dedρ, χρ, χT, Γ1, ∇ad, δ, cs)` from
any ForwardDiff-compatible `(u, p) = up_fn(ρ, T)` evaluator (gas-only or gas+radiation).
Generic in Dual numbers for TDC/LResp!
"""
function thermo_from_up(up_fn, ρ, T; radiation::Bool = false)
    function _pe(r, t)
        u, p = up_fn(r, t)
        if radiation
            p = p + A_RAD * t^4 / 3.0
            u = u + A_RAD * t^4 / r
        end
        return (p, u)
    end
    P, e = _pe(ρ, T)
    dP_dρ = ForwardDiff.derivative(r -> _pe(r, T)[1], ρ)
    dP_dT = ForwardDiff.derivative(t -> _pe(ρ, t)[1], T)
    de_dρ = ForwardDiff.derivative(r -> _pe(r, T)[2], ρ)
    de_dT = ForwardDiff.derivative(t -> _pe(ρ, t)[2], T)
    χρ  = ρ * dP_dρ / P
    χT  = T * dP_dT / P
    cV  = de_dT
    δ   = χT / χρ
    cP  = cV + (P / (ρ * T)) * (χT * χT / χρ)
    ∇ad = (P * δ) / (T * ρ * cP)
    α   = 1.0 / χρ
    Γ1  = χρ + (P / (ρ * T * cV)) * (χT * χT)
    cs  = sqrt(max(Γ1 * P / ρ, zero(P / ρ)))
    return (; P, e, cV, cP, dedρ = de_dρ, χρ, χT, Γ1, ∇ad, δ, α, cs,
              dP_dρ, dP_dT, de_dρ, de_dT)
end

export DEFAULT_HSPAR, HSPar, HeavyIons, empty_heavy_ions, cno_heavy_ions, nuc_heavy_ions,
       HI_DATA, HEI_DATA, HEII_DATA, H2_BOUND_LEVELS,
       u_offset, lnZ_atom, lnZ_H2, potekhin_ln_w_ratio,
       f_ii_pc00, f_ie_pc00, f_ee_ksdt, f_coulomb, f_hs_bmcsl,
       f_total, f_excess_7, delta_mu_ex_7,
       equilibrate, eos_lte, eos_nonlte_dens, eos_full_ion, eos_full_ion_nuc, thermo_from_up

end # module FreeEnergyEOS
