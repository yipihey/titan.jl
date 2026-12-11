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
                   D0_H2_ERG, D0_H2P_ERG, D0_HD_ERG, TITAN_MAX_SLOTS, titan_slot
using ..FermiDirac
using ..FermiDirac: pval, electron_f, electron_pe
using ..DualIFT: _ift_factor, _ift_solve, _anynz, _allfinite, _hasder, _DualLU

"""
    EOSConvergenceError(ρ, T, rnorm, site)

Thrown when the exact chemical-equilibrium solve of `FreeEnergyEOS` does not converge at `(ρ, T)`
(residual norm `rnorm`; `site` names the entry point). This is a *step rejection* signal, not a
configuration error: the stage driver catches it and retries with a smaller `dt`
(`Trbdf2`/`Driver`). Config and table-build errors stay plain `error()`.
"""
struct EOSConvergenceError <: Exception
    ρ::Float64
    T::Float64
    rnorm::Float64
    site::String
end
Base.showerror(io::IO, e::EOSConvergenceError) =
    print(io, "EOSConvergenceError: ", e.site, ": equilibrium solve failed at ρ=", e.ρ, ", T=", e.T,
          " (rnorm=", e.rnorm, ")")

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
    cDH  = (Z / sqrt(3.0)) * ((1.0 + Z)^1.5 - 1.0 - Z^1.5)
    Z13  = cbrt(Z)
    sZ   = sqrt(Z)
    cTF  = PC_CINF * Z * Z * Z13 * (1.0 - 1.0 / Z13 + 0.2 / sZ)
    a    = 1.11 * Z^0.475
    lnZ  = log(Z)
    b    = 0.2 + 0.078 * lnZ * lnZ
    ν    = 1.16 + 0.08 * lnZ
    sGe  = sqrt(Γe)
    Geν  = Γe^ν
    zrs  = Z / rs
    g1   = 1.0 + 0.78 / (21.0 + Γe * zrs * zrs * zrs) * sqrt(Γe / Z)
    rs2_over_den = pval(rs) > 1.0 ? 1.0 / (6.0 + 1.0 / (rs * rs)) : (rs * rs) / (1.0 + 6.0 * rs * rs)
    g2_over_rs   = 1.0 / rs + ((Z - 1.0) / 9.0) * (1.0 + 1.0 / (0.001 * Z * Z + 2.0 * Γe)) * rs2_over_den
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
# 3. Multi-Stage NIST/CRC Metal Ionization Inside the One Free-Energy Model
# ==============================================================================
# Published successive ionization energies [eV] for all 13 heavy elements in NucNet
# (C, N, O, Ne, Mg, Si, S, Ar, Ca, Ti, Cr, Fe, Ni), verbatim from:
#   - Lide, D. R. (ed., 2003-2004), CRC Handbook of Chemistry and Physics, 84th ed., §10
#   - Kramida, A., Ralchenko, Yu., Reader, J. & NIST ASD Team (2019), NIST Atomic Spectra Database
# Ground-term statistical weights g_{s,k} = (2S+1)(2L+1) follow NIST ASD / Hund's rule.
# Bound-stage Potekhin/Mott excluded volumes v_{s,k} = (4π/3) r_{s,k}³ use the hydrogenic
# effective rms radius r_{s,k} = a_0 √(Ry / χ_{s,k+1}) √((7 n*² + 5) / 4) with
# n* = (k+1) √(Ry / χ_{s,k+1}), and v_{s,Z} = 0 for bare nuclei.
# Any unsupported Z > 2 isotope with nonzero abundance fails loudly.

@inline _lam3(m, T) = (H_PLANCK * H_PLANCK / (2.0 * π * m * K_BOLTZ * T))^1.5
# Nested-ForwardDiff-safe log for strictly positive trace densities `0 < x < 1e-100`:
# shifting by an exact power of 2 `ldexp(1.0, k)` keeps `value(x_scaled)² >> floatmin(Float64)`
# with zero mantissa rounding so 2nd-order mixed Dual divisions `dx₁ dx₂ / x²` never underflow to `0/0 = NaN`,
# while `x ≥ 1e-100` evaluates plain `log(x)` bit-identically.
@inline function _safe_log_pos(x)
    pv = Float64(pval(x))
    if 0.0 < pv < 1.0e-100
        k = min(-exponent(pv), 900)
        return log(x * ldexp(1.0, k)) - Float64(k) * log(2.0)
    end
    return log(x)
end
# IEEE-754 guard: for n ≤ 1e-100 cm⁻³, n kT < 10⁻¹¹⁴ erg cm⁻³ while ∂(log n)/∂n = 1/n overflows subnormal Float64
@inline _fid_term(n, m, T, gnuc::Float64) =
    pval(n) > 1.0e-100 ? n * (_safe_log_pos(n) + log(_lam3(m, T) / gnuc) - 1.0) : zero(n * T)

"""Published multi-stage atomic data for one heavy element (`Z > 2`) inside `FreeEnergyEOS`."""
struct MetalAtomData
    Z::Int
    sym::Symbol
    mass_amu::Float64
    chi_erg::Vector{Float64}    # length Z: stage j ionization potential [erg]
    E_cum::Vector{Float64}      # length Z+1: cumulative binding energy from neutral (E_cum[1] = 0)
    ln_g::Vector{Float64}       # length Z+1: log(g_{s,k}) ground-term statistical weight
    v_stage::Vector{Float64}    # length Z+1: Potekhin/Mott excluded volume [cm³] (v_stage[Z+1] = 0)
    k53::Vector{Float64}        # length Z+1: k^(5/3) precomputed
    ln_k::Vector{Float64}       # length Z+1: log(k) for k ≥ 1 (0 for k = 0)
end

function _iso_ground_g(Z::Int, k::Int)::Float64
    ne = Z - k
    # Exact ground-term (2S+1)(2L+1) for isoelectronic sequences Ne = 0..18
    ne == 0  && return 1.0   # bare ¹S
    ne == 1  && return 2.0   # 1s ²S
    ne == 2  && return 1.0   # 1s² ¹S
    ne == 3  && return 2.0   # 2s ²S
    ne == 4  && return 1.0   # 2s² ¹S
    ne == 5  && return 6.0   # 2p ²P°
    ne == 6  && return 9.0   # 2p² ³P
    ne == 7  && return 4.0   # 2p³ ⁴S°
    ne == 8  && return 9.0   # 2p⁴ ³P
    ne == 9  && return 6.0   # 2p⁵ ²P°
    ne == 10 && return 1.0   # 2p⁶ ¹S
    ne == 11 && return 2.0   # 3s ²S
    ne == 12 && return 1.0   # 3s² ¹S
    ne == 13 && return 6.0   # 3p ²P°
    ne == 14 && return 9.0   # 3p² ³P
    ne == 15 && return 4.0   # 3p³ ⁴S°
    ne == 16 && return 9.0   # 3p⁴ ³P
    ne == 17 && return 6.0   # 3p⁵ ²P°
    ne == 18 && return 1.0   # 3p⁶ ¹S
    # 3d/4s transition-metal sequences (Ne = 19..28)
    ne == 19 && return (Z == 20 ? 2.0 : 10.0)   # Ca⁺ 4s ²S vs Ti³⁺..Ni⁹⁺ 3d ²D
    ne == 20 && return (Z == 20 ? 1.0 : 21.0)   # Ca⁰ 4s² ¹S vs Ti²⁺..Ni⁸⁺ 3d² ³F
    ne == 21 && return 28.0                      # 3d³ ⁴F
    ne == 22 && return (Z == 22 ? 21.0 : 25.0)   # Ti⁰ 3d²4s² ³F vs 3d⁴ ⁵D
    ne == 23 && return 6.0                       # 3d⁵ ⁶S
    ne == 24 && return (Z == 24 ? 7.0 : 25.0)    # Cr⁰ 3d⁵4s ⁷S vs 3d⁶ ⁵D
    ne == 25 && return 28.0                      # 3d⁷ ⁴F
    ne == 26 && return (Z == 26 ? 25.0 : 21.0)   # Fe⁰ 3d⁶4s² ⁵D vs 3d⁸ ³F
    ne == 27 && return 10.0                      # 3d⁹ ²D
    return 21.0                                  # Ni⁰ 3d⁸4s² ³F (ne == 28)
end

function _build_metal_data(Z::Int, sym::Symbol, mass_amu::Float64, chi_ev::Vector{Float64})
    @assert length(chi_ev) == Z
    chi_erg = chi_ev .* EV_ERG
    E_cum   = zeros(Float64, Z + 1)
    ln_g    = Vector{Float64}(undef, Z + 1)
    v_stage = zeros(Float64, Z + 1)
    k53     = zeros(Float64, Z + 1)
    ln_k    = zeros(Float64, Z + 1)
    for k in 0:Z
        if k >= 1
            E_cum[k + 1] = E_cum[k] + chi_erg[k]
            k53[k + 1]   = Float64(k)^(5.0 / 3.0)
            ln_k[k + 1]  = log(Float64(k))
        end
        ln_g[k + 1] = log(_iso_ground_g(Z, k))
        if k < Z
            # Potekhin/Mott effective bound-stage rms radius from valence NIST ionization potential
            rat   = RY_ERG / chi_erg[k + 1]
            nstar = Float64(k + 1) * sqrt(rat)
            r_eff = A_BOHR * sqrt(rat) * sqrt((7.0 * nstar * nstar + 5.0) / 4.0)
            v_stage[k + 1] = (4.0 * π / 3.0) * r_eff^3
        end
    end
    return MetalAtomData(Z, sym, mass_amu, chi_erg, E_cum, ln_g, v_stage, k53, ln_k)
end

const METAL_DATA_LIST = MetalAtomData[
    _build_metal_data(6,  :C,  12.011, [11.26030, 24.38332, 47.8878, 64.4939, 392.087, 489.99334]),
    _build_metal_data(7,  :N,  14.007, [14.53414, 29.6013, 47.44924, 77.4735, 97.8902, 552.0718, 667.046]),
    _build_metal_data(8,  :O,  15.999, [13.61806, 35.11730, 54.9355, 77.41353, 113.8990, 138.1197, 739.29, 871.4101]),
    _build_metal_data(10, :Ne, 20.180, [21.5646, 40.96328, 63.45, 97.12, 126.21, 157.93, 207.2759, 239.0989, 1195.8286, 1362.1995]),
    _build_metal_data(12, :Mg, 24.305, [7.64624, 15.03528, 80.1437, 109.2655, 141.27, 186.76, 225.02, 265.96, 328.06, 367.50, 1761.805, 1962.6650]),
    _build_metal_data(14, :Si, 28.085, [8.15169, 16.34585, 33.49302, 45.14181, 166.767, 205.27, 246.5, 303.54, 351.12, 401.37, 476.36, 523.42, 2437.63, 2673.182]),
    _build_metal_data(16, :S,  32.06,  [10.36001, 23.3379, 34.79, 47.222, 72.5945, 88.0530, 280.948, 328.75, 379.55, 447.5, 504.8, 564.44, 652.2, 707.01, 3223.78, 3494.1892]),
    _build_metal_data(18, :Ar, 39.948, [15.75962, 27.62967, 40.74, 59.81, 75.02, 91.009, 124.323, 143.460, 422.45, 478.69, 538.96, 618.26, 686.10, 755.74, 854.77, 918.03, 4120.8857, 4426.2296]),
    _build_metal_data(20, :Ca, 40.078, [6.11316, 11.87172, 50.9131, 67.27, 84.50, 108.78, 127.2, 147.24, 188.54, 211.275, 591.9, 657.2, 726.6, 817.6, 894.5, 974.0, 1087.0, 1157.8, 5128.8, 5469.864]),
    _build_metal_data(22, :Ti, 47.867, [6.8281, 13.5755, 27.4917, 43.2672, 99.30, 119.53, 140.8, 170.4, 192.1, 215.92, 265.07, 291.500, 787.84, 863.1, 941.9, 1044.0, 1131.0, 1221.0, 1346.0, 1425.4, 6249.0, 6625.82]),
    _build_metal_data(24, :Cr, 51.996, [6.7665, 16.4857, 30.96, 49.16, 69.46, 90.6349, 160.18, 184.7, 209.3, 244.4, 270.8, 298.0, 354.8, 384.168, 1010.6, 1097.0, 1185.0, 1299.0, 1396.0, 1496.0, 1634.0, 1721.4, 7481.7, 7894.81]),
    _build_metal_data(26, :Fe, 55.845, [7.9024, 16.1878, 30.652, 54.8, 75.0, 99.1, 124.98, 151.06, 233.6, 262.1, 290.2, 330.8, 361.0, 392.2, 457.0, 489.256, 1266.0, 1358.0, 1456.0, 1582.0, 1689.0, 1799.0, 1950.0, 2023.0, 8828.0, 9277.69]),
    _build_metal_data(28, :Ni, 58.693, [7.6398, 18.16884, 35.19, 54.9, 76.06, 108.0, 133.0, 162.0, 193.0, 224.6, 321.0, 352.0, 384.0, 430.0, 464.0, 499.0, 571.08, 607.06, 1541.0, 1648.0, 1756.0, 1894.0, 2011.0, 2131.0, 2295.0, 2399.2, 10288.8, 10775.40]),
]

const METAL_BY_Z = Dict{Int,MetalAtomData}(md.Z => md for md in METAL_DATA_LIST)

# Default CNO mixture for (X, Y, Z) calls without a nuclear abundance vector
const CNO_FRACS = (0.20, 0.06, 0.74)
const CNO_DATA  = (METAL_BY_Z[6], METAL_BY_Z[7], METAL_BY_Z[8])
const CNO_M     = (12.011 * M_AMU, 14.007 * M_AMU, 15.999 * M_AMU)

"""
Compact exact linear-mixing summary of multi-stage heavy elements (`Z > 2`)
for `f_total`, `f_coulomb`, and `eos_nonlte_dens`.
"""
struct HeavyIons{T}
    active::Bool
    n_I::T           # total heavy-element number density Σ n_s [cm⁻³]
    n_I_ion::T       # ionized heavy-ion number density Σ_{s,k≥1} n_{s,k} [cm⁻³]
    ne_I::T          # free electrons from heavy ions Σ_{s,k≥1} k n_{s,k} [cm⁻³]
    S53_I::T         # linear-mixing Coulomb moment Σ_{s,k≥1} k^(5/3) n_{s,k} [cm⁻³]
    v_ub_I::T        # bound-stage Potekhin excluded-volume sum Σ_{s,k<Z} v_{s,k} n_{s,k} [dimensionless]
    f_id_I::T        # exact multi-stage translational + mixing entropy free energy [erg cm⁻³]
    e_ion_I::T       # exact cumulative NIST ionization internal energy Σ_{s,k} E_{s,k} n_{s,k} [erg cm⁻³]
end

@inline function empty_heavy_ions(::Type{T}) where {T}
    z = zero(T)
    return HeavyIons{T}(false, z, z, z, z, z, z, z)
end

@inline function scale_heavy_ions(hi::HeavyIons{T}, λ) where {T}
    !hi.active && return hi
    nI   = λ * hi.n_I
    nIi  = λ * hi.n_I_ion
    neI  = λ * hi.ne_I
    S53  = λ * hi.S53_I
    vub  = λ * hi.v_ub_I
    S    = typeof(nI)
    z0   = zero(S)
    return HeavyIons{S}(true, nI, nIi, neI, S53, vub, z0, z0)
end

const _MAX_COMP_METALS  = 20
const _METAL_RING_SIZE  = 64
const _METAL_DATA_TUP   = Tuple(METAL_DATA_LIST)
const _METAL_IDX_BY_Z   = ntuple(z -> UInt8(something(findfirst(md -> md.Z == z, METAL_DATA_LIST), 0)), Val(32))
const _CNO_IDS          = (_METAL_IDX_BY_Z[6], _METAL_IDX_BY_Z[7], _METAL_IDX_BY_Z[8])

"""Pooled pointer-backed fixed-capacity metal list `(MetalAtomData, mass_g, n_tot_s)` for `GasComp{T}` (zero heap allocs & zero LLVM SROA)."""
struct MetalList{T} <: AbstractVector{Tuple{MetalAtomData,Float64,T}}
    len::Int
    ids::Vector{UInt8}
    masses::Vector{Float64}
    ns::Vector{T}
end
@inline Base.size(ml::MetalList) = (ml.len,)
@inline Base.length(ml::MetalList) = ml.len
@inline Base.isempty(ml::MetalList) = ml.len == 0
@inline function Base.getindex(ml::MetalList{T}, i::Int) where {T}
    @boundscheck (1 <= i <= ml.len) || throw(BoundsError(ml, i))
    @inbounds return (_METAL_DATA_TUP[ml.ids[i]], ml.masses[i], ml.ns[i])
end

mutable struct _MetalListRing{T}
    idx::Int
    empty_ml::MetalList{T}
    ids_pool::Vector{Vector{UInt8}}
    masses_pool::Vector{Vector{Float64}}
    ns_pool::Vector{Vector{T}}
end
function _MetalListRing{T}() where {T}
    em = MetalList{T}(0, UInt8[], Float64[], T[])
    return _MetalListRing{T}(0, em,
                             [Vector{UInt8}(undef, _MAX_COMP_METALS) for _ in 1:_METAL_RING_SIZE],
                             [Vector{Float64}(undef, _MAX_COMP_METALS) for _ in 1:_METAL_RING_SIZE],
                             [Vector{T}(undef, _MAX_COMP_METALS) for _ in 1:_METAL_RING_SIZE])
end

const _SLOT_METAL_LIST_RING = [Dict{DataType,Any}() for _ in 1:TITAN_MAX_SLOTS]

@inline function _get_metal_ring(::Type{T}) where {T}
    s = titan_slot()
    d = s > 0 ? (@inbounds _SLOT_METAL_LIST_RING[s]) :
        get!(() -> Dict{DataType,Any}(), task_local_storage(), :titan_metal_list_ring)::Dict{DataType,Any}
    ring = get(d, T, nothing)
    if ring === nothing
        ring = _MetalListRing{T}()
        d[T] = ring
    end
    return ring::_MetalListRing{T}
end

@inline _empty_metal_list(::Type{T}) where {T} = _get_metal_ring(T).empty_ml

@inline function _alloc_metal_bufs(::Type{T}) where {T}
    r = _get_metal_ring(T)
    nxt = (r.idx & (_METAL_RING_SIZE - 1)) + 1
    r.idx = nxt
    @inbounds return (r.ids_pool[nxt], r.masses_pool[nxt], r.ns_pool[nxt])
end

@inline function _single_metal_list(md::MetalAtomData, mg::Float64, n::T) where {T}
    ids, masses, ns = _alloc_metal_bufs(T)
    @inbounds begin
        ids[1]    = _METAL_IDX_BY_Z[md.Z]
        masses[1] = mg
        ns[1]     = n
    end
    return MetalList{T}(1, ids, masses, ns)
end

@inline function _map_metals(::Type{S2}, f::F, ml::MetalList{S1}) where {S2,F,S1}
    ml.len == 0 && return _empty_metal_list(S2)
    _, _, ns2 = _alloc_metal_bufs(S2)
    @inbounds for i in 1:ml.len
        ns2[i] = convert(S2, f(ml.ns[i]))
    end
    return MetalList{S2}(ml.len, ml.ids, ml.masses, ns2)
end

"""Composition descriptor for unified `FreeEnergyEOS` equilibrium (H, He, free neutrons, active metals)."""
struct GasComp{T}
    nH_tot::T
    nHe_tot::T
    n_n::T
    has_H::Bool
    has_He::Bool
    has_metals::Bool
    metals::MetalList{T} # (atom_data, mass_g, n_tot_s)
end

function _comp_from_xyz(ρ, X::Float64, Y::Float64, Z::Float64)
    S = promote_type(typeof(ρ), Float64)
    nH_tot  = convert(S, ρ * X / M_H)
    nHe_tot = convert(S, ρ * Y / M_HE)
    if Z > 0.0
        ids, masses, ns = _alloc_metal_bufs(S)
        @inbounds for i in 1:3
            ids[i]    = _CNO_IDS[i]
            masses[i] = CNO_M[i]
            ns[i]     = convert(S, ρ * Z * CNO_FRACS[i] / CNO_M[i])
        end
        return GasComp{S}(nH_tot, nHe_tot, zero(S), X > 0.0, Y > 0.0, true, MetalList{S}(3, ids, masses, ns))
    end
    return GasComp{S}(nH_tot, nHe_tot, zero(S), X > 0.0, Y > 0.0, false, _empty_metal_list(S))
end

function _comp_from_nuc(ρ, Y_nuc::AbstractVector, Z_vec::AbstractVector{Float64}, A_vec::AbstractVector{Float64})
    S = promote_type(typeof(ρ), eltype(Y_nuc), Float64)
    nH_tot  = zero(S)
    nHe_tot = zero(S)
    n_n     = zero(S)
    ids, masses, ns = _alloc_metal_bufs(S)
    im = 0
    @inbounds for i in eachindex(Y_nuc)
        yi = Y_nuc[i]
        pval(yi) <= 0.0 && continue
        zi_f = Z_vec[i]
        zi   = round(Int, zi_f)
        ni   = ρ * N_AVOG * yi
        pval(ni) <= 0.0 && continue
        if zi == 0
            n_n += ni
        elseif zi == 1
            nH_tot += ni
        elseif zi == 2
            nHe_tot += ni
        else
            id = (1 <= zi <= 32) ? _METAL_IDX_BY_Z[zi] : UInt8(0)
            id == UInt8(0) && error("FreeEnergyEOS: unsupported metal atomic number Z=$zi (supported: C,N,O,Ne,Mg,Si,S,Ar,Ca,Ti,Cr,Fe,Ni)")
            im += 1
            im > _MAX_COMP_METALS && error("FreeEnergyEOS: too many active metal species ($im > $_MAX_COMP_METALS)")
            ids[im]    = id
            masses[im] = A_vec[i] * M_AMU
            ns[im]     = convert(S, ni)
        end
    end
    metals = im == 0 ? _empty_metal_list(S) : MetalList{S}(im, ids, masses, ns)
    return GasComp{S}(nH_tot, nHe_tot, n_n, pval(nH_tot) > 0.0, pval(nHe_tot) > 0.0, im > 0, metals)
end

@inline function _lse2(a, b)
    m = max(a, b)
    pval(m) == -Inf && return m
    return m + log(exp(a - m) + exp(b - m))
end

"""
    eval_metal_stages(comp::GasComp, T, nc_eff, η_e, g_nI, g_q1, g_53) -> (hi::HeavyIons, ln_ne_I)

Exact variational multi-stage NIST Saha–Boltzmann softmax over all ionization stages
`k = 0 .. Z` of every active metal in `comp`. Strictly positive, overflow/underflow-free
down to `T = 10 K`, and smooth in `ForwardDiff.Dual`.
"""
@noinline function eval_metal_stages(comp::GasComp{TC}, T, nc_eff, η_e, g_nI, g_q1, g_53) where {TC}
    S = promote_type(TC, typeof(T), typeof(nc_eff), typeof(η_e), typeof(g_nI), typeof(g_q1), typeof(g_53), Float64)
    !comp.has_metals && return empty_heavy_ions(S), convert(S, -1.0e6)

    kT    = K_BOLTZ * T
    invkT = one(S) / kT
    n_I     = zero(S)
    n_I_ion = zero(S)
    ne_I    = zero(S)
    S53_I   = zero(S)
    v_ub_I  = zero(S)
    f_id_I  = zero(S)
    e_ion_I = zero(S)
    ln_ne_I = convert(S, -1.0e6)
    has_lne = false

    @inbounds for (md, mass_g, n_s) in comp.metals
        pval(n_s) <= 0.0 && continue
        Z = md.Z
        # First pass: log-weights w_k and w_max for cancellation-free softmax
        w_max = convert(S, -Inf)
        w_ion_max = convert(S, -Inf)
        # Stack-small loop (Z ≤ 28); compute w_k directly twice to avoid heap allocation
        for k in 0:Z
            idx = k + 1
            wk = md.ln_g[idx] - md.E_cum[idx] * invkT - nc_eff * md.v_stage[idx] - Float64(k) * η_e
            if k >= 1
                wk -= (g_nI + Float64(k) * g_q1 + md.k53[idx] * g_53)
                wk_e = wk + md.ln_k[idx]
                if pval(wk_e) > pval(w_ion_max)
                    w_ion_max = wk_e
                end
            end
            if pval(wk) > pval(w_max)
                w_max = wk
            end
        end

        # Second pass: exact softmax moments & log-space electron density
        Z_part   = zero(S)
        sum_ion  = zero(S)
        sum_ne   = zero(S)
        sum_53   = zero(S)
        sum_vub  = zero(S)
        sum_eion = zero(S)
        sum_ent  = zero(S)
        sum_lne  = zero(S)
        for k in 0:Z
            idx = k + 1
            wk = md.ln_g[idx] - md.E_cum[idx] * invkT - nc_eff * md.v_stage[idx] - Float64(k) * η_e
            if k >= 1
                wk -= (g_nI + Float64(k) * g_q1 + md.k53[idx] * g_53)
            end
            dw = wk - w_max
            ak = pval(dw) > -700.0 ? exp(dw) : zero(S)
            Z_part += ak
            if k >= 1
                sum_ion  += ak
                sum_ne   += Float64(k) * ak
                sum_53   += md.k53[idx] * ak
                sum_eion += md.E_cum[idx] * ak
                dwe = (wk + md.ln_k[idx]) - w_ion_max
                if pval(dwe) > -700.0
                    sum_lne += exp(dwe)
                end
            end
            if k < Z
                sum_vub += md.v_stage[idx] * ak
            end
            if pval(ak) > 0.0
                sum_ent += ak * (dw - md.ln_g[idx])
            end
        end
        invZ = one(S) / Z_part
        n_I     += n_s
        n_I_ion += n_s * (sum_ion  * invZ)
        ne_I    += n_s * (sum_ne   * invZ)
        S53_I   += n_s * (sum_53   * invZ)
        v_ub_I  += n_s * (sum_vub  * invZ)
        e_ion_I += n_s * (sum_eion * invZ)
        if pval(n_s) > 1.0e-100
            f_id_I += kT * n_s * (_safe_log_pos(n_s) + log(_lam3(mass_g, T)) - log(Z_part) - one(S) + sum_ent * invZ)
        end
        if pval(sum_lne) > 0.0 && pval(n_s) > 0.0
            ln_ne_s = _safe_log_pos(n_s) + (w_ion_max - w_max) + log(sum_lne) - log(Z_part)
            ln_ne_I = has_lne ? _lse2(ln_ne_I, ln_ne_s) : ln_ne_s
            has_lne = true
        end
    end

    hi = HeavyIons{S}(pval(n_I) > 0.0, n_I, n_I_ion, ne_I, S53_I, v_ub_I, f_id_I, e_ion_I)
    return hi, ln_ne_I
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
    # Multi-stage heavy ions (Z > 2) via exact linear-mixing moments (n_I_ion, ne_I, S53_I)
    if hi.active && pval(hi.n_I_ion) > 1.0e-100
        zbar_I = hi.ne_I / hi.n_I_ion
        Γ_I    = Γe * (hi.S53_I / hi.n_I_ion)
        f += hi.n_I_ion * (f_ii_pc00(Γ_I) + f_ie_pc00(Γe, rs, xr, zbar_I))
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
    nc = max(ne, zero(ne)) + nH + nH2 + nHe + nHep + nD + nHD + (hi.active ? hi.n_I : zero(ne))
    f_int = hi.e_ion_I + (hi.active ? (kT * nc * hi.v_ub_I) : zero(kT)) +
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

Total Helmholtz free energy density of primordial and multi-stage metal gas.
"""
function f_total(T, nH2, nH, nHp, nHe, nHep, nHepp;
                 nHm = zero(nH), nH2p = zero(nH), nLi = zero(nH), nLip = zero(nH),
                 nD = zero(nH), nDp = zero(nH), nHD = zero(nH), n_n = zero(nH),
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
        _fid_term(nHD,   M_H + M_D,       T, 1.0) +
        _fid_term(n_n,   M_P,             T, 2.0)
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

function _coulomb_dmu_kT(ne, nHp, nHep, nHepp, hi::HeavyIons, T)
    ET = promote_type(typeof(ne), typeof(nHp), typeof(nHep), typeof(nHepp), typeof(T), Float64)
    z0 = zero(ET)
    pval(ne) <= 1.0e-30 && return (z0, z0, z0, z0, z0, z0, z0)
    kT = K_BOLTZ * convert(ET, T)
    ne_s = _sdual_var(Val(1), convert(ET, ne), 1)
    ae_s = cbrt((3.0 / (4.0 * π)) / ne_s)
    rs_s = ae_s / A_BOHR
    Γe_s = (E_CHARGE * E_CHARGE / kT) / ae_s
    pF_s = H_BAR * cbrt((3.0 * π * π) * ne_s)
    xr_s = pF_s / (M_E * C_LIGHT)
    TF_s = (pF_s * pF_s) / (2.0 * M_E * K_BOLTZ)
    t_s  = convert(ET, T) / TF_s

    fee_s = ne_s * f_ee_ksdt(rs_s, t_s, Γe_s)
    d_ne  = fee_s.d[1]

    nZ1 = nHp + nHep
    if pval(nZ1) >= 0.0
        f1_s = f_ii_pc00(Γe_s) + f_ie_pc00(Γe_s, rs_s, xr_s, one(ET))
        c_Z1 = f1_s.v
        d_ne += nZ1 * f1_s.d[1]
    else
        c_Z1 = z0
    end

    if pval(nHepp) >= 0.0
        Γ2_s = Γe_s * (2.0 * cbrt(4.0))
        f2_s = f_ii_pc00(Γ2_s) + f_ie_pc00(Γe_s, rs_s, xr_s, convert(ET, 2.0))
        c_Hepp = f2_s.v
        d_ne += nHepp * f2_s.d[1]
    else
        c_Hepp = z0
    end

    c_nI = z0; c_neI = z0; c_S53 = z0
    if hi.active && pval(hi.n_I_ion) > 1.0e-100
        inv_nI = one(ET) / hi.n_I_ion
        zbar_I = hi.ne_I * inv_nI
        s53_b  = hi.S53_I * inv_nI
        fI_ne  = f_ii_pc00(Γe_s * s53_b) + f_ie_pc00(Γe_s, rs_s, xr_s, zbar_I)
        d_ne  += hi.n_I_ion * fI_ne.d[1]

        ΓI_s  = _sdual_var(Val(1), Γe_s.v * s53_b, 1)
        fii_I = f_ii_pc00(ΓI_s)
        Z_s   = _sdual_var(Val(1), convert(ET, zbar_I), 1)
        fie_I = f_ie_pc00(Γe_s.v, rs_s.v, xr_s.v, Z_s)
        c_nI  = (fii_I.v + fie_I.v) - ΓI_s.v * fii_I.d[1] - zbar_I * fie_I.d[1]
        c_neI = fie_I.d[1]
        c_S53 = Γe_s.v * fii_I.d[1]
    end
    return (c_Z1, c_Z1, c_Hepp, d_ne, c_nI, c_neI, c_S53)
end

function _hs_dmu_kT(nH2, nH, nHe, nHp, nHep, nHepp, T; par::HSPar = DEFAULT_HSPAR)
    ET = promote_type(typeof(nH2), typeof(nH), typeof(nHe), typeof(nHp), typeof(nHep), typeof(nHepp), typeof(T), Float64)
    d2 = convert(ET, d_H2(T, par)); d1 = convert(ET, d_H(T, par)); dhe = convert(ET, d_He(T, par))
    ξ0   = nH2 + nH + nHe
    ξ1_0 = 0.5 * (nH2 * d2 + nH * d1 + nHe * dhe)
    ξ2_0 = π * (nH2 * d2 * d2 + nH * d1 * d1 + nHe * dhe * dhe)
    η0   = (π / 6.0) * (nH2 * d2^3 + nH * d1^3 + nHe * dhe^3)
    η0_s   = _sdual_var(Val(1), convert(ET, η0), 1)
    q_s    = η0_s / par.η_star
    invf_s = 1.0 / sqrt(1.0 + q_s * q_s)
    s_s    = cbrt(invf_s)
    ξ1_s   = s_s * ξ1_0
    ξ2_s   = (s_s * s_s) * ξ2_0
    η_s    = invf_s * η0_s
    h_s    = _bmcsl_h(η_s)
    Φ_s    = -ξ0 * log1p(-η_s) + (ξ1_s * ξ2_s) / (1.0 - η_s) + (ξ2_s * ξ2_s * ξ2_s / (36.0 * π)) * h_s

    omη      = one(ET) - η_s.v
    dΦ_dξ0   = -log1p(-η_s.v)
    dΦ_dξ1_0 = (s_s.v * ξ2_s.v) / omη
    dΦ_dξ2_0 = (s_s.v * s_s.v) * (ξ1_s.v / omη + (ξ2_s.v * ξ2_s.v / (12.0 * π)) * h_s.v)
    dΦ_dη0   = Φ_s.d[1]

    v2 = (π / 6.0) * (par.dc_H2 * A_BOHR)^3
    v1 = (π / 6.0) * (par.dc_H  * A_BOHR)^3
    vh = (π / 6.0) * (par.dc_He * A_BOHR)^3
    ηc = nH2 * v2 + nH * v1 + nHe * vh + nHp * (0.5 * v2) + (nHep + nHepp) * vh
    eps_kT   = (par.ε_rep_eV * EV_ERG) / (K_BOLTZ * convert(ET, T))
    drep_dξ0 = eps_kT * ηc * ηc
    drep_dηc = 2.0 * eps_kT * ξ0 * ηc

    h_H2   = dΦ_dξ0 + (0.5 * d2)  * dΦ_dξ1_0 + (π * d2  * d2)  * dΦ_dξ2_0 + ((π / 6.0) * d2^3)  * dΦ_dη0 + drep_dξ0 + v2 * drep_dηc
    h_H    = dΦ_dξ0 + (0.5 * d1)  * dΦ_dξ1_0 + (π * d1  * d1)  * dΦ_dξ2_0 + ((π / 6.0) * d1^3)  * dΦ_dη0 + drep_dξ0 + v1 * drep_dηc
    h_He   = dΦ_dξ0 + (0.5 * dhe) * dΦ_dξ1_0 + (π * dhe * dhe) * dΦ_dξ2_0 + ((π / 6.0) * dhe^3) * dΦ_dη0 + drep_dξ0 + vh * drep_dηc
    h_Hp   = (0.5 * v2) * drep_dηc
    h_Hep  = vh * drep_dηc
    h_Hepp = vh * drep_dηc
    return (h_H2, h_H, h_Hp, h_He, h_Hep, h_Hepp)
end

"""
    delta_mu_ex_7(T, nH2, nH, nHp, nHe, nHep, nHepp, ne; ...) -> NTuple{7}

Dimensionless non-ideal chemical potential shifts `(Δμ_H2, Δμ_H, Δμ_Hp, Δμ_He, Δμ_Hep, Δμ_Hepp, Δμ_e) / (k_B T)`.
Uses exact analytical unbounding, Fermi–Dirac, Coulomb, and BMCSL hard-sphere derivatives
(`SDual{1}` scalar chain rule — ZERO nested ForwardDiff tags!).
"""
function delta_mu_ex_7(T, nH2, nH, nHp, nHe, nHep, nHepp, ne;
                       hi::HeavyIons = empty_heavy_ions(promote_type(typeof(T), typeof(nH), Float64)),
                       pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                       par::HSPar = DEFAULT_HSPAR)
    ET = promote_type(typeof(T), typeof(nH2), typeof(nH), typeof(nHp),
                      typeof(nHe), typeof(nHep), typeof(nHepp), typeof(ne), typeof(hi.n_I), Float64)
    kT  = K_BOLTZ * T
    ikT = one(ET) / kT
    ne_pos = pval(ne) > 0.0 ? convert(ET, ne) : zero(ET)
    nc  = ne_pos + nH + nH2 + nHe + nHep
    hi.active && (nc += hi.n_I)      # heavy ions are excitation-volume perturbers, exactly as in `_chem_shifts`

    # 1. Analytical Potekhin unbounding shift derivatives
    gp_H2 = convert(ET, par.α_ub_H2^3 * V_H2_UNIT)
    g_H2  = nc * gp_H2
    g_H,   gp_H   = _atom_g_gp(HI_DATA,   T, nc, par.α_ub_H^3)
    g_He,  gp_He  = _atom_g_gp(HEI_DATA,  T, nc, par.α_ub_He^3)
    g_Hep, gp_Hep = _atom_g_gp(HEII_DATA, T, nc, par.α_ub_He^3)
    S_nc = nH2 * gp_H2 + nH * gp_H + nHe * gp_He + nHep * gp_Hep
    hi.active && (S_nc += hi.v_ub_I)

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

    # 3. Exact analytical SDual{1} Coulomb + BMCSL hard-sphere chemical potential shifts
    if coulomb && pval(ne) > 1e-30
        cHp, cHep, cHepp, cne, _, _, _ = _coulomb_dmu_kT(ne, nHp, nHep, nHepp, hi, T)
        d3 += cHp; d5 += cHep; d6 += cHepp; d7 += cne
    end
    if hs
        h1, h2, h3, h4, h5, h6 = _hs_dmu_kT(nH2, nH, nHe, nHp, nHep, nHepp, T; par)
        d1 += h1; d2 += h2; d3 += h3; d4 += h4; d5 += h5; d6 += h6
    end
    return (d1, d2, d3, d4, d5, d6, d7)
end

# ==============================================================================
# 7. Exact Equilibrium Solver: R(w) = Δμ/(k_B T) = 0 + Exact IFT Derivatives
# ==============================================================================
function _unpack_z_full(z, nH_tot, nHe_tot, ln_ne_I, has_H::Bool, has_He::Bool, has_metals::Bool)
    T0 = promote_type(eltype(z), typeof(nH_tot), typeof(nHe_tot), typeof(ln_ne_I), Float64)
    z0 = zero(T0)
    if has_H
        mH_ = max(zero(z[1]), z[1], z[2])
        a0 = exp(-mH_); a2 = exp(z[1] - mH_); ap = exp(z[2] - mH_)
        sH = a0 + a2 + ap
        nH  = nH_tot * (a0 / sH)
        nH2 = 0.5 * nH_tot * (a2 / sH)
        nHp = nH_tot * (ap / sH)
        ln_nH  = log(nH_tot) - mH_ - log(sH)
        ln_nHp = ln_nH + z[2]
    else
        nH = z0; nH2 = z0; nHp = z0
        ln_nH = convert(T0, -1.0e6); ln_nHp = convert(T0, -1.0e6)
    end

    if has_He
        z34  = z[3] + z[4]
        mHe_ = max(zero(z[3]), z[3], z34)
        b0 = exp(-mHe_); b1 = exp(z[3] - mHe_); b2 = exp(z34 - mHe_)
        sHe = b0 + b1 + b2
        nHe   = nHe_tot * (b0 / sHe)
        nHep  = nHe_tot * (b1 / sHe)
        nHepp = nHe_tot * (b2 / sHe)
        ln_nHe   = log(nHe_tot) - mHe_ - log(sHe)
        ln_nHep  = ln_nHe + z[3]
        ln_nHepp = ln_nHe + z34
    else
        nHe = z0; nHep = z0; nHepp = z0
        ln_nHe = convert(T0, -1.0e6); ln_nHep = convert(T0, -1.0e6); ln_nHepp = convert(T0, -1.0e6)
    end

    ln_ne = convert(T0, -1.0e6)
    has_e = false
    if has_H
        ln_ne = ln_nHp; has_e = true
    end
    if has_He
        ln_he_e = _lse2(ln_nHep, ln_nHepp + log(2.0))
        ln_ne = has_e ? _lse2(ln_ne, ln_he_e) : ln_he_e
        has_e = true
    end
    if has_metals && pval(ln_ne_I) > -9.0e5
        ln_ne = has_e ? _lse2(ln_ne, ln_ne_I) : ln_ne_I
    end
    return (convert(T0, nH2), convert(T0, nH), convert(T0, nHp),
            convert(T0, nHe), convert(T0, nHep), convert(T0, nHepp),
            convert(T0, ln_nH), convert(T0, ln_ne))
end

@inline function _atom_lnZ_gp(data::Vector{Tuple{Float64,Float64,Float64}}, T, nc, α3::Float64 = 1.0)
    kT = K_BOLTZ * T
    v1 = data[1][3]
    z_ub = zero(T + nc)
    dv   = zero(T + nc)
    @inbounds for i in eachindex(data)
        Ei, gi, vi = data[i]
        arg = -Ei / kT - nc * α3 * (vi - v1)
        if pval(arg) > -700.0
            t = gi * exp(arg)
            z_ub += t
            dv   += t * (vi - v1)
        end
    end
    lnZ = -nc * α3 * v1 + log(z_ub)
    gp  = α3 * (v1 + dv / z_ub)
    return lnZ, gp
end

"""
Electron chemical potential `μ_e/(k_B T)` (rest mass excluded) for `ln n_e`, exact Fermi–Dirac / e± at
`ln n_e > -400` (or hot pair plasma), Boltzmann limit below. Shared by the residual and the metal-field start.
"""
@inline function _mue_over_kT(ln_ne, T, pairs::Bool, ::Type{ET}) where {ET}
    if pval(ln_ne) > -400.0 || (pairs && pval(T) > 5.0e7)
        ne_use = pval(ln_ne) > -700.0 ? exp(ln_ne) : zero(ET)
        _, μe, _, _ = electron_f(ne_use, T; pairs)
        return μe * (one(ET) / (K_BOLTZ * convert(ET, T)))
    else
        return ln_ne - log(2.0 / _lam3(M_E, T))
    end
end

"""
Exact single-pass chemical-equilibrium residual `R(w) = 0` for `f_total` using exact
analytical `SDual{1}` scalar chain rule (ZERO nested ForwardDiff!).
- When `!comp.has_metals`: `w` has length 4 (`[z1, z2, z3, z4]`).
- When `comp.has_metals`: `w` has length 9 (`[z1, z2, z3, z4, η_e, g_nI, g_q1, g_53, ln_nc_eff]`),
  solving exact multi-stage NIST ionization for every active heavy element in `comp`.
"""
function _chem_resid_comp(w, T, comp::GasComp{TC};
                          pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                          par::HSPar = DEFAULT_HSPAR) where {TC}
    ET = promote_type(eltype(w), typeof(T), TC, Float64)
    ikT = one(ET) / (K_BOLTZ * convert(ET, T))
    hm = comp.has_metals

    if hm
        nc_eff = exp(w[9])
        hi, ln_ne_I = eval_metal_stages(comp, T, nc_eff, w[5], w[6], w[7], w[8])
    else
        hi = empty_heavy_ions(ET)
        ln_ne_I = convert(ET, -1.0e6)
    end

    nH2, nH, nHp, nHe, nHep, nHepp, ln_nH, ln_ne =
        _unpack_z_full(w, comp.nH_tot, comp.nHe_tot, ln_ne_I, comp.has_H, comp.has_He, hm)

    sh = _chem_shifts(T, nH2, nH, nHp, nHe, nHep, nHepp, nHp + nHep + 2.0 * nHepp, ln_ne, hi, hm,
                      comp.has_H || comp.has_He, pairs, coulomb, hs, par, ET)

    # 4. Assemble H/He Saha-Boltzmann residuals (exact stationary conditions of f_total!)
    lH = _lam3(M_H, T); lH2 = _lam3(2.0 * M_H, T); lp = _lam3(M_P, T)
    lHe = _lam3(M_HE, T); lHep = _lam3(M_HE - M_E, T); lHepp = _lam3(M_HE - 2.0 * M_E, T)

    g_H2_m_2H  = (E0_H2 - 2.0 * E0_H) * ikT - (sh.lnZ_H2 - 2.0 * sh.lnZ_H) - sh.S_nc + (sh.c1 - 2.0 * sh.c2)
    g_Hp_m_H   = (E0_HP - E0_H) * ikT + sh.lnZ_H + (sh.c3 - sh.c2) + sh.c7
    g_Hep_m_He = (E0_HEP - E0_HE) * ikT - (sh.lnZ_Hep - sh.lnZ_He) + sh.S_nc + (sh.c5 - sh.c4) + sh.c7
    g_Hepp_m_1 = (E0_HEPP - E0_HEP) * ikT + sh.lnZ_Hep + (sh.c6 - sh.c5) + sh.c7
    μe_kT = sh.μe_kT

    r1 = comp.has_H  ? ((w[1] - log(2.0) - ln_nH) + log(lH2 / (lH * lH)) + g_H2_m_2H) : w[1]
    r2 = comp.has_H  ? (w[2] - log(2.0) + log(lp / lH) + μe_kT + g_Hp_m_H)            : w[2]
    r3 = comp.has_He ? (w[3] + log(lHep / lHe) + μe_kT + g_Hep_m_He)                  : w[3]
    r4 = comp.has_He ? (w[4] + log(lHepp / lHep) + μe_kT + g_Hepp_m_1)                : w[4]

    if !hm
        return ET[r1, r2, r3, r4]
    end
    # 5. Assemble exact multi-stage metal excess-field consistency residuals
    r5, r6, r7, r8, r9 = _metal_field_resid(w[5], w[6], w[7], w[8], w[9], sh)
    return ET[r1, r2, r3, r4, r5, r6, r7, r8, r9]
end

"""
Shared mean-field shifts of the chemical-equilibrium residual, evaluated at fixed species densities
`(nH2 … nHepp)`, kinetic electron density `ne_k` (H/He electrons), log electron density `ln_ne` (kinetic +
metal) and metal moments `hi`: excitation-volume density `nc`, the Potekhin unbound-state terms, the Coulomb /
hard-sphere chemical-potential shifts `c1…c10` and the electron chemical potential `μ_e/kT`.
Used by BOTH the full LTE residual `_chem_resid_comp` and the fixed-H/He metal block
`_metal_resid_fixed` (coupled non-LTE kinetics), so there is ONE definition of these terms.
"""
function _chem_shifts(T, nH2, nH, nHp, nHe, nHep, nHepp, ne_k, ln_ne, hi::HeavyIons, hm::Bool,
                              has_HHe::Bool, pairs::Bool, coulomb::Bool, hs::Bool, par::HSPar,
                              ::Type{ET}) where {ET}
    ne = ne_k + hi.ne_I
    ne_pos = pval(ne) > 0.0 ? ne : zero(ET)
    nc = ne_pos + nH + nH2 + nHe + nHep + (hm ? hi.n_I : zero(ET))

    # 1. Exact analytical internal + Potekhin unbounding derivatives
    # (`_metal_resid_fixed` calls with `has_HHe = false` and never reads `lnZ_H2..lnZ_Hep`)
    lnZ_H2_v = has_HHe ? lnZ_H2(T, nc; par) : zero(ET)
    gp_H2    = convert(ET, par.α_ub_H2^3 * V_H2_UNIT)
    lnZ_H_v,   gp_H   = _atom_lnZ_gp(HI_DATA,   T, nc, par.α_ub_H^3)
    lnZ_He_v,  gp_He  = _atom_lnZ_gp(HEI_DATA,  T, nc, par.α_ub_He^3)
    lnZ_Hep_v, gp_Hep = _atom_lnZ_gp(HEII_DATA, T, nc, par.α_ub_He^3)
    S_nc = nH2 * gp_H2 + nH * gp_H + nHe * gp_He + nHep * gp_Hep + (hm ? hi.v_ub_I : zero(ET))

    # 2. Exact analytical SDual{1} derivatives of f_coulomb + f_hs_bmcsl (ZERO SDual{10} bloat!)
    c1 = zero(ET); c2 = zero(ET); c3 = zero(ET); c4 = zero(ET); c5 = zero(ET)
    c6 = zero(ET); c7 = zero(ET); c8 = zero(ET); c9 = zero(ET); c10 = zero(ET)
    if coulomb && pval(ne_pos) > 1.0e-30
        cHp, cHep, cHepp, cne, cnI, cneI, cS53 = _coulomb_dmu_kT(ne_pos, nHp, nHep, nHepp, hi, T)
        c3 += cHp; c5 += cHep; c6 += cHepp; c7 += cne; c8 += cnI; c9 += cneI; c10 += cS53
    end
    if hs && has_HHe
        h1, h2, h3, h4, h5, h6 = _hs_dmu_kT(nH2, nH, nHe, nHp, nHep, nHepp, T; par)
        c1 += h1; c2 += h2; c3 += h3; c4 += h4; c5 += h5; c6 += h6
    end

    # 3. Exact Fermi–Dirac / relativistic e± electron chemical potential (log-safe at low T)
    μe_kT = _mue_over_kT(ln_ne, T, pairs, ET)
    return (; nc, lnZ_H2 = lnZ_H2_v, lnZ_H = lnZ_H_v, lnZ_He = lnZ_He_v, lnZ_Hep = lnZ_Hep_v,
              S_nc, c1, c2, c3, c4, c5, c6, c7, c8, c9, c10, μe_kT)
end

"""Metal excess-field consistency residuals `(r5 … r9)` of the fields `m = (η_e, g_nI, g_q1, g_53, ln n_c)`;
`sh` is the output of `_chem_shifts`."""
@inline function _metal_field_resid(m1, m2, m3, m4, m5, sh)
    μe_tot_kT = sh.μe_kT + sh.c7 + sh.S_nc
    return m1 - μe_tot_kT, m2 - sh.c8, m3 - sh.c9, m4 - sh.c10, m5 - log(sh.nc)
end

@inline function _init_lne_diff(lne::Float64, T::Float64, kT::Float64, nQe::Float64,
                                lnKH2::Float64, lnSH::Float64, lnS1::Float64, lnS2::Float64,
                                nH_tot::Float64, nHe_tot::Float64, comp::GasComp{Float64}, pairs::Bool)
    μe_id = if lne > -400.0 || (pairs && T > 5.0e7)
        ne_v = lne > -700.0 ? exp(lne) : 0.0
        electron_f(ne_v, T; pairs)[2] / kT
    else
        lne - log(nQe)
    end
    # Effective ideal log-electron density shifted by degeneracy: lne_eff = μe_id + log(nQe)
    lne_eff = μe_id + log(nQe)
    ln_ne_rhs = -1.0e6
    has_r = false
    if comp.has_H
        r_p = exp(clamp(lnSH - lne_eff, -300.0, 300.0))
        b   = 1.0 + r_p
        invK = exp(clamp(-lnKH2, -300.0, 300.0))
        nH_  = 2.0 * nH_tot / (b + sqrt(b * b + 8.0 * invK * nH_tot))
        ln_nHp_ = log(max(nH_, 1.0e-300)) + (lnSH - lne_eff)
        ln_ne_rhs = ln_nHp_; has_r = true
    end
    if comp.has_He
        r1 = exp(clamp(lnS1 - lne_eff, -300.0, 300.0))
        r2 = exp(clamp(lnS2 - lne_eff, -300.0, 300.0))
        f0 = 1.0 / (1.0 + r1 * (1.0 + r2))
        ln_nHe0 = log(nHe_tot) + log(max(f0, 1.0e-300))
        ln_he = _lse2(ln_nHe0 + (lnS1 - lne_eff), ln_nHe0 + (lnS1 + lnS2 - 2.0 * lne_eff) + log(2.0))
        ln_ne_rhs = has_r ? _lse2(ln_ne_rhs, ln_he) : ln_he
        has_r = true
    end
    if comp.has_metals
        _, ln_ne_I = eval_metal_stages(comp, T, 0.0, μe_id, 0.0, 0.0, 0.0)
        if ln_ne_I > -9.0e5
            ln_ne_rhs = has_r ? _lse2(ln_ne_rhs, ln_ne_I) : ln_ne_I
        end
    end
    return ln_ne_rhs - lne
end

function _init_w(T::Float64, comp::GasComp{Float64}; pairs::Bool = true, coulomb::Bool = true,
                 hs::Bool = true, par::HSPar = DEFAULT_HSPAR)
    nH_tot  = comp.nH_tot
    nHe_tot = comp.nHe_tot
    kT = K_BOLTZ * T
    lH = _lam3(M_H, T); lH2 = _lam3(2.0 * M_H, T); le = _lam3(M_E, T)
    nQe = 2.0 / le
    lnZH  = lnZ_atom(HI_DATA, T, 0.0, 1.0); lnZH2 = lnZ_H2(T, 0.0; par)
    lnZHe = lnZ_atom(HEI_DATA, T, 0.0, 1.0); lnZHep = lnZ_atom(HEII_DATA, T, 0.0, 1.0)
    lnKH2 = log(lH2 / (lH * lH)) + 2.0 * lnZH - lnZH2 - D0_H2_ERG / kT
    lnSH  = log(4.0 / le) - lnZH - CHI_H_ERG / kT
    lnS1  = log(2.0 / le) + lnZHep - lnZHe - CHI_HE1_ERG / kT
    lnS2  = log(2.0 / le) - lnZHep - CHI_HE2_ERG / kT

    ne_metal_max = comp.has_metals ? sum(md.Z * n_s for (md, _, n_s) in comp.metals; init = 0.0) : 0.0
    nemax = max(nH_tot + 2.0 * nHe_tot + ne_metal_max, 1.0e-30)

    # 1D monotone log-space bisection for ideal+FD electron density (works from 10 K to 10¹⁰ K!)
    lo = log(nemax) - 1000.0
    hi_b = log(nemax) + 2.0
    if _init_lne_diff(lo, T, kT, nQe, lnKH2, lnSH, lnS1, lnS2, nH_tot, nHe_tot, comp, pairs) <= 0.0
        lne = lo
    elseif _init_lne_diff(hi_b, T, kT, nQe, lnKH2, lnSH, lnS1, lnS2, nH_tot, nHe_tot, comp, pairs) >= 0.0
        lne = hi_b
    else
        for _ in 1:80
            m = 0.5 * (lo + hi_b)
            _init_lne_diff(m, T, kT, nQe, lnKH2, lnSH, lnS1, lnS2, nH_tot, nHe_tot, comp, pairs) > 0.0 ? (lo = m) : (hi_b = m)
            hi_b - lo < 1.0e-11 && break
        end
        lne = 0.5 * (lo + hi_b)
    end
    μe_0 = if lne > -400.0 || (pairs && T > 5.0e7)
        ne_v = lne > -700.0 ? exp(lne) : 0.0
        electron_f(ne_v, T; pairs)[2] / kT
    else
        lne - log(nQe)
    end
    lne_eff = μe_0 + log(nQe)
    r_p  = exp(clamp(lnSH - lne_eff, -300.0, 300.0))
    b    = 1.0 + r_p
    invK = exp(clamp(-lnKH2, -300.0, 300.0))
    nH_  = comp.has_H ? (2.0 * nH_tot / (b + sqrt(b * b + 8.0 * invK * nH_tot))) : 1.0e-30
    z1 = comp.has_H  ? (log(2.0) - lnKH2 + log(max(nH_, 1.0e-300))) : 0.0
    z2 = comp.has_H  ? (lnSH - lne_eff) : 0.0
    z3 = comp.has_He ? (lnS1 - lne_eff) : 0.0
    z4 = comp.has_He ? (lnS2 - lne_eff) : 0.0
    return Float64[z1, z2, z3, z4]
end

# ------------------------------------------------------------------------------
# Metal block. The excess-field unknowns m = (η_e, g_nI, g_q1, g_53, ln n_c) of `_chem_resid_comp`
# are explicit mean-field quantities of the metal stage distribution. For a given H/He state w4 = (z1..z4)
# they solve the 5 residuals R[5:9] = 0 ("slaved" metal fields, `_solve_metal_fields`). The solver first
# solves the METAL-FREE H/He system (same unknowns, seeds and iterations as Z = 0), then adds the metals
# to every converged H/He state (`_add_metals`): slaved fields as start, then the full 9-unknown Newton.
# A trace metal therefore starts at (and stays on) the metal-free solution, and a poor ideal-Saha start
# for the metal fields can no longer pull the H/He unknowns off the root.
# ------------------------------------------------------------------------------

"""Start for the metal fields at fixed `w4`: 1-D monotone (Illinois regula falsi) root for `η_e = μ_e/kT` (electron
neutrality of H/He + metal stages, ideal stage energies), then Picard relaxation of the Coulomb shifts."""
function _metal_fields_start(w4::AbstractVector{Float64}, T::Float64, comp::GasComp{Float64};
                             pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                             par::HSPar = DEFAULT_HSPAR)
    nH2, nH, nHp, nHe, nHep, nHepp, _, ln_ne_hh =
        _unpack_z_full(w4, comp.nH_tot, comp.nHe_tot, -1.0e6, comp.has_H, comp.has_He, false)
    Rm(m) = _chem_resid_comp(vcat(w4, m), T, comp; pairs, coulomb, hs, par)[5:9]
    return _metal_fields_start_core(Rm, T, comp, ln_ne_hh, nHp + nHep + 2.0 * nHepp, nH, nH2, nHe, nHep, pairs)
end

"""Shared body of `_metal_fields_start` for any 5-vector metal residual `Rm(m)` (`m = (η_e, g_nI, g_q1, g_53,
ln n_c)`): `ln_ne_hh` / `ne_k` are the log and linear H/He electron density, `(nH, nH2, nHe, nHep)` the
neutral/excitation-volume perturbers entering `n_c`."""
function _metal_fields_start_core(Rm, T::Float64, comp::GasComp{Float64}, ln_ne_hh, ne_k, nH, nH2, nHe, nHep,
                                  pairs::Bool)
    function ln_ne_tot(η)
        _, ln_ne_I = eval_metal_stages(comp, T, 0.0, η, 0.0, 0.0, 0.0)
        return ln_ne_I > -9.0e5 ? _lse2(ln_ne_hh, ln_ne_I) : ln_ne_hh
    end
    h(η) = _mue_over_kT(ln_ne_tot(η), T, pairs, Float64) - η     # strictly decreasing in η
    # Illinois regula falsi on [-3000, 3000] (widened geometrically only if extreme degeneracy puts μ_e/kT outside [-3000, 3000]),
    # stopped when the bracket is narrower than 1e-12 max(1, |lo|); h is almost linear (slope -1).
    lo = -3000.0; hi_b = 3000.0
    flo = h(lo); fhi = h(hi_b)
    while fhi > 0.0 && hi_b < 1.0e9
        hi_b *= 4.0
        fhi = h(hi_b)
    end
    while flo < 0.0 && lo > -1.0e9
        lo *= 4.0
        flo = h(lo)
    end
    η0 = lo; side = 0
    for _ in 1:200
        η0 = (lo * fhi - hi_b * flo) / (fhi - flo)
        f0 = h(η0)
        f0 == 0.0 && break
        if f0 > 0.0
            lo = η0; flo = f0
            side == 1 && (fhi *= 0.5)
            side = 1
        else
            hi_b = η0; fhi = f0
            side == -1 && (flo *= 0.5)
            side = -1
        end
        hi_b - lo < 1.0e-12 * max(1.0, abs(lo)) && break
    end
    hi0, _ = eval_metal_stages(comp, T, 0.0, η0, 0.0, 0.0, 0.0)
    ne0  = max(ne_k + hi0.ne_I, 0.0)
    nc0  = max(ne0 + nH + nH2 + nHe + nHep + hi0.n_I, 1.0e-300)
    m = Float64[η0, 0.0, 0.0, 0.0, log(nc0)]
    for _ in 1:4
        R = Rm(m)
        all(isfinite, R) || break
        m[1:4] .-= R[1:4]
    end
    return m
end

"""
Pseudo-transient Newton (switched evolution relaxation) for the metal-field residuals `R[5:9](w4, m) = 0`
from `m0`: steps `-(J + I/Δt)⁻¹ R` with `Δt ← Δt·|R_old|/|R_new|`, i.e. damped Picard relaxation of the
mean-field shifts far from the root and quadratic Newton near it (Δt → ∞). The metal block is a fixed-point
problem whose Jacobian has eigenvalues of both signs far from the root (Coulomb shifts reach 10²–10³ kT in
the pressure-ionized regime), where plain backtracking Newton stalls. Returns `(m, ok)`.
"""
function _metal_fields_newton(w4::AbstractVector{Float64}, T::Float64, comp::GasComp{Float64},
                              m0::Vector{Float64}; pairs::Bool = true, coulomb::Bool = true,
                              hs::Bool = true, par::HSPar = DEFAULT_HSPAR)
    Rm(m) = _chem_resid_comp(vcat(w4, m), T, comp; pairs, coulomb, hs, par)[5:9]
    return _metal_fields_newton(Rm, m0)
end

"""`_metal_fields_newton` for any 5-vector metal residual `Rm(m)`."""
function _metal_fields_newton(Rm, m0::Vector{Float64})
    m = copy(m0)
    cfg = ForwardDiff.JacobianConfig(Rm, m, ForwardDiff.Chunk{5}())
    R = Rm(m)
    all(isfinite, R) || return m, false
    rn = maximum(abs, R)
    Δt = 1.0
    for _ in 1:400
        rn <= 1.0e-12 * max(1.0, maximum(abs, m)) && return m, true
        J = ForwardDiff.jacobian(Rm, m, cfg)
        all(isfinite, J) || return m, false
        δ = try -((J + I / Δt) \ R) catch; return m, false end
        mt = m .+ δ
        Rt = all(isfinite, δ) ? Rm(mt) : fill(NaN, 5)
        if !all(isfinite, Rt)
            Δt *= 0.25
            Δt < 1.0e-12 && return m, false
            continue
        end
        rnt = maximum(abs, Rt)
        Δt = min(Δt * rn / max(rnt, 1.0e-300), 1.0e14)
        m, R, rn = mt, Rt, rnt
    end
    return m, rn <= 1.0e-10 * max(1.0, maximum(abs, m))
end

"""Metal fields slaved to `w4`; warm start `m0` (if any) falls back to a fresh start on failure."""
function _solve_metal_fields(w4::AbstractVector{Float64}, T::Float64, comp::GasComp{Float64},
                             m0::Union{Nothing,Vector{Float64}}; kw...)
    if m0 !== nothing
        m, ok = _metal_fields_newton(w4, T, comp, m0; kw...)
        ok && return m, true
    end
    return _metal_fields_newton(w4, T, comp, _metal_fields_start(w4, T, comp; kw...); kw...)
end

# ------------------------------------------------------------------------------
# Metals at FIXED H/He populations (coupled non-LTE kinetics). In `:primordial_coupled` mode the H/He
# ionization/dissociation state is a kinetic variable, but the metals' ionization stages stay in the SAME
# equilibrium of the SAME `f_total`: the 5 metal-field residuals `R[5:9]` of `_chem_resid_comp` evaluated at the
# kinetic species densities (the Coulomb/excitation-volume shifts see the kinetic n_e plus the metals' own
# electrons, solved self-consistently). `_metal_resid_fixed` shares every term with `_chem_resid_comp`
# through `_chem_shifts`; `_solve_metals_fixed` reuses the start/Newton machinery of `_add_metals`.
# ------------------------------------------------------------------------------

"""Metals-only copy of `comp` (no H, He, neutrons); the abundance type is preserved (Dual-safe)."""
_metals_only(comp::GasComp{S}) where {S} =
    GasComp{S}(zero(S), zero(S), zero(S), false, false, comp.has_metals, comp.metals)

"""Metals-only `GasComp` of a `NucNet` abundance vector (all `Z > 2` species; H/He come from the kinetics)."""
metal_comp_from_nuc(ρ, Y_nuc::AbstractVector, Z_vec::AbstractVector{Float64}, A_vec::AbstractVector{Float64}) =
    _metals_only(_comp_from_nuc(ρ, Y_nuc, Z_vec, A_vec))

"""Metals-only `GasComp` of the solar-scaled C:N:O mix of metal mass fraction `Z` (as `eos_lte(...; Z)`)."""
metal_comp_from_z(ρ, Z::Float64) = _metals_only(_comp_from_xyz(ρ, 0.0, 0.0, Z))

"""Residual `R[5:9](m)` as a stack `NTuple{5,ET}` (zero heap allocations) at FIXED H/He species `sp` and `ne_k`."""
@inline function _metal_resid_tup(m::NTuple{5,TM}, T, mcomp::GasComp{TC}, sp::NTuple{6,TS}, ne_k;
                                  pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                                  par::HSPar = DEFAULT_HSPAR) where {TM,TC,TS}
    nH2, nH, nHp, nHe, nHep, nHepp = sp
    ET = promote_type(TM, typeof(T), TC, TS, typeof(ne_k), Float64)
    hi, ln_ne_I = eval_metal_stages(mcomp, T, exp(m[5]), m[1], m[2], m[3], m[4])
    ln_ne_hh = pval(ne_k) > 0.0 ? convert(ET, log(ne_k)) : convert(ET, -1.0e6)
    ln_ne = pval(ln_ne_I) > -9.0e5 ? (pval(ne_k) > 0.0 ? convert(ET, _lse2(ln_ne_hh, ln_ne_I)) : convert(ET, ln_ne_I)) : ln_ne_hh
    sh = _chem_shifts(T, nH2, nH, nHp, nHe, nHep, nHepp, ne_k, ln_ne, hi, true, false,
                      pairs, coulomb, hs, par, ET)
    r5, r6, r7, r8, r9 = _metal_field_resid(m[1], m[2], m[3], m[4], m[5], sh)
    return (convert(ET, r5), convert(ET, r6), convert(ET, r7), convert(ET, r8), convert(ET, r9))
end

"""Residual `R[5:9](m)` of the metal fields `m = (η_e, g_nI, g_q1, g_53, ln n_c)` at FIXED H/He species `sp =
(nH2, nH, nHp, nHe, nHep, nHepp)` and kinetic electron density `ne_k`; identical terms to `_chem_resid_comp`."""
@noinline function _metal_resid_fixed(m, T, mcomp::GasComp{TC}, sp, ne_k;
                            pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                            par::HSPar = DEFAULT_HSPAR) where {TC}
    sp_t = (sp[1], sp[2], sp[3], sp[4], sp[5], sp[6])
    m_t  = (m[1], m[2], m[3], m[4], m[5])
    r5, r6, r7, r8, r9 = _metal_resid_tup(m_t, T, mcomp, sp_t, ne_k; pairs, coulomb, hs, par)
    ET = typeof(r5)
    return ET[r5, r6, r7, r8, r9]
end

# Innermost ForwardDiff tag (every other tag precedes it) of the 5x5 metal-field Jacobian
struct _MetalFieldTag end
ForwardDiff.:≺(::Type{T}, ::Type{_MetalFieldTag}) where {T} = true
ForwardDiff.:≺(::Type{_MetalFieldTag}, ::Type{T}) where {T} = false
ForwardDiff.:≺(::Type{_MetalFieldTag}, ::Type{_MetalFieldTag}) = false

struct _MetalLin5WS{V}
    A::Matrix{V}
    A_lu::Matrix{V}
    piv::Vector{Int}
    X::Matrix{V}
    _MetalLin5WS{V}() where {V} = new{V}(Matrix{V}(undef, 5, 5), Matrix{V}(undef, 5, 5), Vector{Int}(undef, 5), Matrix{V}(undef, 5, 8))
end

const _SLOT_METAL_LIN5 = [Dict{DataType,Any}() for _ in 1:TITAN_MAX_SLOTS]
@inline function _get_metal_lin5(::Type{V}) where {V}
    s = titan_slot()
    d = s > 0 ? (@inbounds _SLOT_METAL_LIN5[s]) :
        get!(() -> Dict{DataType,Any}(), task_local_storage(), :titan_metal_lin5)::Dict{DataType,Any}
    ws = get(d, V, nothing)
    if ws === nothing
        ws = _MetalLin5WS{V}()
        d[V] = ws
    end
    return ws::_MetalLin5WS{V}
end

@inline function _seed_mf5(m::NTuple{5,V}) where {V}
    z = zero(V); o = one(V)
    D5 = ForwardDiff.Dual{_MetalFieldTag,V,5}
    return (
        D5(m[1], ForwardDiff.Partials{5,V}((o, z, z, z, z))),
        D5(m[2], ForwardDiff.Partials{5,V}((z, o, z, z, z))),
        D5(m[3], ForwardDiff.Partials{5,V}((z, z, o, z, z))),
        D5(m[4], ForwardDiff.Partials{5,V}((z, z, z, o, z))),
        D5(m[5], ForwardDiff.Partials{5,V}((z, z, z, z, o))),
    )
end

@inline function _lu5_factor!(A::Matrix{V}, piv::Vector{Int}) where {V}
    @inbounds for j in 1:5
        ip = j
        amax = abs(Float64(pval(A[j, j])))
        for i in (j + 1):5
            a = abs(Float64(pval(A[i, j])))
            if a > amax
                amax = a; ip = i
            end
        end
        piv[j] = ip
        if ip != j
            for c in 1:5
                A[j, c], A[ip, c] = A[ip, c], A[j, c]
            end
        end
        d = A[j, j]
        pvd = Float64(pval(d))
        (pvd == 0.0 || !isfinite(pvd)) && return false
        inv_d = one(V) / d
        for i in (j + 1):5
            A[i, j] *= inv_d
        end
        for c in (j + 1):5
            ajc = A[j, c]
            for i in (j + 1):5
                A[i, c] -= A[i, j] * ajc
            end
        end
    end
    return true
end

@inline function _lu5_solve_cols!(X::Matrix{V}, A::Matrix{V}, piv::Vector{Int}, ncols::Int) where {V}
    @inbounds for col in 1:ncols
        for j in 1:5
            ip = piv[j]
            if ip != j
                X[j, col], X[ip, col] = X[ip, col], X[j, col]
            end
        end
        for j in 1:5
            xj = X[j, col]
            for i in (j + 1):5
                X[i, col] -= A[i, j] * xj
            end
        end
        for j in 5:-1:1
            s = X[j, col]
            for c in (j + 1):5
                s -= A[j, c] * X[c, col]
            end
            X[j, col] = s / A[j, j]
        end
    end
    return X
end

@inline _tup5_allfinite(t::NTuple{5,Float64}) =
    isfinite(t[1]) && isfinite(t[2]) && isfinite(t[3]) && isfinite(t[4]) && isfinite(t[5])
@inline _tup5_maxabs(t::NTuple{5,Float64}) =
    max(abs(t[1]), abs(t[2]), abs(t[3]), abs(t[4]), abs(t[5]))

function _metal_fields_start_tup(T::Float64, comp::GasComp{Float64}, sp::NTuple{6,Float64}, ne_k::Float64,
                                 pairs::Bool, coulomb::Bool, hs::Bool, par::HSPar)
    nH2, nH, _, nHe, nHep, _ = sp
    ln_ne_hh = ne_k > 0.0 ? log(ne_k) : -1.0e6
    function h(η::Float64)
        _, ln_ne_I = eval_metal_stages(comp, T, 0.0, η, 0.0, 0.0, 0.0)
        lne = ln_ne_I > -9.0e5 ? _lse2(ln_ne_hh, ln_ne_I) : ln_ne_hh
        return _mue_over_kT(lne, T, pairs, Float64) - η
    end
    lo = -3000.0; hi_b = 3000.0
    flo = h(lo); fhi = h(hi_b)
    while fhi > 0.0 && hi_b < 1.0e9
        hi_b *= 4.0; fhi = h(hi_b)
    end
    while flo < 0.0 && lo > -1.0e9
        lo *= 4.0; flo = h(lo)
    end
    η0 = lo; side = 0
    for _ in 1:200
        η0 = (lo * fhi - hi_b * flo) / (fhi - flo)
        f0 = h(η0)
        f0 == 0.0 && break
        if f0 > 0.0
            lo = η0; flo = f0
            side == 1 && (fhi *= 0.5)
            side = 1
        else
            hi_b = η0; fhi = f0
            side == -1 && (flo *= 0.5)
            side = -1
        end
        hi_b - lo < 1.0e-12 * max(1.0, abs(lo)) && break
    end
    hi0, _ = eval_metal_stages(comp, T, 0.0, η0, 0.0, 0.0, 0.0)
    ne0 = max(ne_k + hi0.ne_I, 0.0)
    nc0 = max(ne0 + nH + nH2 + nHe + nHep + hi0.n_I, 1.0e-300)
    m = (η0, 0.0, 0.0, 0.0, log(nc0))
    for _ in 1:4
        R = _metal_resid_tup(m, T, comp, sp, ne_k; pairs, coulomb, hs, par)
        _tup5_allfinite(R) || break
        m = (m[1] - R[1], m[2] - R[2], m[3] - R[3], m[4] - R[4], m[5])
    end
    return m
end

function _metal_fields_newton_tup(T::Float64, comp::GasComp{Float64}, sp::NTuple{6,Float64}, ne_k::Float64,
                                  m0::NTuple{5,Float64}, pairs::Bool, coulomb::Bool, hs::Bool, par::HSPar;
                                  max_iter::Int = 400)
    ws = _get_metal_lin5(Float64)
    A, A_lu, piv, X = ws.A, ws.A_lu, ws.piv, ws.X
    m = m0
    R = _metal_resid_tup(m, T, comp, sp, ne_k; pairs, coulomb, hs, par)
    _tup5_allfinite(R) || return m, false, Inf
    rn = _tup5_maxabs(R)
    rn == 0.0 && return m, true, 0.0
    Δt = rn < 1.0e-2 ? 1.0e14 : 1.0
    for it in 1:max_iter
        m_sc = max(1.0, _tup5_maxabs(m))
        (it > 1 && rn <= 1.0e-15) && return m, true, rn
        RD = _metal_resid_tup(_seed_mf5(m), T, comp, sp, ne_k; pairs, coulomb, hs, par)
        ok_j = true
        @inbounds for i in 1:5
            p = ForwardDiff.partials(RD[i])
            for j in 1:5
                v = p[j]
                isfinite(v) || (ok_j = false)
                A[i, j] = v
            end
        end
        ok_j || return m, false, rn
        while true
            inv_dt = Δt >= 1.0e13 ? 0.0 : (1.0 / Δt)
            @inbounds for j in 1:5, i in 1:5
                A_lu[i, j] = A[i, j] + (i == j ? inv_dt : 0.0)
            end
            if !_lu5_factor!(A_lu, piv)
                Δt = Δt > 1.0 ? 1.0 : (0.25 * Δt)
                Δt < 1.0e-12 && return m, false, rn
                continue
            end
            @inbounds for i in 1:5
                X[i, 1] = -R[i]
            end
            _lu5_solve_cols!(X, A_lu, piv, 1)
            dx_max = @inbounds max(abs(X[1, 1]), abs(X[2, 1]), abs(X[3, 1]), abs(X[4, 1]), abs(X[5, 1]))
            mt = @inbounds (m[1] + X[1, 1], m[2] + X[2, 1], m[3] + X[3, 1], m[4] + X[4, 1], m[5] + X[5, 1])
            Rt = _tup5_allfinite(mt) ? _metal_resid_tup(mt, T, comp, sp, ne_k; pairs, coulomb, hs, par) : (NaN, NaN, NaN, NaN, NaN)
            if !_tup5_allfinite(Rt)
                Δt = Δt > 1.0 ? 1.0 : (0.25 * Δt)
                Δt < 1.0e-12 && return m, false, rn
                continue
            end
            rnt = _tup5_maxabs(Rt)
            if Δt > 1.0 && rnt > max(rn, 1.0e-12 * m_sc)
                Δt = 1.0
                continue
            end
            if rnt <= rn || Δt <= 1.0
                Δt = min(max(Δt, 1.0) * rn / max(rnt, 1.0e-300), 1.0e14)
                m, R, rn = mt, Rt, rnt
            end
            if dx_max <= 1.0e-15 && rn <= 1.0e-12 * m_sc
                return m, true, rn
            end
            break
        end
    end
    return m, (rn <= 1.0e-10 * max(1.0, _tup5_maxabs(m))), rn
end

function _solve_metals_fixed_tup(mcomp::GasComp{Float64}, T::Float64, sp::NTuple{6,Float64}, ne_k::Float64;
                                 pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                                 par::HSPar = DEFAULT_HSPAR,
                                 m_warm::Union{Nothing,NTuple{5,Float64}} = nothing)
    if m_warm !== nothing && _tup5_allfinite(m_warm)
        mw, okw, rnw = _metal_fields_newton_tup(T, mcomp, sp, ne_k, m_warm, pairs, coulomb, hs, par; max_iter = 40)
        okw && return mw, true, rnw
    end
    m_s = _metal_fields_start_tup(T, mcomp, sp, ne_k, pairs, coulomb, hs, par)
    m, ok, rn = _metal_fields_newton_tup(T, mcomp, sp, ne_k, m_s, pairs, coulomb, hs, par)
    ok && return m, true, rn

    nH2, nH, nHp, nHe, nHep, nHepp = sp
    best_m = m; best_ok = false; best_f = Inf
    nHt = nH + 2.0 * nH2 + nHp
    nHet = nHe + nHep + nHepp
    ne_full = 0.0; nm_full = 0.0
    @inbounds for (md, _, n) in mcomp.metals
        ne_full += md.Z * n
        nm_full += n
    end
    ne_full += nHt + 2.0 * nHet
    nc_full = ne_full + nHt + nHet + nm_full
    for frac in (1.0, 0.5)
        base_m = _tup5_allfinite(m) ? m : m_s
        ms = (base_m[1], base_m[2], base_m[3], base_m[4], log(max(frac * nc_full, 1.0e-300)))
        for _ in 1:6
            R = _metal_resid_tup(ms, T, mcomp, sp, ne_k; pairs, coulomb, hs, par)
            _tup5_allfinite(R) || break
            ms = (ms[1] - R[1], ms[2] - R[2], ms[3] - R[3], ms[4] - R[4], ms[5])
        end
        mc, okc, _ = _metal_fields_newton_tup(T, mcomp, sp, ne_k, ms, pairs, coulomb, hs, par)
        if okc && _tup5_allfinite(mc)
            hi = eval_metal_stages(mcomp, T, exp(mc[5]), mc[1], mc[2], mc[3], mc[4])[1]
            f = f_total(T, nH2, nH, nHp, nHe, nHep, nHepp; hi, pairs, coulomb, hs, par)
            if !best_ok || f < best_f
                best_m = mc; best_ok = true; best_f = f
            end
        end
    end
    for (md, mg, n) in mcomp.metals
        cj = GasComp{Float64}(0.0, 0.0, 0.0, false, false, true, _single_metal_list(md, mg, n))
        m1_s = _metal_fields_start_tup(T, cj, sp, ne_k, pairs, coulomb, hs, par)
        m1, ok1, _ = _metal_fields_newton_tup(T, cj, sp, ne_k, m1_s, pairs, coulomb, hs, par)
        ok1 || continue
        mc, okc, _ = _metal_fields_newton_tup(T, mcomp, sp, ne_k, m1, pairs, coulomb, hs, par)
        if okc && _tup5_allfinite(mc)
            hi = eval_metal_stages(mcomp, T, exp(mc[5]), mc[1], mc[2], mc[3], mc[4])[1]
            f = f_total(T, nH2, nH, nHp, nHe, nHep, nHepp; hi, pairs, coulomb, hs, par)
            if !best_ok || f < best_f
                best_m = mc; best_ok = true; best_f = f
            end
        end
    end
    rn_b = _tup5_maxabs(_metal_resid_tup(best_m, T, mcomp, sp, ne_k; pairs, coulomb, hs, par))
    return best_m, best_ok, rn_b
end

"""Fixed-H/He metal fields (Float64): returns `(Vector{Float64}, ok, rnorm)` for legacy callers."""
function _solve_metals_fixed(mcomp::GasComp{Float64}, T::Float64, sp::NTuple{6,Float64}, ne_k::Float64;
                             pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                             par::HSPar = DEFAULT_HSPAR)
    mt, ok, rn = _solve_metals_fixed_tup(mcomp, T, sp, ne_k; pairs, coulomb, hs, par)
    return Float64[mt[1], mt[2], mt[3], mt[4], mt[5]], ok, rn
end

"""
    metal_ions_fixed_hhe(ρ, T, nH2, nH, nHp, nHe, nHep, nHepp, ne_k, mcomp; pairs, coulomb, hs, par) -> HeavyIons

Multi-stage metal moments (`HeavyIons`: `n_I, n_I_ion, ne_I, S53_I, v_ub_I, f_id_I, e_ion_I`) of the metals in
`mcomp` (`metal_comp_from_nuc` / `metal_comp_from_z`) in equilibrium at temperature `T` and the GIVEN H/He
populations `(nH2 … nHepp)` with kinetic electron density `ne_k`; the metals' own electrons and the Coulomb /
excitation-volume shifts are solved self-consistently by the same metal-field residual as the LTE EOS. The
returned moments plug directly into `eos_nonlte_dens(…; hi)`.

`ForwardDiff.Dual`-generic in every argument, at any nesting depth, through the exact Implicit Function Theorem lift
of the 5 metal fields (`_metal_fields_lift`, applied one Dual layer at a time; exact zero-partial fast path). Throws `EOSConvergenceError` when the
metal block does not converge (a step rejection).
"""
# Task-local exact-bit memo for `metal_ions_fixed_hhe` (eliminates redundant Float64 nonlinear solves and
# 1st-order Dual{8} lifts across the 4-5 outer chunks of `lresp_hessian` and color passes of `assemble_band!`).
struct _MetalBatchOuterTag end
struct _MetalBatchInnerTag end
ForwardDiff.:≺(::Type{_MetalBatchOuterTag}, ::Type{_MetalBatchInnerTag}) = true
ForwardDiff.:≺(::Type{_MetalBatchInnerTag}, ::Type{_MetalBatchOuterTag}) = false
ForwardDiff.:≺(::Type{_MetalBatchOuterTag}, ::Type{_MetalBatchOuterTag}) = false
ForwardDiff.:≺(::Type{_MetalBatchInnerTag}, ::Type{_MetalBatchInnerTag}) = false

const _MetalBatchDual1   = ForwardDiff.Dual{_MetalBatchOuterTag,Float64,1}
const _MetalBatchDual8   = ForwardDiff.Dual{_MetalBatchOuterTag,Float64,8}
const _MetalNestedDual14 = ForwardDiff.Dual{_MetalBatchInnerTag,_MetalBatchDual1,4}

mutable struct _MetalTypedSlot{S}
    valid::Bool
    T::S
    sp::NTuple{6,S}
    ne::S
    nm::Int
    n_S::Vector{S}
    flags::Tuple{Bool,Bool,Bool,HSPar}
    m_tup::NTuple{5,S}
    hi::HeavyIons{S}
    lu_valid::Bool
    lu_A::Matrix{S}
    lu_piv::Vector{Int}
end
function _MetalTypedSlot{S}() where {S}
    z = zero(S)
    _MetalTypedSlot{S}(
        false, z, (z, z, z, z, z, z), z, 0,
        Vector{S}(undef, _MAX_COMP_METALS), (true, true, true, DEFAULT_HSPAR),
        (z, z, z, z, z), empty_heavy_ions(S),
        false, Matrix{S}(undef, 5, 5), Vector{Int}(undef, 5)
    )
end

const _METAL_PRIMAL_CACHE_N = 256   # power of 2: holds all 100+ zones simultaneously without eviction
const _METAL_WARM_BUCKETS   = 64

mutable struct _MetalPrimalSlot
    valid::Bool
    Tf::Float64
    spf::NTuple{6,Float64}
    nekf::Float64
    flags::Tuple{Bool,Bool,Bool,HSPar}
    nm::Int
    z_ids::NTuple{16,UInt8}
    n_vals::NTuple{16,Float64}
    m_tup::NTuple{5,Float64}
    hi_f::HeavyIons{Float64}
    lu_valid::Bool
    lu_A::Matrix{Float64}
    lu_piv::Vector{Int}
end
_MetalPrimalSlot() = _MetalPrimalSlot(
    false, NaN, (0.0, 0.0, 0.0, 0.0, 0.0, 0.0), NaN,
    (true, true, true, DEFAULT_HSPAR), 0,
    ntuple(_ -> UInt8(0), Val(16)), ntuple(_ -> 0.0, Val(16)),
    (0.0, 0.0, 0.0, 0.0, 0.0), empty_heavy_ions(Float64),
    false, Matrix{Float64}(undef, 5, 5), Vector{Int}(undef, 5)
)

mutable struct _MetalFixedMemo
    primal_slots::Vector{_MetalPrimalSlot}
    warm_valid::Vector{Bool}
    warm_m::Vector{NTuple{5,Float64}}
    cur_slot::Int
    P7_buf::Matrix{Float64}
    P_out::Matrix{Float64}
    P_in::Matrix{Float64}
    P_mix::Array{Float64,3}
    act_buf1::Vector{Int}
    act_buf2::Vector{Int}
    d1_slots::Dict{DataType,Any}
    do_slots::Dict{DataType,Any}
end
_MetalFixedMemo() = _MetalFixedMemo(
    [_MetalPrimalSlot() for _ in 1:_METAL_PRIMAL_CACHE_N],
    fill(false, _METAL_WARM_BUCKETS),
    fill((0.0, 0.0, 0.0, 0.0, 0.0), _METAL_WARM_BUCKETS),
    1,
    zeros(Float64, 7, 64),
    zeros(Float64, 7, 16),
    zeros(Float64, 7, 32),
    zeros(Float64, 7, 16, 32),
    Vector{Int}(undef, 64),
    Vector{Int}(undef, 64),
    Dict{DataType,Any}(), Dict{DataType,Any}()
)

@inline function _get_metal_slot(d::Dict{DataType,Any}, ::Type{S}) where {S}
    sl = get(d, S, nothing)
    if sl === nothing
        sl = _MetalTypedSlot{S}()
        d[S] = sl
    end
    return sl::_MetalTypedSlot{S}
end

const _SLOT_METAL_MEMO = [_MetalFixedMemo() for _ in 1:TITAN_MAX_SLOTS]

@inline function _get_metal_memo()
    s = titan_slot()
    s > 0 && return @inbounds _SLOT_METAL_MEMO[s]
    tls = task_local_storage()
    m = get(tls, :titan_metal_fixed_memo, nothing)
    if m === nothing
        m = _MetalFixedMemo()
        tls[:titan_metal_fixed_memo] = m
    end
    return m::_MetalFixedMemo
end

@inline function _metal_primal_idx(Tf::Float64, spf::NTuple{6,Float64}, nekf::Float64, n1::Float64)::Int
    h = reinterpret(UInt64, Tf)
    h = (h * 0x9e3779b97f4a7c15) ⊻ reinterpret(UInt64, nekf)
    h = (h * 0x9e3779b97f4a7c15) ⊻ reinterpret(UInt64, spf[2] + spf[3])
    h = (h * 0x9e3779b97f4a7c15) ⊻ reinterpret(UInt64, n1)
    return Int(((h >> 32) ⊻ h) & UInt64(_METAL_PRIMAL_CACHE_N - 1)) + 1
end

@inline function _metal_warm_bucket(Tf::Float64, nekf::Float64, n1::Float64)::Int
    bT = clamp(floor(Int, (log10(max(Tf, 1.0)) - 1.5) * 1.2), 0, 7)
    bN = clamp(floor(Int, (log10(max(nekf + n1, 1.0e-20)) + 15.0) * 0.22), 0, 7)
    return bT * 8 + bN + 1
end

# ------------------------------------------------------------------------------
# Fast 3D `C¹` Catmull-Rom Cubic-Hermite table for `HeavyIons` (`mode == :spline`):
# Tabulates normalized equilibrium stage moments over `(log10 T, log10(ne_k + 1e-6), log10 n_I)`
# in `< 1 MiB` (built lazily once), scaling by exact composition `(n_I, Σ Z_s n_s, Σ Z_s^{5/3} n_s)`
# and exact analytical translational free energy `f_trans`. Zero heap allocations, smooth `C¹` Duals.
# ------------------------------------------------------------------------------
const _MSPL_NT   = 33; const _MSPL_T0  = 1.5;   const _MSPL_DT  = 6.5  / (_MSPL_NT - 1)
const _MSPL_NNE  = 29; const _MSPL_NE0 = -6.0;  const _MSPL_DNE = 28.0 / (_MSPL_NNE - 1)
const _MSPL_NNI  = 18; const _MSPL_NI0 = -14.0; const _MSPL_DNI = 34.0 / (_MSPL_NNI - 1)

struct _SolarMetalSpline
    zmax_ref::Float64
    z53_ref::Float64
    grid::Array{Float64,4}   # (6, _MSPL_NT, _MSPL_NNE, _MSPL_NNI)
end

const _METAL_SPLINE_LOCK = Threads.SpinLock()
const _DEFAULT_METAL_SPLINE = Ref{Union{Nothing,_SolarMetalSpline}}(nothing)

function _build_solar_metal_spline()
    w_num = (CNO_FRACS[1] / CNO_M[1], CNO_FRACS[2] / CNO_M[2], CNO_FRACS[3] / CNO_M[3])
    w_sum = w_num[1] + w_num[2] + w_num[3]
    wf    = (w_num[1] / w_sum, w_num[2] / w_sum, w_num[3] / w_sum)
    zmax_ref = 6.0 * wf[1] + 7.0 * wf[2] + 8.0 * wf[3]
    z53_ref  = (6.0^(5.0 / 3.0)) * wf[1] + (7.0^(5.0 / 3.0)) * wf[2] + (8.0^(5.0 / 3.0)) * wf[3]
    grid = Array{Float64,4}(undef, 6, _MSPL_NT, _MSPL_NNE, _MSPL_NNI)
    ids  = UInt8[_CNO_IDS[1], _CNO_IDS[2], _CNO_IDS[3]]
    ms   = Float64[CNO_M[1], CNO_M[2], CNO_M[3]]
    ns   = zeros(Float64, 3)

    for k in 1:_MSPL_NNI
        nI = exp10(_MSPL_NI0 + (k - 1) * _MSPL_DNI)
        ns[1] = nI * wf[1]; ns[2] = nI * wf[2]; ns[3] = nI * wf[3]
        mc = GasComp{Float64}(0.0, 0.0, 0.0, false, false, true, MetalList{Float64}(3, ids, ms, ns))
        m_prev = nothing
        for j in 1:_MSPL_NNE
            ne_g = max(exp10(_MSPL_NE0 + (j - 1) * _MSPL_DNE) - 1.0e-6, 0.0)
            sp_g = (0.0, 0.0, ne_g, 0.0, 0.0, 0.0)
            m_prev = nothing
            for i in 1:_MSPL_NT
                Tg = exp10(_MSPL_T0 + (i - 1) * _MSPL_DT)
                mt, ok, _ = _solve_metals_fixed_tup(mc, Tg, sp_g, ne_g; m_warm = m_prev)
                if ok
                    m_prev = mt
                    hi = eval_metal_stages(mc, Tg, exp(mt[5]), mt[1], mt[2], mt[3], mt[4])[1]
                else
                    hi = eval_metal_stages(mc, Tg, max(ne_g + nI, 1.0e-30), 0.0, 0.0, 0.0, 0.0)[1]
                end
                kT = K_BOLTZ * Tg
                f_tr = 0.0
                for s_i in 1:3
                    f_tr += ns[s_i] * kT * (log(ns[s_i] * _lam3(ms[s_i], Tg)) - 1.0)
                end
                @inbounds begin
                    grid[1, i, j, k] = clamp(hi.n_I_ion / nI, 0.0, 1.0)
                    grid[2, i, j, k] = clamp(hi.ne_I / (nI * zmax_ref), 0.0, 1.0)
                    grid[3, i, j, k] = clamp(hi.S53_I / (nI * z53_ref), 0.0, 1.0)
                    grid[4, i, j, k] = max(hi.v_ub_I / nI, 0.0)
                    grid[5, i, j, k] = max(hi.e_ion_I / nI, 0.0)
                    grid[6, i, j, k] = (hi.f_id_I - f_tr) / (nI * kT)
                end
            end
        end
    end
    return _SolarMetalSpline(zmax_ref, z53_ref, grid)
end

@inline function _get_solar_metal_spline()
    sp = _DEFAULT_METAL_SPLINE[]
    sp !== nothing && return sp
    lock(_METAL_SPLINE_LOCK)
    try
        sp2 = _DEFAULT_METAL_SPLINE[]
        sp2 !== nothing && return sp2
        built = _build_solar_metal_spline()
        _DEFAULT_METAL_SPLINE[] = built
        return built
    finally
        unlock(_METAL_SPLINE_LOCK)
    end
end

@inline function _catmull_weights(u::S, n_knots::Int) where {S}
    uf = Float64(pval(u))
    if uf <= 0.0
        z = zero(S); o = one(S)
        return (1, 1, 2, 2, o, z, z, z)
    elseif uf >= Float64(n_knots - 1)
        z = zero(S); o = one(S)
        return (n_knots - 1, n_knots - 1, n_knots, n_knots, z, z, o, z)
    end
    i1 = clamp(floor(Int, uf) + 1, 1, n_knots - 1)
    i2 = i1 + 1
    i0 = max(i1 - 1, 1)
    i3 = min(i2 + 1, n_knots)
    t  = u - Float64(i1 - 1)
    t2 = t * t
    t3 = t2 * t
    # Catmull-Rom basis: p(t) = w0*y[i0] + w1*y[i1] + w2*y[i2] + w3*y[i3]
    # with endpoint slope 1-sided when i0==i1 or i3==i2 handled seamlessly by clamped index!
    s0 = i0 == i1 ? 1.0 : 0.5
    s1 = i3 == i2 ? 1.0 : 0.5
    h00 = 2.0 * t3 - 3.0 * t2 + 1.0
    h10 = t3 - 2.0 * t2 + t
    h01 = -2.0 * t3 + 3.0 * t2
    h11 = t3 - t2
    w0 = -s0 * h10
    w1 = h00 + (s0 - 1.0) * h10 - s1 * h11
    w2 = h01 + (1.0 - s0) * h10 + (1.0 - s1) * h11
    w3 = s1 * h11
    # Note: standard interior s0=s1=0.5 gives w0 = -0.5*h10, w1 = h00 - 0.5*h11, w2 = h01 + 0.5*h10, w3 = 0.5*h11
    if i0 < i1 && i3 > i2
        w0 = -0.5 * h10
        w1 = h00 - 0.5 * h11
        w2 = h01 + 0.5 * h10
        w3 = 0.5 * h11
    elseif i0 == i1 && i3 > i2
        w0 = zero(S)
        w1 = h00 - h10 - 0.5 * h11
        w2 = h01 + h10
        w3 = 0.5 * h11
    elseif i0 < i1 && i3 == i2
        w0 = -0.5 * h10
        w1 = h00 - h11
        w2 = h01 + 0.5 * h10 + h11
        w3 = zero(S)
    end
    return (i0, i1, i2, i3, w0, w1, w2, w3)
end

function _eval_metal_spline(::Type{S}, T, ne_k, mcomp::GasComp{TC}) where {S,TC}
    !(isfinite(Float64(pval(T))) && Float64(pval(T)) > 0.0) &&
        throw(EOSConvergenceError(0.0, Float64(pval(T)), NaN, "metal_ions_fixed_hhe(:spline)"))
    tab = _get_solar_metal_spline()
    TS  = convert(S, T)
    neS = convert(S, ne_k)
    n_I = zero(S); zmax_tot = zero(S); z53_tot = zero(S); f_tr = zero(S)
    kT  = K_BOLTZ * TS
    @inbounds for (md, mass_g, n_raw) in mcomp.metals
        pval(n_raw) <= 0.0 && continue
        n_s = convert(S, n_raw)
        n_I      += n_s
        zmax_tot += Float64(md.Z) * n_s
        z53_tot  += md.k53[md.Z + 1] * n_s
        if pval(n_s) > 1.0e-100
            f_tr += n_s * kT * (_safe_log_pos(n_s) + log(_lam3(mass_g, TS)) - 1.0)
        end
    end
    pval(n_I) <= 0.0 && return empty_heavy_ions(S)

    ne_eff = pval(neS) > 0.0 ? (neS + 1.0e-6) : convert(S, 1.0e-6)
    uT  = (log10(TS)     - _MSPL_T0)  / _MSPL_DT
    uNe = (log10(ne_eff) - _MSPL_NE0) / _MSPL_DNE
    uNi = ((0.0 < Float64(pval(n_I)) < 1.0e-100 ? _safe_log_pos(n_I) / log(10.0) : log10(n_I)) - _MSPL_NI0) / _MSPL_DNI

    i0, i1, i2, i3, wx0, wx1, wx2, wx3 = _catmull_weights(uT,  _MSPL_NT)
    j0, j1, j2, j3, wy0, wy1, wy2, wy3 = _catmull_weights(uNe, _MSPL_NNE)
    k0, k1, k2, k3, wz0, wz1, wz2, wz3 = _catmull_weights(uNi, _MSPL_NNI)

    ix = (i0, i1, i2, i3); wx = (wx0, wx1, wx2, wx3)
    jy = (j0, j1, j2, j3); wy = (wy0, wy1, wy2, wy3)
    kz = (k0, k1, k2, k3); wz = (wz0, wz1, wz2, wz3)

    g = tab.grid
    v1 = zero(S); v2 = zero(S); v3 = zero(S); v4 = zero(S); v5 = zero(S); v6 = zero(S)
    @inbounds for c in 1:4
        wzc = wz[c]
        _outer_const(wzc) && Float64(pval(wzc)) == 0.0 && continue
        kc = kz[c]
        for b in 1:4
            wyz = wy[b] * wzc
            _outer_const(wyz) && Float64(pval(wyz)) == 0.0 && continue
            jb = jy[b]
            for a in 1:4
                w = wx[a] * wyz
                ia = ix[a]
                v1 += w * g[1, ia, jb, kc]
                v2 += w * g[2, ia, jb, kc]
                v3 += w * g[3, ia, jb, kc]
                v4 += w * g[4, ia, jb, kc]
                v5 += w * g[5, ia, jb, kc]
                v6 += w * g[6, ia, jb, kc]
            end
        end
    end
    zS = zero(S); oS = one(S)
    c01(x) = pval(x) < 0.0 ? zS : (pval(x) > 1.0 ? oS : x)
    nn(x)  = pval(x) < 0.0 ? zS : x
    return HeavyIons{S}(true,
                        n_I,
                        n_I * c01(v1),
                        zmax_tot * c01(v2),
                        z53_tot  * c01(v3),
                        n_I * nn(v4),
                        f_tr + n_I * kT * v6,
                        n_I * nn(v5))
end

@inline _outer_const(x::Real) = isfinite(x)
@inline _outer_const(x::ForwardDiff.Dual) =
    _allfinite(ForwardDiff.value(x)) && !any(p -> _anynz(p) || !_allfinite(p), ForwardDiff.partials(x).values)

# Nested-Dual value-layer constant check: for `Dual{TagInner, V, C}` with `V = Dual{TagOuter, V0, W}`
# (as in `LinearResponse` where `_LRTagOuter ≺ _LRTagInner`), the outer-chunk partials live inside `V`.
@inline _val_const(::Any) = false
@inline function _val_const(x::ForwardDiff.Dual{Tag,V,C}) where {Tag,V<:ForwardDiff.Dual,C}
    _outer_const(ForwardDiff.value(x)) || return false
    ps = ForwardDiff.partials(x).values
    @inbounds for c in 1:C
        _outer_const(ps[c]) || return false
    end
    return true
end
@inline function _strip_val_layer(x::ForwardDiff.Dual{Tag,V,C}) where {Tag,V<:ForwardDiff.Dual,C}
    V0 = ForwardDiff.valtype(V)
    ps = ForwardDiff.partials(x).values
    return ForwardDiff.Dual{Tag,V0,C}(ForwardDiff.value(ForwardDiff.value(x)),
                                      ForwardDiff.Partials{C,V0}(ntuple(c -> @inbounds(ForwardDiff.value(ps[c])), Val(C))))
end
@inline function _embed_val_layer(::Type{ForwardDiff.Dual{Tag,V,C}},
                                  y::ForwardDiff.Dual{Tag,V0,C}) where {Tag,V<:ForwardDiff.Dual,C,V0}
    py = ForwardDiff.partials(y).values
    return ForwardDiff.Dual{Tag,V,C}(_lift_zero_outer(V, ForwardDiff.value(y)),
                                     ForwardDiff.Partials{C,V}(ntuple(c -> _lift_zero_outer(V, @inbounds(py[c])), Val(C))))
end
@inline function _embed_hi_val_layer(::Type{S}, hi::HeavyIons) where {S<:ForwardDiff.Dual}
    !hi.active && return empty_heavy_ions(S)
    return HeavyIons{S}(true,
                        _embed_val_layer(S, hi.n_I),
                        _embed_val_layer(S, hi.n_I_ion),
                        _embed_val_layer(S, hi.ne_I),
                        _embed_val_layer(S, hi.S53_I),
                        _embed_val_layer(S, hi.v_ub_I),
                        _embed_val_layer(S, hi.f_id_I),
                        _embed_val_layer(S, hi.e_ion_I))
end
@inline function _metals_val_const(::Type{S}, mc::GasComp) where {S<:ForwardDiff.Dual}
    @inbounds for (_, _, n) in mc.metals
        _val_const(convert(S, n)) || return false
    end
    return true
end
@inline function _gc_strip_val_layer(::Type{S}, mc::GasComp) where {Tag,V<:ForwardDiff.Dual,C,S<:ForwardDiff.Dual{Tag,V,C}}
    V0 = ForwardDiff.valtype(V)
    S1 = ForwardDiff.Dual{Tag,V0,C}
    mv = _map_metals(S1, n -> _strip_val_layer(convert(S, n)), mc.metals)
    return GasComp{S1}(_strip_val_layer(convert(S, mc.nH_tot)),
                       _strip_val_layer(convert(S, mc.nHe_tot)),
                       _strip_val_layer(convert(S, mc.n_n)),
                       mc.has_H, mc.has_He, mc.has_metals, mv)
end

@inline function _lift_zero_outer(::Type{ForwardDiff.Dual{Tag,V,C}}, x::V) where {Tag,V,C}
    zp = ForwardDiff.Partials{C,V}(ntuple(_ -> zero(V), Val(C)))
    return ForwardDiff.Dual{Tag,V,C}(x, zp)
end

@inline function _lift_hi_zero_outer(::Type{S}, hi::HeavyIons{V}) where {Tag,V,C,S<:ForwardDiff.Dual{Tag,V,C}}
    return HeavyIons{S}(hi.active,
                        _lift_zero_outer(S, hi.n_I),
                        _lift_zero_outer(S, hi.n_I_ion),
                        _lift_zero_outer(S, hi.ne_I),
                        _lift_zero_outer(S, hi.S53_I),
                        _lift_zero_outer(S, hi.v_ub_I),
                        _lift_zero_outer(S, hi.f_id_I),
                        _lift_zero_outer(S, hi.e_ion_I))
end

@inline function _metals_outer_const(::Type{S}, mc::GasComp) where {S}
    @inbounds for (_, _, n) in mc.metals
        _outer_const(convert(S, n)) || return false
    end
    return true
end

function metal_ions_fixed_hhe(ρ, T, nH2, nH, nHp, nHe, nHep, nHepp, ne_k, mcomp::GasComp{TC};
                              pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                              par::HSPar = DEFAULT_HSPAR,
                              mode::Symbol = :exact) where {TC}
    S = promote_type(typeof(ρ), typeof(T), typeof(nH2), typeof(nH), typeof(nHp), typeof(nHe), typeof(nHep),
                     typeof(nHepp), typeof(ne_k), TC, Float64)
    !mcomp.has_metals && return empty_heavy_ions(S)
    if mode === :spline
        return _eval_metal_spline(S, T, ne_k, mcomp)
    end
    Tf  = Float64(pval(T))
    spf = (Float64(pval(nH2)), Float64(pval(nH)), Float64(pval(nHp)), Float64(pval(nHe)),
           Float64(pval(nHep)), Float64(pval(nHepp)))
    nekf = Float64(pval(ne_k))
    ml   = mcomp.metals
    nm   = ml.len
    n1_f = nm > 0 ? Float64(pval(@inbounds(ml.ns[1]))) : 0.0
    memo = _get_metal_memo()
    fl   = (pairs, coulomb, hs, par)

    pidx  = _metal_primal_idx(Tf, spf, nekf, n1_f)
    pslot = @inbounds memo.primal_slots[pidx]
    f64_hit = pslot.valid && pslot.Tf === Tf && pslot.spf === spf && pslot.nekf === nekf &&
              pslot.flags == fl && pslot.nm == nm
    if f64_hit
        @inbounds for i in 1:nm
            if pslot.z_ids[i] != ml.ids[i] || pslot.n_vals[i] !== Float64(pval(ml.ns[i]))
                f64_hit = false
                break
            end
        end
    end
    if f64_hit
        m_tup = pslot.m_tup
        ok    = true
        rn    = 0.0
    else
        mcomp_f = GasComp{Float64}(0.0, 0.0, 0.0, false, false, true,
                                   _map_metals(Float64, n -> Float64(pval(n)), ml))
        m_tup, ok, rn = _solve_metals_fixed_tup(mcomp_f, Tf, spf, nekf; pairs, coulomb, hs, par, m_warm = nothing)
        if ok
            hi_f = eval_metal_stages(mcomp_f, Tf, exp(m_tup[5]), m_tup[1], m_tup[2], m_tup[3], m_tup[4])[1]
            pslot.Tf    = Tf; pslot.spf = spf; pslot.nekf = nekf; pslot.flags = fl; pslot.nm = nm
            pslot.z_ids = ntuple(i -> i <= nm ? @inbounds(ml.ids[i]) : UInt8(0), Val(16))
            pslot.n_vals = ntuple(i -> i <= nm ? Float64(pval(@inbounds(ml.ns[i]))) : 0.0, Val(16))
            pslot.m_tup = m_tup; pslot.hi_f = hi_f; pslot.lu_valid = false; pslot.valid = true
        end
    end
    ok || throw(EOSConvergenceError(Float64(pval(ρ)), Tf, rn, "metal_ions_fixed_hhe"))
    memo.cur_slot = pidx
    if !(S <: ForwardDiff.Dual)
        return pslot.hi_f
    end

    T_S  = convert(S, T)
    sp_S = (convert(S, nH2), convert(S, nH), convert(S, nHp), convert(S, nHe), convert(S, nHep), convert(S, nHepp))
    ne_S = convert(S, ne_k)

    if _outer_const(T_S) && all(_outer_const, sp_S) && _outer_const(ne_S) && _metals_outer_const(S, mcomp)
        V = ForwardDiff.valtype(S)
        if V === Float64
            return _lift_hi_zero_outer(S, pslot.hi_f)
        else
            mc_S = mcomp isa GasComp{S} ? mcomp : _gc_convert(S, mcomp)
            mc_V = _gc_value(V, mc_S)
            hi_V = metal_ions_fixed_hhe(ForwardDiff.value(convert(S, ρ)), ForwardDiff.value(T_S),
                                        map(ForwardDiff.value, sp_S)..., ForwardDiff.value(ne_S), mc_V;
                                        pairs, coulomb, hs, par, mode)
            return _lift_hi_zero_outer(S, hi_V)
        end
    end
    return _metal_ions_lift(S, memo, pslot, fl, m_tup, Tf, spf, nekf, ρ, T_S, sp_S, ne_S, mcomp, pairs, coulomb, hs, par)
end

@inline _nz_or_nan(x::Float64) = (x != 0.0) || !isfinite(x)

function _metal_ions_lift(::Type{S}, memo::_MetalFixedMemo, pslot::_MetalPrimalSlot, fl::Tuple{Bool,Bool,Bool,HSPar},
                          m_tup::NTuple{5,Float64}, Tf::Float64, spf::NTuple{6,Float64}, nekf::Float64,
                          ρ, T_S::S, sp_S::NTuple{6,S}, ne_S::S, mcomp::GasComp{TC},
                          pairs::Bool, coulomb::Bool, hs::Bool, par::HSPar) where {Tag,C,S<:ForwardDiff.Dual{Tag,Float64,C},TC}
    mc_S = mcomp isa GasComp{S} ? mcomp : _gc_convert(S, mcomp)
    nm   = mc_S.metals.len
    if C <= 8
        sl1 = _get_metal_slot(memo.d1_slots, S)
        if sl1.valid && sl1.T === T_S && sl1.sp === sp_S && sl1.ne === ne_S && sl1.flags == fl && sl1.nm == nm
            hit_n = true
            @inbounds for i in 1:nm
                if sl1.n_S[i] !== mc_S.metals.ns[i]
                    hit_n = false; break
                end
            end
            hit_n && return sl1.hi
        end
        hi_D = _metal_ions_fixed_batch1_or_8(S, memo, pslot, m_tup, Tf, spf, nekf, T_S, sp_S, ne_S, mc_S, pairs, coulomb, hs, par)
        @inbounds for i in 1:nm
            sl1.n_S[i] = mc_S.metals.ns[i]
        end
        sl1.nm = nm; sl1.T = T_S; sl1.sp = sp_S; sl1.ne = ne_S; sl1.flags = fl
        sl1.hi = hi_D; sl1.valid = true
        return hi_D
    end
    return _metal_ions_fixed_batch1_or_8(S, memo, pslot, m_tup, Tf, spf, nekf, T_S, sp_S, ne_S, mc_S, pairs, coulomb, hs, par)
end

function _metal_ions_fixed_batch1_or_8(::Type{S}, memo::_MetalFixedMemo, pslot::_MetalPrimalSlot,
                                       m_tup::NTuple{5,Float64}, Tf::Float64, spf::NTuple{6,Float64}, nekf::Float64,
                                       T_S::S, sp_S::NTuple{6,S}, ne_S::S, mc_S::GasComp{S},
                                       pairs::Bool, coulomb::Bool, hs::Bool, par::HSPar) where {Tag,C,S<:ForwardDiff.Dual{Tag,Float64,C}}
    act_buf = memo.act_buf1
    nact = 0
    @inbounds for c in 1:C
        ac = _nz_or_nan(ForwardDiff.partials(T_S)[c]) || _nz_or_nan(ForwardDiff.partials(ne_S)[c]) ||
             _nz_or_nan(ForwardDiff.partials(sp_S[1])[c]) || _nz_or_nan(ForwardDiff.partials(sp_S[2])[c]) ||
             _nz_or_nan(ForwardDiff.partials(sp_S[3])[c]) || _nz_or_nan(ForwardDiff.partials(sp_S[4])[c]) ||
             _nz_or_nan(ForwardDiff.partials(sp_S[5])[c]) || _nz_or_nan(ForwardDiff.partials(sp_S[6])[c])
        if !ac
            for i in 1:mc_S.metals.len
                if _nz_or_nan(ForwardDiff.partials(mc_S.metals.ns[i])[c])
                    ac = true; break
                end
            end
        end
        if ac
            nact += 1
            act_buf[nact] = c
        end
    end
    hi0 = pslot.hi_f
    nact == 0 && return _lift_hi_zero_outer(S, hi0)
    kw = (; pairs, coulomb, hs, par)
    if nact == 1
        c1 = @inbounds act_buf[1]
        p1(x::S) = ForwardDiff.Partials{1,Float64}((@inbounds(ForwardDiff.partials(x)[c1]),))
        T1  = _MetalBatchDual1(Tf, p1(T_S))
        sp1 = (_MetalBatchDual1(spf[1], p1(sp_S[1])), _MetalBatchDual1(spf[2], p1(sp_S[2])),
               _MetalBatchDual1(spf[3], p1(sp_S[3])), _MetalBatchDual1(spf[4], p1(sp_S[4])),
               _MetalBatchDual1(spf[5], p1(sp_S[5])), _MetalBatchDual1(spf[6], p1(sp_S[6])))
        ne1 = _MetalBatchDual1(nekf, p1(ne_S))
        mv1 = _map_metals(_MetalBatchDual1, nS -> _MetalBatchDual1(ForwardDiff.value(nS), p1(nS)), mc_S.metals)
        mc1 = GasComp{_MetalBatchDual1}(zero(_MetalBatchDual1), zero(_MetalBatchDual1), zero(_MetalBatchDual1),
                                        false, false, true, mv1)
        m1  = _metal_fields_lift_tup(m_tup, T1, sp1, ne1, mc1, kw; pslot)
        hi1 = eval_metal_stages(mc1, T1, exp(m1[5]), m1[1], m1[2], m1[3], m1[4])[1]
        mk1(v0::Float64, d1::Float64) = S(v0, ForwardDiff.Partials{C,Float64}(ntuple(c -> c == c1 ? d1 : 0.0, Val(C))))
        return HeavyIons{S}(hi0.active,
                            mk1(hi0.n_I,     ForwardDiff.partials(hi1.n_I)[1]),
                            mk1(hi0.n_I_ion, ForwardDiff.partials(hi1.n_I_ion)[1]),
                            mk1(hi0.ne_I,    ForwardDiff.partials(hi1.ne_I)[1]),
                            mk1(hi0.S53_I,   ForwardDiff.partials(hi1.S53_I)[1]),
                            mk1(hi0.v_ub_I,  ForwardDiff.partials(hi1.v_ub_I)[1]),
                            mk1(hi0.f_id_I,  ForwardDiff.partials(hi1.f_id_I)[1]),
                            mk1(hi0.e_ion_I, ForwardDiff.partials(hi1.e_ion_I)[1]))
    end
    P7 = size(memo.P7_buf, 2) >= C ? memo.P7_buf : zeros(Float64, 7, C)
    @inbounds for c in 1:C, r in 1:7
        P7[r, c] = 0.0
    end
    @inbounds for k0 in 1:8:nact
        nb = min(8, nact - k0 + 1)
        pk(x::S) = ForwardDiff.Partials{8,Float64}(ntuple(j -> j <= nb ? ForwardDiff.partials(x)[act_buf[k0 + j - 1]] : 0.0, Val(8)))
        T8  = _MetalBatchDual8(Tf, pk(T_S))
        sp8 = (_MetalBatchDual8(spf[1], pk(sp_S[1])), _MetalBatchDual8(spf[2], pk(sp_S[2])),
               _MetalBatchDual8(spf[3], pk(sp_S[3])), _MetalBatchDual8(spf[4], pk(sp_S[4])),
               _MetalBatchDual8(spf[5], pk(sp_S[5])), _MetalBatchDual8(spf[6], pk(sp_S[6])))
        ne8 = _MetalBatchDual8(nekf, pk(ne_S))
        mv8 = _map_metals(_MetalBatchDual8, nS -> _MetalBatchDual8(ForwardDiff.value(nS), pk(nS)), mc_S.metals)
        mc8 = GasComp{_MetalBatchDual8}(zero(_MetalBatchDual8), zero(_MetalBatchDual8), zero(_MetalBatchDual8),
                                        false, false, true, mv8)
        m8  = _metal_fields_lift_tup(m_tup, T8, sp8, ne8, mc8, kw; pslot)
        hi8 = eval_metal_stages(mc8, T8, exp(m8[5]), m8[1], m8[2], m8[3], m8[4])[1]
        for j in 1:nb
            c = act_buf[k0 + j - 1]
            P7[1, c] = ForwardDiff.partials(hi8.n_I)[j]
            P7[2, c] = ForwardDiff.partials(hi8.n_I_ion)[j]
            P7[3, c] = ForwardDiff.partials(hi8.ne_I)[j]
            P7[4, c] = ForwardDiff.partials(hi8.S53_I)[j]
            P7[5, c] = ForwardDiff.partials(hi8.v_ub_I)[j]
            P7[6, c] = ForwardDiff.partials(hi8.f_id_I)[j]
            P7[7, c] = ForwardDiff.partials(hi8.e_ion_I)[j]
        end
    end
    mkS(v0::Float64, r::Int) = S(v0, ForwardDiff.Partials{C,Float64}(ntuple(c -> @inbounds(P7[r, c]), Val(C))))
    return HeavyIons{S}(hi0.active, mkS(hi0.n_I, 1), mkS(hi0.n_I_ion, 2), mkS(hi0.ne_I, 3),
                        mkS(hi0.S53_I, 4), mkS(hi0.v_ub_I, 5), mkS(hi0.f_id_I, 6), mkS(hi0.e_ion_I, 7))
end

@inline function _has_outer_lane(x::ForwardDiff.Dual{TagI,ForwardDiff.Dual{TagO,Float64,W},C}, w::Int) where {TagI,TagO,W,C}
    _nz_or_nan(@inbounds ForwardDiff.partials(ForwardDiff.value(x))[w]) && return true
    px = ForwardDiff.partials(x)
    @inbounds for c in 1:C
        _nz_or_nan(ForwardDiff.partials(px[c])[w]) && return true
    end
    return false
end

@inline function _has_inner_lane(x::ForwardDiff.Dual{TagI,ForwardDiff.Dual{TagO,Float64,W},C}, c::Int) where {TagI,TagO,W,C}
    pc = @inbounds ForwardDiff.partials(x)[c]
    return _anynz(pc) || !_allfinite(pc)
end

@inline function _pack_nested14(x::ForwardDiff.Dual{TagI,ForwardDiff.Dual{TagO,Float64,W},C},
                                w::Int, act_c::Vector{Int}, k0::Int, nb::Int) where {TagI,TagO,W,C}
    xv = ForwardDiff.value(x)
    v1 = _MetalBatchDual1(ForwardDiff.value(xv), ForwardDiff.Partials((@inbounds(ForwardDiff.partials(xv)[w]),)))
    px = ForwardDiff.partials(x)
    z1 = zero(_MetalBatchDual1)
    p4 = ForwardDiff.Partials{4,_MetalBatchDual1}(ntuple(Val(4)) do j
        if j <= nb
            pc = @inbounds px[act_c[k0 + j - 1]]
            _MetalBatchDual1(ForwardDiff.value(pc), ForwardDiff.Partials((@inbounds(ForwardDiff.partials(pc)[w]),)))
        else
            z1
        end
    end)
    return _MetalNestedDual14(v1, p4)
end

function _metal_ions_lift(::Type{S}, memo::_MetalFixedMemo, pslot::_MetalPrimalSlot, fl::Tuple{Bool,Bool,Bool,HSPar},
                          m_tup::NTuple{5,Float64}, Tf::Float64, spf::NTuple{6,Float64}, nekf::Float64,
                          ρ, T_S::S, sp_S::NTuple{6,S}, ne_S::S, mcomp::GasComp{TC},
                          pairs::Bool, coulomb::Bool, hs::Bool, par::HSPar) where {TagI,TagO,W,C,V<:ForwardDiff.Dual{TagO,Float64,W},S<:ForwardDiff.Dual{TagI,V,C},TC}
    if _val_const(T_S) && all(_val_const, sp_S) && _val_const(ne_S) && _metals_val_const(S, mcomp)
        mc_1 = _gc_strip_val_layer(S, mcomp)
        hi_1 = metal_ions_fixed_hhe(_strip_val_layer(convert(S, ρ)), _strip_val_layer(T_S),
                                    map(_strip_val_layer, sp_S)..., _strip_val_layer(ne_S), mc_1;
                                    pairs, coulomb, hs, par)
        return _embed_hi_val_layer(S, hi_1)
    end
    mc_S  = mcomp isa GasComp{S} ? mcomp : _gc_convert(S, mcomp)
    act_w = memo.act_buf1
    nw    = 0
    @inbounds for w in 1:W
        aw = _has_outer_lane(T_S, w) || _has_outer_lane(ne_S, w) ||
             _has_outer_lane(sp_S[1], w) || _has_outer_lane(sp_S[2], w) ||
             _has_outer_lane(sp_S[3], w) || _has_outer_lane(sp_S[4], w) ||
             _has_outer_lane(sp_S[5], w) || _has_outer_lane(sp_S[6], w)
        if !aw
            for i in 1:mc_S.metals.len
                if _has_outer_lane(mc_S.metals.ns[i], w)
                    aw = true; break
                end
            end
        end
        if aw
            nw += 1; act_w[nw] = w
        end
    end
    act_c = memo.act_buf2
    nc    = 0
    @inbounds for c in 1:C
        ac = _has_inner_lane(T_S, c) || _has_inner_lane(ne_S, c) ||
             _has_inner_lane(sp_S[1], c) || _has_inner_lane(sp_S[2], c) ||
             _has_inner_lane(sp_S[3], c) || _has_inner_lane(sp_S[4], c) ||
             _has_inner_lane(sp_S[5], c) || _has_inner_lane(sp_S[6], c)
        if !ac
            for i in 1:mc_S.metals.len
                if _has_inner_lane(mc_S.metals.ns[i], c)
                    ac = true; break
                end
            end
        end
        if ac
            nc += 1; act_c[nc] = c
        end
    end
    if nc == 0
        mc_V = _gc_value(V, mc_S)
        hi_V = metal_ions_fixed_hhe(ForwardDiff.value(convert(S, ρ)), ForwardDiff.value(T_S),
                                    map(ForwardDiff.value, sp_S)..., ForwardDiff.value(ne_S), mc_V;
                                    pairs, coulomb, hs, par)
        return _lift_hi_zero_outer(S, hi_V)
    end
    hi0   = pslot.hi_f
    P_out = size(memo.P_out, 2) >= W ? memo.P_out : zeros(Float64, 7, W)
    P_in  = size(memo.P_in,  2) >= C ? memo.P_in  : zeros(Float64, 7, C)
    P_mix = (size(memo.P_mix, 2) >= W && size(memo.P_mix, 3) >= C) ? memo.P_mix : zeros(Float64, 7, W, C)
    @inbounds for w in 1:W, r in 1:7; P_out[r, w] = 0.0; end
    @inbounds for c in 1:C, r in 1:7; P_in[r, c]  = 0.0; end
    @inbounds for c in 1:C, w in 1:W, r in 1:7; P_mix[r, w, c] = 0.0; end
    kw = (; pairs, coulomb, hs, par)
    @inbounds for iw in 1:nw
        w = act_w[iw]
        for k0 in 1:4:nc
            nb = min(4, nc - k0 + 1)
            T14  = _pack_nested14(T_S, w, act_c, k0, nb)
            sp14 = (_pack_nested14(sp_S[1], w, act_c, k0, nb), _pack_nested14(sp_S[2], w, act_c, k0, nb),
                    _pack_nested14(sp_S[3], w, act_c, k0, nb), _pack_nested14(sp_S[4], w, act_c, k0, nb),
                    _pack_nested14(sp_S[5], w, act_c, k0, nb), _pack_nested14(sp_S[6], w, act_c, k0, nb))
            ne14 = _pack_nested14(ne_S, w, act_c, k0, nb)
            mv14 = _map_metals(_MetalNestedDual14, nS -> _pack_nested14(nS, w, act_c, k0, nb), mc_S.metals)
            mc14 = GasComp{_MetalNestedDual14}(zero(_MetalNestedDual14), zero(_MetalNestedDual14), zero(_MetalNestedDual14),
                                               false, false, true, mv14)
            m14  = _metal_fields_lift_tup(m_tup, T14, sp14, ne14, mc14, kw; pslot)
            hi14 = eval_metal_stages(mc14, T14, exp(m14[5]), m14[1], m14[2], m14[3], m14[4])[1]
            flds = (hi14.n_I, hi14.n_I_ion, hi14.ne_I, hi14.S53_I, hi14.v_ub_I, hi14.f_id_I, hi14.e_ion_I)
            if k0 == 1
                for r in 1:7
                    P_out[r, w] = ForwardDiff.partials(ForwardDiff.value(flds[r]))[1]
                end
            end
            for r in 1:7
                pf = ForwardDiff.partials(flds[r])
                for j in 1:nb
                    c = act_c[k0 + j - 1]
                    iw == 1 && (P_in[r, c] = ForwardDiff.value(pf[j]))
                    P_mix[r, w, c] = ForwardDiff.partials(pf[j])[1]
                end
            end
        end
    end
    mkS2(v0::Float64, r::Int) = S(
        V(v0, ForwardDiff.Partials{W,Float64}(ntuple(w -> @inbounds(P_out[r, w]), Val(W)))),
        ForwardDiff.Partials{C,V}(ntuple(c -> V(@inbounds(P_in[r, c]),
            ForwardDiff.Partials{W,Float64}(ntuple(w -> @inbounds(P_mix[r, w, c]), Val(W)))), Val(C)))
    )
    return HeavyIons{S}(hi0.active, mkS2(hi0.n_I, 1), mkS2(hi0.n_I_ion, 2), mkS2(hi0.ne_I, 3),
                        mkS2(hi0.S53_I, 4), mkS2(hi0.v_ub_I, 5), mkS2(hi0.f_id_I, 6), mkS2(hi0.e_ion_I, 7))
end

function _metal_ions_lift(::Type{S}, memo::_MetalFixedMemo, pslot::_MetalPrimalSlot, fl::Tuple{Bool,Bool,Bool,HSPar},
                          m_tup::NTuple{5,Float64}, Tf::Float64, spf::NTuple{6,Float64}, nekf::Float64,
                          ρ, T_S::S, sp_S::NTuple{6,S}, ne_S::S, mcomp::GasComp{TC},
                          pairs::Bool, coulomb::Bool, hs::Bool, par::HSPar) where {Tag,V<:ForwardDiff.Dual,C,S<:ForwardDiff.Dual{Tag,V,C},TC}
    m_D = _metal_fields_lift_tup(m_tup, T_S, sp_S, ne_S, mcomp, (; pairs, coulomb, hs, par); pslot)
    return eval_metal_stages(mcomp, T_S, exp(m_D[5]), m_D[1], m_D[2], m_D[3], m_D[4])[1]
end

# `GasComp{S}` with every entry converted to `S`, and its value-level (one Dual layer stripped) counterpart.
@inline _gc_convert(::Type{S}, mc::GasComp) where {S} =
    GasComp{S}(convert(S, mc.nH_tot), convert(S, mc.nHe_tot), convert(S, mc.n_n), mc.has_H, mc.has_He, mc.has_metals,
               _map_metals(S, n -> convert(S, n), mc.metals))
@inline _gc_value(::Type{V}, mc::GasComp) where {V} =
    GasComp{V}(ForwardDiff.value(mc.nH_tot), ForwardDiff.value(mc.nHe_tot), ForwardDiff.value(mc.n_n), mc.has_H, mc.has_He,
               mc.has_metals,
               _map_metals(V, ForwardDiff.value, mc.metals))

@noinline function _metal_fields_lift_tup(m_tup::NTuple{5,Float64}, T, sp::NTuple{6,Any}, ne_k, mcomp::GasComp{TC}, kw;
                                          pslot::Union{Nothing,_MetalPrimalSlot} = nothing)::NTuple{5,promote_type(typeof(T), map(typeof, sp)..., typeof(ne_k), TC, Float64)} where {TC}
    S = promote_type(typeof(T), map(typeof, sp)..., typeof(ne_k), TC, Float64)
    S <: ForwardDiff.Dual || return m_tup
    V    = ForwardDiff.valtype(S)
    T_S  = convert(S, T)
    sp_S = map(x -> convert(S, x), sp)
    ne_S = convert(S, ne_k)
    mc_S = mcomp isa GasComp{S} ? mcomp : _gc_convert(S, mcomp)
    T_V  = ForwardDiff.value(T_S)
    sp_V = map(ForwardDiff.value, sp_S)
    ne_V = ForwardDiff.value(ne_S)
    mc_V = _gc_value(V, mc_S)
    memo = _get_metal_memo()
    slo  = V <: ForwardDiff.Dual ? _get_metal_slot(memo.do_slots, V) : nothing

    m_V = if V <: ForwardDiff.Dual
        fl = (kw.pairs, kw.coulomb, kw.hs, kw.par)
        sl = slo::_MetalTypedSlot{V}
        nm_v = mc_V.metals.len
        hit_o = sl.valid && sl.T === T_V && sl.sp === sp_V && sl.ne === ne_V && sl.flags == fl && sl.nm == nm_v
        if hit_o
            @inbounds for i in 1:nm_v
                if sl.n_S[i] !== mc_V.metals.ns[i]
                    hit_o = false; break
                end
            end
        end
        if hit_o
            sl.m_tup
        else
            mv = _metal_fields_lift_tup(m_tup, T_V, sp_V, ne_V, mc_V, kw; pslot)
            @inbounds for i in 1:nm_v
                sl.n_S[i] = mc_V.metals.ns[i]
            end
            sl.nm = nm_v; sl.T = T_V; sl.sp = sp_V; sl.ne = ne_V; sl.flags = fl
            sl.m_tup = mv; sl.lu_valid = false; sl.valid = true
            mv
        end
    else
        m_tup
    end

    m_VS = (convert(S, m_V[1]), convert(S, m_V[2]), convert(S, m_V[3]), convert(S, m_V[4]), convert(S, m_V[5]))
    R_S  = _metal_resid_tup(m_VS, T_S, mc_S, sp_S, ne_S; kw...)
    C    = ForwardDiff.npartials(S)

    ws5  = _get_metal_lin5(V)
    X    = size(ws5.X, 2) >= C ? ws5.X : Matrix{V}(undef, 5, C)
    zV   = zero(V)
    nact = 0
    # Use a stack bitmask for C <= 64 (zero heap Int[] allocation!)
    act_mask = UInt64(0)
    @inbounds for c in 1:C
        nz_c = _anynz(ForwardDiff.partials(R_S[1])[c]) || _anynz(ForwardDiff.partials(R_S[2])[c]) ||
               _anynz(ForwardDiff.partials(R_S[3])[c]) || _anynz(ForwardDiff.partials(R_S[4])[c]) ||
               _anynz(ForwardDiff.partials(R_S[5])[c])
        if nz_c
            nact += 1
            c <= 64 && (act_mask |= (UInt64(1) << (c - 1)))
            for i in 1:5
                X[i, nact] = -ForwardDiff.partials(R_S[i])[c]
            end
        end
    end
    if nact == 0
        zp = ForwardDiff.Partials{C,V}(ntuple(_ -> zV, Val(C)))
        return (S(m_V[1], zp), S(m_V[2], zp), S(m_V[3], zp), S(m_V[4], zp), S(m_V[5], zp))
    end

    if V === Float64 && pslot !== nothing && pslot.m_tup === m_V
        if !pslot.lu_valid
            RD = _metal_resid_tup(_seed_mf5(m_V), T_V, mc_V, sp_V, ne_V; kw...)
            @inbounds for i in 1:5
                p = ForwardDiff.partials(RD[i])
                for j in 1:5; pslot.lu_A[i, j] = p[j]; end
            end
            _lu5_factor!(pslot.lu_A, pslot.lu_piv) || throw(SingularException(0))
            pslot.lu_valid = true
        end
        _lu5_solve_cols!(X, pslot.lu_A, pslot.lu_piv, nact)
    elseif V <: ForwardDiff.Dual && slo !== nothing && (slo::_MetalTypedSlot{V}).valid
        sl = slo::_MetalTypedSlot{V}
        if !sl.lu_valid
            RD = _metal_resid_tup(_seed_mf5(m_V), T_V, mc_V, sp_V, ne_V; kw...)
            @inbounds for i in 1:5
                p = ForwardDiff.partials(RD[i])
                for j in 1:5; sl.lu_A[i, j] = p[j]; end
            end
            _lu5_factor!(sl.lu_A, sl.lu_piv) || throw(SingularException(0))
            sl.lu_valid = true
        end
        _lu5_solve_cols!(X, sl.lu_A, sl.lu_piv, nact)
    else
        RD = _metal_resid_tup(_seed_mf5(m_V), T_V, mc_V, sp_V, ne_V; kw...)
        @inbounds for i in 1:5
            p = ForwardDiff.partials(RD[i])
            for j in 1:5; ws5.A_lu[i, j] = p[j]; end
        end
        _lu5_factor!(ws5.A_lu, ws5.piv) || throw(SingularException(0))
        _lu5_solve_cols!(X, ws5.A_lu, ws5.piv, nact)
    end

    return _scatter_metal_partials(S, Val(C), m_V, X, act_mask, R_S, zV)
end

@inline function _scatter_metal_partials(::Type{S}, ::Val{C}, m_V::NTuple{5,V}, X::Matrix{V},
                                         act_mask::UInt64, R_S::NTuple{5,S}, zV::V) where {S,C,V}
    return ntuple(Val(5)) do i
        p_tup = ntuple(Val(C)) do c
            if c <= 64
                ((act_mask >> (c - 1)) & UInt64(1)) == 0 && return zV
                low = c == 1 ? UInt64(0) : (act_mask & ((UInt64(1) << (c - 1)) - UInt64(1)))
                return @inbounds X[i, count_ones(low) + 1]
            else
                k_idx = 0
                for cc in 1:c
                    nz_cc = _anynz(ForwardDiff.partials(R_S[1])[cc]) || _anynz(ForwardDiff.partials(R_S[2])[cc]) ||
                            _anynz(ForwardDiff.partials(R_S[3])[cc]) || _anynz(ForwardDiff.partials(R_S[4])[cc]) ||
                            _anynz(ForwardDiff.partials(R_S[5])[cc])
                    if nz_cc
                        k_idx += 1
                        cc == c && return @inbounds X[i, k_idx]
                    end
                end
                return zV
            end
        end
        S(m_V[i], ForwardDiff.Partials{C,V}(p_tup))
    end
end

"""Legacy `Vector` wrapper around `_metal_fields_lift_tup`."""
@noinline function _metal_fields_lift(m::Vector{Float64}, T, sp::NTuple{6,Any}, ne_k, mcomp::GasComp{TC}, kw) where {TC}
    mt = (m[1], m[2], m[3], m[4], m[5])
    res = _metal_fields_lift_tup(mt, T, sp, ne_k, mcomp, kw)
    S = eltype(res)
    return S[res[1], res[2], res[3], res[4], res[5]]
end

"""Damped Newton / Levenberg–Marquardt loop on a residual with Jacobian callback.
`evalRJ(w) -> (R, J)`, `evalR(w) -> R`. Returns `(w, ok, rnorm)`."""
function _newton_loop(w_start::Vector{Float64}, evalRJ, evalR)
    w = copy(w_start)
    N = length(w)
    ok = false
    rnorm = Inf
    for _ in 1:100
        R, J = evalRJ(w)
        (all(isfinite, R) && all(isfinite, J)) || break
        rnorm = maximum(abs, R)
        tol = 1.0e-10 * max(1.0, maximum(abs, w))
        if rnorm < tol
            ok = true; break
        end
        ϕ = 0.5 * sum(abs2, R)
        δ = try
            -(J \ R)
        catch
            fill(NaN, N)
        end
        jscale = max(maximum(abs, J), 1.0)
        rscale = max(rnorm, 1.0)
        Js = J ./ jscale
        Rs = R ./ rscale
        gϕ = Js' * Rs
        if !all(isfinite, δ) || dot(gϕ, δ) >= 0.0
            A = Js' * Js
            λ = max(1.0e-6 * tr(A), 1.0e-10)
            δ = try
                -((A + λ * I) \ (gϕ .* (rscale / jscale)))
            catch
                fill(NaN, N)
            end
            all(isfinite, δ) || break
        end
        mδ = maximum(abs, δ)
        wmax = maximum(abs, w)
        cap = wmax > 40.0 ? max(1.0e6, 4.0 * wmax) : max(20.0, 2.0 * wmax)
        mδ > cap && (δ .*= cap / mδ)
        α = 1.0
        slope = dot(J' * R, δ)
        moved = false
        for _ in 1:30
            wt = w .+ α .* δ
            Rt = evalR(wt)
            if all(isfinite, Rt)
                ϕt = 0.5 * sum(abs2, Rt)
                if ϕt < ϕ + 1.0e-4 * α * slope || ϕt < (1.0 - 1.0e-8) * ϕ
                    w = wt; moved = true; break
                end
            end
            α *= 0.5
        end
        if !moved
            A = Js' * Js
            g_scaled = gϕ .* (rscale / jscale)
            for λ in (1.0e-3, 1.0e-1, 10.0)
                δ2 = try
                    -((A + λ * max(tr(A), 1.0) * I) \ g_scaled)
                catch
                    continue
                end
                all(isfinite, δ2) || continue
                m2 = maximum(abs, δ2); m2 > 4.0 && (δ2 .*= 4.0 / m2)
                wt = w .+ δ2
                Rt = evalR(wt)
                if all(isfinite, Rt) && 0.5 * sum(abs2, Rt) < ϕ
                    w = wt; moved = true; break
                end
            end
            !moved && break
        end
    end
    return w, ok, rnorm
end

"""Newton solve of `R(w) = 0` from `w_start` (length 4 metal-free, 9 with metals): `(w, ok, rnorm, f)`."""
function _solve_newton_comp(w_start::Vector{Float64}, T::Float64, comp::GasComp{Float64};
                            pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                            par::HSPar = DEFAULT_HSPAR)
    N = length(w_start)
    rf(wv) = _chem_resid_comp(wv, T, comp; pairs, coulomb, hs, par)
    res = ForwardDiff.DiffResults.JacobianResult(w_start)
    cfg_j = N == 4 ? ForwardDiff.JacobianConfig(rf, w_start, ForwardDiff.Chunk{4}()) :
                     ForwardDiff.JacobianConfig(rf, w_start, ForwardDiff.Chunk{9}())
    function evalRJ(w)
        ForwardDiff.jacobian!(res, rf, w, cfg_j)
        return ForwardDiff.DiffResults.value(res), ForwardDiff.DiffResults.jacobian(res)
    end
    w, ok, rnorm = _newton_loop(w_start, evalRJ, rf)
    hm = comp.has_metals
    hi = hm ? eval_metal_stages(comp, T, exp(w[9]), w[5], w[6], w[7], w[8])[1] : empty_heavy_ions(Float64)
    nH2, nH, nHp, nHe, nHep, nHepp, _, _ =
        _unpack_z_full(w, comp.nH_tot, comp.nHe_tot, -1.0e6, comp.has_H, comp.has_He, hm)
    fval = f_total(T, nH2, nH, nHp, nHe, nHep, nHepp; n_n = comp.n_n, hi, pairs, coulomb, hs, par)
    return w, ok, rnorm, fval
end

"""Metal-free copy of `comp` (same H, He, n)."""
_strip_metals(comp::GasComp{Float64}) =
    GasComp{Float64}(comp.nH_tot, comp.nHe_tot, comp.n_n, comp.has_H, comp.has_He, false,
                     _empty_metal_list(Float64))

"""
Add the metals to a converged metal-free state `w4`. The metal block is a mean-field fixed point (Coulomb
shifts of the aggregated ionized-metal moments, up to 10³ kT in the pressure-ionized regime) that depends on
the relative composition of the metals, not on their total abundance, and can have several branches
(each heavy species either stays near neutral or is stripped, with shifts differing by orders of magnitude).
The slaved metal fields at `w4` are solved first (ideal-Saha start) and then the full 9-unknown Newton. If
that fails (or for `all_branches`, the cold dense regime) the same is repeated from the fixed point of each
metal alone (its own branch), and the converged state of lowest free energy is kept. Returns `(w, ok, rnorm, f)`.
"""
@inline _better_eq_cand(best::Nothing, r::Tuple{Vector{Float64},Bool,Float64,Float64}) = r
@inline _better_eq_cand(best::Tuple{Vector{Float64},Bool,Float64,Float64},
                        r::Tuple{Vector{Float64},Bool,Float64,Float64}) =
    (r[2] && (!best[2] || r[4] < best[4])) ? r : best

function _add_metals(w4::Vector{Float64}, T::Float64, comp::GasComp{Float64};
                     pairs::Bool = true, coulomb::Bool = true, hs::Bool = true, par::HSPar = DEFAULT_HSPAR,
                     single_starts::Bool = true, all_branches::Bool = false)
    kw = (; pairs, coulomb, hs, par)
    best = (vcat(w4, zeros(5)), false, Inf, Inf)
    m, _ = _solve_metal_fields(w4, T, comp, nothing; kw...)   # even a stalled inner solve is a good start
    if all(isfinite, m)
        res = _solve_newton_comp(vcat(w4, m), T, comp; kw...)
        best = _better_eq_cand(best, res)
        res[2] && !all_branches && return res
    end
    tried = Vector{Float64}[m]
    if single_starts || all_branches
        # Strongly coupled (pressure-ionized) branch: the excitation-volume density n_c counts the electrons of the
        # (partly) stripped metals, which the ideal-Saha start (n_c of the neutral metals) cannot reach.
        ne_full = sum(md.Z * n for (md, _, n) in comp.metals; init = 0.0) + comp.nH_tot + 2.0 * comp.nHe_tot
        nc_full = ne_full + comp.nH_tot + comp.nHe_tot + sum(n for (_, _, n) in comp.metals; init = 0.0)
        for frac in (1.0, 0.5)
            ms = copy(m)
            ms[5] = log(max(frac * nc_full, 1.0e-300))
            for _ in 1:6
                R = _chem_resid_comp(vcat(w4, ms), T, comp; kw...)
                all(isfinite, R) || break
                ms[1:4] .-= R[5:8]
            end
            m2, _ = _metal_fields_newton(w4, T, comp, ms; kw...)
            all(isfinite, m2) || continue
            best = _better_eq_cand(best, _solve_newton_comp(vcat(w4, m2), T, comp; kw...))
        end
    end
    if single_starts
        for (md, mg, n) in comp.metals
            cj = GasComp{Float64}(comp.nH_tot, comp.nHe_tot, comp.n_n, comp.has_H, comp.has_He, true,
                                  _single_metal_list(md, mg, n))
            m1, ok1 = _solve_metal_fields(w4, T, cj, nothing; kw...)
            ok1 || continue
            any(x -> maximum(abs, x .- m1) <= 1.0e-6 * max(1.0, maximum(abs, m1)), tried) && continue
            push!(tried, m1)
            m2, _ = _metal_fields_newton(w4, T, comp, m1; kw...)
            all(isfinite, m2) || continue
            best = _better_eq_cand(best, _solve_newton_comp(vcat(w4, m2), T, comp; kw...))
        end
    end
    return best
end

"""Solve exact chemical equilibrium `R(w) = 0` for `f_total` at `(ρ, T)` for any `GasComp`."""
function equilibrate_comp(ρ::Float64, T::Float64, comp::GasComp{Float64};
                          pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                          z0 = nothing, par::HSPar = DEFAULT_HSPAR)
    hm = comp.has_metals
    comp0 = hm ? _strip_metals(comp) : comp
    kw = (; pairs, coulomb, hs, par)
    best::Union{Nothing,Tuple{Vector{Float64},Bool,Float64,Float64}} = nothing
    if z0 !== nothing && length(z0) == (hm ? 9 : 4)
        best = _better_eq_cand(best, _solve_newton_comp(Float64.(z0), T, comp; kw...))
    end
    warm_ok = best !== nothing && best[2]
    multi = (z0 === nothing && ρ > 0.2 && T < 2.0e5)
    if !warm_ok
        # Metal-free H/He solves: start from the ideal-Saha guess; multi-start seeds cover the dense cold
        # Mott pressure-ionization transition (ρ > 0.2, T < 2e5 K), or any failed start. The metals are
        # then added to every converged state, so a trace metal leaves the H/He solution untouched.
        cands = Tuple{Vector{Float64},Bool,Float64,Float64}[]
        push!(cands, _solve_newton_comp(_init_w(T, comp0; kw...), T, comp0; kw...))
        if hm && !multi && !cands[1][2]
            # metal-free start failed: the start that already contains the metal electrons may still work
            best = _better_eq_cand(best, _add_metals(_init_w(T, comp; kw...), T, comp; kw..., single_starts = false))
            warm_ok = best !== nothing && best[2]
        end
        if !warm_ok && (multi || !cands[1][2])
            for ws in (
                Float64[comp.has_H ? -1.0 : 0.0,  comp.has_H ? 0.5 : 0.0,  comp.has_He ? -5.0 : 0.0,  comp.has_He ? -10.0 : 0.0],
                Float64[comp.has_H ? -15.0 : 0.0, comp.has_H ? 8.0 : 0.0,  comp.has_He ? 4.0 : 0.0,   comp.has_He ? 2.0 : 0.0],
                Float64[comp.has_H ? -35.0 : 0.0, comp.has_H ? 30.0 : 0.0, comp.has_He ? 30.0 : 0.0,  comp.has_He ? 30.0 : 0.0],
                Float64[comp.has_H ? 10.0 : 0.0,  comp.has_H ? 10.0 : 0.0, comp.has_He ? 10.0 : 0.0,  comp.has_He ? -10.0 : 0.0],
                Float64[comp.has_H ? -5.0 : 0.0,  comp.has_H ? -2.0 : 0.0, comp.has_He ? -5.0 : 0.0,  comp.has_He ? -10.0 : 0.0])
                push!(cands, _solve_newton_comp(ws, T, comp0; kw...))
            end
        end
        if !warm_ok
            if !hm
                for c in cands; best = _better_eq_cand(best, c); end
            else
                # One representative per distinct H/He branch (the lowest free energy among the starts that
                # reached it, exactly the metal-free selection rule); the metals are added to each branch.
                reps = Tuple{Vector{Float64},Bool,Float64,Float64}[]
                for c in cands
                    c[2] || continue
                    g = findfirst(r -> maximum(abs, r[1] .- c[1]) <= 1.0e-4 * max(1.0, maximum(abs, c[1])), reps)
                    if g === nothing
                        push!(reps, c)
                    elseif c[4] < reps[g][4]
                        reps[g] = c
                    end
                end
                for r in reps
                    best = _better_eq_cand(best, _add_metals(r[1], T, comp; kw..., all_branches = multi))
                end
                if best === nothing
                    best = _better_eq_cand(best, (vcat(cands[1][1], zeros(5)), false, cands[1][3], cands[1][4]))
                end
            end
        end
    end
    w, ok, rnorm, fval = best::Tuple{Vector{Float64},Bool,Float64,Float64}
    hi = hm ? eval_metal_stages(comp, T, exp(w[9]), w[5], w[6], w[7], w[8])[1] : empty_heavy_ions(Float64)
    nH2, nH, nHp, nHe, nHep, nHepp, _, _ =
        _unpack_z_full(w, comp.nH_tot, comp.nHe_tot, -1.0e6, comp.has_H, comp.has_He, hm)
    ne = nHp + nHep + 2.0 * nHepp + hi.ne_I
    return (; nH2, nH, nHp, nHe, nHep, nHepp, ne, hi, z = w, ok, rnorm, f = fval)
end

"""Solve exact chemical equilibrium `R(w) = Δμ/(k_B T) = 0` for `f_total` at `(ρ, T, X, Y, Z)`."""
function equilibrate(ρ::Float64, T::Float64; X::Float64 = 0.75, Y::Float64 = 0.25, Z::Float64 = 0.0,
                     pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                     z0 = nothing, par::HSPar = DEFAULT_HSPAR)
    comp = _comp_from_xyz(ρ, X, Y, Z)
    return equilibrate_comp(ρ, T, comp; pairs, coulomb, hs, z0, par)
end

"""Exact Envelope-Theorem `(p, e, s)` from equilibrium vector `w` (ZERO nested ForwardDiff!)."""
function _pes_from_comp(ρ, T, w, comp::GasComp;
                        pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                        radiation::Bool = false, par::HSPar = DEFAULT_HSPAR)
    ET = promote_type(typeof(ρ), typeof(T), eltype(w), Float64)
    hm = comp.has_metals
    hi = hm ? eval_metal_stages(comp, T, exp(w[9]), w[5], w[6], w[7], w[8])[1] : empty_heavy_ions(ET)
    nH2, nH, nHp, nHe, nHep, nHepp, _, _ =
        _unpack_z_full(w, comp.nH_tot, comp.nHe_tot, convert(ET, -1.0e6), comp.has_H, comp.has_He, hm)
    e_gas, p_gas = eos_nonlte_dens(ρ, T, nH2, nH, nHp, nHe, nHep, nHepp;
                                   n_n = comp.n_n, hi, pairs, coulomb, hs, par)
    f0    = f_total(T, nH2, nH, nHp, nHe, nHep, nHepp; n_n = comp.n_n, hi, pairs, coulomb, hs, par)
    s_gas = (ρ * e_gas - f0) / (ρ * T)
    if radiation
        p_rad = A_RAD * T^4 / 3.0
        e_rad = A_RAD * T^4 / ρ
        s_rad = 4.0 * A_RAD * T^3 / (3.0 * ρ)
        return p_gas + p_rad, e_gas + e_rad, s_gas + s_rad
    end
    return p_gas, e_gas, s_gas
end

function _pes_from_z(ρ, T, z, X::Float64, Y::Float64, Z::Float64;
                     pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                     radiation::Bool = false, par::HSPar = DEFAULT_HSPAR)
    comp = _comp_from_xyz(ρ, X, Y, Z)
    return _pes_from_comp(ρ, T, z, comp; pairs, coulomb, hs, radiation, par)
end

struct _PesCompTag end
const _PesDual2 = ForwardDiff.Dual{_PesCompTag,Float64,2}

function _eos_lte_from_comp(ρ::Float64, T::Float64, comp::GasComp{Float64},
                            comp_of_ρ::F;
                            pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                            radiation::Bool = false, par::HSPar = DEFAULT_HSPAR) where {F}
    eq = equilibrate_comp(ρ, T, comp; pairs, coulomb, hs, par)
    w  = eq.z
    nw = length(w)
    rf_w(wv) = _chem_resid_comp(wv, T, comp; pairs, coulomb, hs, par)
    J      = comp.has_metals ?
        ForwardDiff.jacobian(rf_w, w, ForwardDiff.JacobianConfig(rf_w, w, ForwardDiff.Chunk{9}())) :
        ForwardDiff.jacobian(rf_w, w, ForwardDiff.JacobianConfig(rf_w, w, ForwardDiff.Chunk{4}()))
    dR_dlr = ForwardDiff.derivative(lr -> _chem_resid_comp(w, T, comp_of_ρ(exp(lr)); pairs, coulomb, hs, par), log(ρ))
    dR_dlt = ForwardDiff.derivative(lt -> _chem_resid_comp(w, exp(lt), comp; pairs, coulomb, hs, par), log(T))
    Fw     = lu(J)
    dw_dlr = -(Fw \ dR_dlr)
    dw_dlt = -(Fw \ dR_dlt)

    lr_d = _PesDual2(log(ρ), ForwardDiff.Partials((1.0, 0.0)))
    lt_d = _PesDual2(log(T), ForwardDiff.Partials((0.0, 1.0)))
    w_d  = _PesDual2[_PesDual2(w[i], ForwardDiff.Partials((dw_dlr[i], dw_dlt[i]))) for i in 1:nw]
    ρ_d  = exp(lr_d)
    T_d  = exp(lt_d)
    Pd, ed, sd = _pes_from_comp(ρ_d, T_d, w_d, comp_of_ρ(ρ_d); pairs, coulomb, hs, radiation, par)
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
    nH_tot = comp.nH_tot; nHe_tot = comp.nHe_tot
    xHp   = nH_tot > 0.0 ? eq.nHp / nH_tot : 0.0
    fH2   = nH_tot > 0.0 ? 2.0 * eq.nH2 / nH_tot : 0.0
    xHep  = nHe_tot > 0.0 ? eq.nHep / nHe_tot : 0.0
    xHepp = nHe_tot > 0.0 ? eq.nHepp / nHe_tot : 0.0
    return (; P = P_, e = e_, s = s_, cV, cVs = ST, dedρ, χρ, χT, Γ1, ∇ad, δ, cP,
              cs = sqrt(max(Γ1 * P_ / ρ, 0.0)), ne = eq.ne, hi = eq.hi,
              xHp, fH2, xHep, xHepp, ok = eq.ok)
end

"""
    eos_lte(ρ, T; X=0.75, Y=0.25, Z=0.0, pairs=true, coulomb=true, hs=true, radiation=false)

Full Maxwell-consistent LTE EOS at `(ρ, T, X, Y, Z)` via `f_total` + exact IFT derivatives,
including exact multi-stage NIST ionization of C, N, O when `Z > 0`.
"""
function eos_lte(ρ::Float64, T::Float64; X::Float64 = 0.75, Y::Float64 = 0.25, Z::Float64 = 0.0,
                 pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                 radiation::Bool = false, par::HSPar = DEFAULT_HSPAR)
    comp = _comp_from_xyz(ρ, X, Y, Z)
    return _eos_lte_from_comp(ρ, T, comp, r -> _comp_from_xyz(r, X, Y, Z);
                              pairs, coulomb, hs, radiation, par)
end

"""
    eos_lte_nuc_full(ρ, T, Y_nuc, Z_vec, A_vec; pairs=true, coulomb=true, hs=true, radiation=false)

Full Maxwell-consistent LTE EOS + exact IFT thermodynamic derivatives for any `NucNet`
abundance vector `Y_nuc`, solving exact multi-stage NIST ionization for all active metals.
"""
function eos_lte_nuc_full(ρ::Float64, T::Float64, Y_nuc::AbstractVector{Float64},
                          Z_vec::AbstractVector{Float64}, A_vec::AbstractVector{Float64};
                          pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                          radiation::Bool = false, par::HSPar = DEFAULT_HSPAR)
    comp = _comp_from_nuc(ρ, Y_nuc, Z_vec, A_vec)
    return _eos_lte_from_comp(ρ, T, comp, r -> _comp_from_nuc(r, Y_nuc, Z_vec, A_vec);
                              pairs, coulomb, hs, radiation, par)
end

"""
Immutable primal equilibrium & IFT factorization for `eos_lte_nuc` at a fixed `(ρ, T, Y_nuc)`.
Passed explicitly from `assemble_band!` / `gmres_solve!` into `residual!` (ZERO global state,
bit-identical to uncached `eos_lte_nuc` — avoids re-solving `equilibrate_comp` & `lu(Jw)` on
every band coloring and GMRES iteration at the same primal state).
"""
struct EosLteNucPrecomp
    ρ::Float64
    T::Float64
    u0::Float64
    p0::Float64
    w::Vector{Float64}
    Fw::LU{Float64,Matrix{Float64},Vector{Int}}
    has_J::Bool
    J0::NTuple{4,Float64}  # (du_dρ, du_dT, dp_dρ, dp_dT)
end

function _ift_factor_w(w::Vector{Float64}, Tf::Float64, comp_f::GasComp{Float64};
                       pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                       par::HSPar = DEFAULT_HSPAR)
    rf_w(wv) = _chem_resid_comp(wv, Tf, comp_f; pairs, coulomb, hs, par)
    Jw = length(w) == 4 ?
        ForwardDiff.jacobian(rf_w, w, ForwardDiff.JacobianConfig(rf_w, w, ForwardDiff.Chunk{4}())) :
        ForwardDiff.jacobian(rf_w, w, ForwardDiff.JacobianConfig(rf_w, w, ForwardDiff.Chunk{9}()))
    return lu(Jw)
end

function precomp_eos_lte_nuc(ρf::Float64, Tf::Float64, Y_nuc::AbstractVector,
                             Z_vec::AbstractVector{Float64}, A_vec::AbstractVector{Float64};
                             pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                             par::HSPar = DEFAULT_HSPAR, with_derivs::Bool = false)
    Yf = Float64[Float64(pval(Y_nuc[i])) for i in eachindex(Y_nuc)]
    comp_f = _comp_from_nuc(ρf, Yf, Z_vec, A_vec)
    eq = equilibrate_comp(ρf, Tf, comp_f; pairs, coulomb, hs, par)
    eq.ok || throw(EOSConvergenceError(ρf, Tf, eq.rnorm, "precomp_eos_lte_nuc"))
    u0, p0 = eos_nonlte_dens(ρf, Tf, eq.nH2, eq.nH, eq.nHp, eq.nHe, eq.nHep, eq.nHepp;
                             n_n = comp_f.n_n, hi = eq.hi, pairs, coulomb, hs, par)
    Fw = _ift_factor_w(eq.z, Tf, comp_f; pairs, coulomb, hs, par)
    pre0 = EosLteNucPrecomp(ρf, Tf, u0, p0, eq.z, Fw, false, (0.0, 0.0, 0.0, 0.0))
    if !with_derivs
        return pre0
    end
    # Exact 2-lane IFT (du/dρ, du/dT, dp/dρ, dp/dT) reusing eq.z and Fw (zero extra equilibrate!)
    D2 = ForwardDiff.Dual{ForwardDiff.Tag{typeof(precomp_eos_lte_nuc),Float64},Float64,2}
    ρd = D2(ρf, ForwardDiff.Partials((1.0, 0.0)))
    Td = D2(Tf, ForwardDiff.Partials((0.0, 1.0)))
    ud, pd = eos_lte_nuc(ρd, Td, Yf, Z_vec, A_vec; pairs, coulomb, hs, par, precomp = pre0)
    pu = ForwardDiff.partials(ud); pp = ForwardDiff.partials(pd)
    return EosLteNucPrecomp(ρf, Tf, u0, p0, eq.z, Fw, true, (pu[1], pu[2], pp[1], pp[2]))
end

"""
    eos_lte_nuc(ρ, T, Y_nuc, Z_vec, A_vec; pairs=true, coulomb=true, hs=true, par=DEFAULT_HSPAR, precomp=nothing, z0=nothing) -> (u, p)

Unified, Maxwell-consistent multi-stage LTE EOS for any nuclear abundance vector `Y_nuc`
inside the ONE `FreeEnergyEOS` model (from neutral atoms at 100 K through partial NIST metal
ionization at 10⁴–10⁶ K to bare nuclei + relativistic `e±` pairs at 10⁹ K).
Lifts `(u, p)` to arbitrary `ForwardDiff.Dual` in `(ρ, T, Y_nuc)` via the exact Implicit
Function Theorem with ZERO nested ForwardDiff and an exact zero-partial fast path.
"""
const _LteIftDual1 = ForwardDiff.Dual{_PesCompTag,Float64,1}
const _LteIftDual8 = ForwardDiff.Dual{_PesCompTag,Float64,8}

@inline _lane_part(x::ForwardDiff.Dual, c::Int) = @inbounds ForwardDiff.partials(x)[c]
@inline _lane_part(::Real, ::Int) = 0.0

@noinline function _eos_lte_ift_eval(w::Vector{Float64}, Fw::LU{Float64,Matrix{Float64},Vector{Int}},
                                     ρd::D, Td::D, comp_D::GasComp{D},
                                     pairs::Bool, coulomb::Bool, hs::Bool, par::HSPar) where {K,D<:ForwardDiff.Dual{_PesCompTag,Float64,K}}
    nw = length(w)
    R_D = _chem_resid_comp(convert(Vector{D}, w), Td, comp_D; pairs, coulomb, hs, par)
    dw_mat = zeros(Float64, nw, K)
    rhs_c  = Vector{Float64}(undef, nw)
    @inbounds for c in 1:K
        nz_c = false
        for i in 1:nw
            v = ForwardDiff.partials(R_D[i])[c]
            rhs_c[i] = v
            v != 0.0 && (nz_c = true)
        end
        if nz_c
            sol_c = -(Fw \ rhs_c)
            for i in 1:nw
                dw_mat[i, c] = sol_c[i]
            end
        end
    end
    w_D = Vector{D}(undef, nw)
    @inbounds for i in 1:nw
        w_D[i] = D(w[i], ForwardDiff.Partials{K,Float64}(ntuple(c -> @inbounds(dw_mat[i, c]), Val(K))))
    end
    hm = comp_D.has_metals
    hi_D = hm ? eval_metal_stages(comp_D, Td, exp(w_D[9]), w_D[5], w_D[6], w_D[7], w_D[8])[1] : empty_heavy_ions(D)
    nH2_D, nH_D, nHp_D, nHe_D, nHep_D, nHepp_D, _, _ =
        _unpack_z_full(w_D, comp_D.nH_tot, comp_D.nHe_tot, convert(D, -1.0e6), comp_D.has_H, comp_D.has_He, hm)
    return eos_nonlte_dens(ρd, Td, nH2_D, nH_D, nHp_D, nHe_D, nHep_D, nHepp_D;
                           n_n = comp_D.n_n, hi = hi_D, pairs, coulomb, hs, par)
end

function eos_lte_nuc(ρ, T, Y_nuc::AbstractVector,
                     Z_vec::AbstractVector{Float64}, A_vec::AbstractVector{Float64};
                     pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                     par::HSPar = DEFAULT_HSPAR,
                     precomp::Union{Nothing,EosLteNucPrecomp} = nothing,
                     z0::Union{Nothing,Vector{Float64}} = nothing)
    S = promote_type(typeof(ρ), typeof(T), eltype(Y_nuc), Float64)
    ρf = Float64(pval(ρ))
    Tf = Float64(pval(T))
    use_pre = precomp !== nothing && precomp.ρ == ρf && precomp.T == Tf

    if !(S <: ForwardDiff.Dual)
        if use_pre
            return precomp.u0, precomp.p0
        end
        Yf = Float64[Float64(pval(Y_nuc[i])) for i in eachindex(Y_nuc)]
        comp_f = _comp_from_nuc(ρf, Yf, Z_vec, A_vec)
        eq = equilibrate_comp(ρf, Tf, comp_f; pairs, coulomb, hs, z0, par)
        eq.ok || throw(EOSConvergenceError(ρf, Tf, eq.rnorm, "eos_lte_nuc"))
        return eos_nonlte_dens(ρf, Tf, eq.nH2, eq.nH, eq.nHp, eq.nHe, eq.nHep, eq.nHepp;
                               n_n = comp_f.n_n, hi = eq.hi, pairs, coulomb, hs, par)
    end

    # Check if all outer Dual partials are zero (inactive zone in assemble_band! coloring!)
    zpart = !(_hasder(ρ) || _hasder(T))
    if zpart && eltype(Y_nuc) <: ForwardDiff.Dual
        @inbounds for i in eachindex(Y_nuc)
            _hasder(Y_nuc[i]) && (zpart = false; break)
        end
    end
    if zpart
        if use_pre
            return convert(S, precomp.u0), convert(S, precomp.p0)
        end
        Yf = Float64[Float64(pval(Y_nuc[i])) for i in eachindex(Y_nuc)]
        comp_f = _comp_from_nuc(ρf, Yf, Z_vec, A_vec)
        eq = equilibrate_comp(ρf, Tf, comp_f; pairs, coulomb, hs, z0, par)
        eq.ok || throw(EOSConvergenceError(ρf, Tf, eq.rnorm, "eos_lte_nuc"))
        u0, p0 = eos_nonlte_dens(ρf, Tf, eq.nH2, eq.nH, eq.nHp, eq.nHe, eq.nHep, eq.nHepp;
                                 n_n = comp_f.n_n, hi = eq.hi, pairs, coulomb, hs, par)
        return convert(S, u0), convert(S, p0)
    end
    ForwardDiff.valtype(S) <: ForwardDiff.Dual && error("eos_lte_nuc: 1-level IFT does not take nested Duals")

    # Exact 1-level Implicit Function Theorem lift in (ρ, T, Y_nuc) batched over active lanes via fixed _LteIftDual1/8
    if use_pre
        w  = precomp.w
        Fw = precomp.Fw
    else
        Yf = Float64[Float64(pval(Y_nuc[i])) for i in eachindex(Y_nuc)]
        comp_f = _comp_from_nuc(ρf, Yf, Z_vec, A_vec)
        eq = equilibrate_comp(ρf, Tf, comp_f; pairs, coulomb, hs, z0, par)
        eq.ok || throw(EOSConvergenceError(ρf, Tf, eq.rnorm, "eos_lte_nuc"))
        w  = eq.z
        Fw = _ift_factor_w(w, Tf, comp_f; pairs, coulomb, hs, par)
    end

    C = ForwardDiff.npartials(S)
    ny = length(Y_nuc)
    y_dual = eltype(Y_nuc) <: ForwardDiff.Dual
    act = Int[]
    @inbounds for c in 1:C
        active_c = (_lane_part(ρ, c) != 0.0) || (_lane_part(T, c) != 0.0)
        if !active_c && y_dual
            for i in eachindex(Y_nuc)
                if _lane_part(Y_nuc[i], c) != 0.0
                    active_c = true; break
                end
            end
        end
        active_c && push!(act, c)
    end

    if length(act) == 1
        c1 = @inbounds act[1]
        ρ1 = _LteIftDual1(ρf, ForwardDiff.Partials((_lane_part(ρ, c1),)))
        T1 = _LteIftDual1(Tf, ForwardDiff.Partials((_lane_part(T, c1),)))
        Y1 = Vector{_LteIftDual1}(undef, ny)
        @inbounds for (k, idx) in enumerate(eachindex(Y_nuc))
            yi = Y_nuc[idx]
            Y1[k] = _LteIftDual1(Float64(pval(yi)), ForwardDiff.Partials((_lane_part(yi, c1),)))
        end
        comp_1 = _comp_from_nuc(ρ1, Y1, Z_vec, A_vec)
        u1, p1 = _eos_lte_ift_eval(w, Fw, ρ1, T1, comp_1, pairs, coulomb, hs, par)
        du1 = ForwardDiff.partials(u1)[1]; dp1 = ForwardDiff.partials(p1)[1]
        u_S = S(ForwardDiff.value(u1), ForwardDiff.Partials{C,Float64}(ntuple(c -> c == c1 ? du1 : 0.0, Val(C))))
        p_S = S(ForwardDiff.value(p1), ForwardDiff.Partials{C,Float64}(ntuple(c -> c == c1 ? dp1 : 0.0, Val(C))))
        return u_S, p_S
    end

    du_vec = zeros(Float64, C)
    dp_vec = zeros(Float64, C)
    u_val = 0.0; p_val = 0.0
    Y8 = Vector{_LteIftDual8}(undef, ny)
    nact = length(act)
    @inbounds for k0 in 1:8:nact
        nb = min(8, nact - k0 + 1)
        ρ8 = _LteIftDual8(ρf, ForwardDiff.Partials{8,Float64}(ntuple(j -> j <= nb ? _lane_part(ρ, act[k0 + j - 1]) : 0.0, Val(8))))
        T8 = _LteIftDual8(Tf, ForwardDiff.Partials{8,Float64}(ntuple(j -> j <= nb ? _lane_part(T, act[k0 + j - 1]) : 0.0, Val(8))))
        for (k, idx) in enumerate(eachindex(Y_nuc))
            yi = Y_nuc[idx]
            Y8[k] = _LteIftDual8(Float64(pval(yi)),
                                 ForwardDiff.Partials{8,Float64}(ntuple(j -> j <= nb ? _lane_part(yi, act[k0 + j - 1]) : 0.0, Val(8))))
        end
        comp_8 = _comp_from_nuc(ρ8, Y8, Z_vec, A_vec)
        u8, p8 = _eos_lte_ift_eval(w, Fw, ρ8, T8, comp_8, pairs, coulomb, hs, par)
        u_val = ForwardDiff.value(u8); p_val = ForwardDiff.value(p8)
        pu8 = ForwardDiff.partials(u8); pp8 = ForwardDiff.partials(p8)
        for j in 1:nb
            c = act[k0 + j - 1]
            du_vec[c] = pu8[j]
            dp_vec[c] = pp8[j]
        end
    end
    u_S = S(u_val, ForwardDiff.Partials{C,Float64}(ntuple(c -> @inbounds(du_vec[c]), Val(C))))
    p_S = S(p_val, ForwardDiff.Partials{C,Float64}(ntuple(c -> @inbounds(dp_vec[c]), Val(C))))
    return u_S, p_S
end

"""
    eos_lte_up(ρ, T, X=0.75, Y=0.25, Z=0.0; pairs=true, coulomb=true, hs=true, par=DEFAULT_HSPAR) -> (u, p)

`ForwardDiff.Dual`-generic `(u [erg g⁻¹], p [dyn cm⁻²])` entry point for `eos_lte(ρ, T; X, Y, Z)`
using the exact 1-level Implicit Function Theorem lift (zero nested ForwardDiff) on `_comp_from_xyz`.
Used by `LteCache.lte_eos` above the table upper density edge (`log10(ρ) > 1.5`) at low `T` where
He is not yet fully stripped.
"""
function eos_lte_up(ρ, T, X::Float64 = 0.75, Y::Float64 = 0.25, Z::Float64 = 0.0;
                    pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                    par::HSPar = DEFAULT_HSPAR)
    S = promote_type(typeof(ρ), typeof(T), Float64)
    ρf = Float64(pval(ρ))
    Tf = Float64(pval(T))
    comp_f = _comp_from_xyz(ρf, X, Y, Z)
    eq = equilibrate_comp(ρf, Tf, comp_f; pairs, coulomb, hs, par)
    eq.ok || throw(EOSConvergenceError(ρf, Tf, eq.rnorm, "eos_lte_up (X=$X, Y=$Y, Z=$Z)"))

    if !(S <: ForwardDiff.Dual)
        return eos_nonlte_dens(ρf, Tf, eq.nH2, eq.nH, eq.nHp, eq.nHe, eq.nHep, eq.nHepp;
                               n_n = comp_f.n_n, hi = eq.hi, pairs, coulomb, hs, par)
    end

    zpart = !(_hasder(ρ) || _hasder(T))
    if zpart
        u0, p0 = eos_nonlte_dens(ρf, Tf, eq.nH2, eq.nH, eq.nHp, eq.nHe, eq.nHep, eq.nHepp;
                                 n_n = comp_f.n_n, hi = eq.hi, pairs, coulomb, hs, par)
        return convert(S, u0), convert(S, p0)
    end

    ForwardDiff.valtype(S) <: ForwardDiff.Dual && error("eos_lte_up: 1-level IFT does not take nested Duals")
    w  = eq.z
    Fw = _ift_factor_w(w, Tf, comp_f; pairs, coulomb, hs, par)
    C = ForwardDiff.npartials(S)
    act = Int[]
    @inbounds for c in 1:C
        ((_lane_part(ρ, c) != 0.0) || (_lane_part(T, c) != 0.0)) && push!(act, c)
    end
    if length(act) == 1
        c1 = @inbounds act[1]
        ρ1 = _LteIftDual1(ρf, ForwardDiff.Partials((_lane_part(ρ, c1),)))
        T1 = _LteIftDual1(Tf, ForwardDiff.Partials((_lane_part(T, c1),)))
        comp_1 = _comp_from_xyz(ρ1, X, Y, Z)
        u1, p1 = _eos_lte_ift_eval(w, Fw, ρ1, T1, comp_1, pairs, coulomb, hs, par)
        du1 = ForwardDiff.partials(u1)[1]; dp1 = ForwardDiff.partials(p1)[1]
        u_S = S(ForwardDiff.value(u1), ForwardDiff.Partials{C,Float64}(ntuple(c -> c == c1 ? du1 : 0.0, Val(C))))
        p_S = S(ForwardDiff.value(p1), ForwardDiff.Partials{C,Float64}(ntuple(c -> c == c1 ? dp1 : 0.0, Val(C))))
        return u_S, p_S
    end
    du_vec = zeros(Float64, C)
    dp_vec = zeros(Float64, C)
    u_val = 0.0; p_val = 0.0
    nact = length(act)
    @inbounds for k0 in 1:8:nact
        nb = min(8, nact - k0 + 1)
        ρ8 = _LteIftDual8(ρf, ForwardDiff.Partials{8,Float64}(ntuple(j -> j <= nb ? _lane_part(ρ, act[k0 + j - 1]) : 0.0, Val(8))))
        T8 = _LteIftDual8(Tf, ForwardDiff.Partials{8,Float64}(ntuple(j -> j <= nb ? _lane_part(T, act[k0 + j - 1]) : 0.0, Val(8))))
        comp_8 = _comp_from_xyz(ρ8, X, Y, Z)
        u8, p8 = _eos_lte_ift_eval(w, Fw, ρ8, T8, comp_8, pairs, coulomb, hs, par)
        u_val = ForwardDiff.value(u8); p_val = ForwardDiff.value(p8)
        pu8 = ForwardDiff.partials(u8); pp8 = ForwardDiff.partials(p8)
        for j in 1:nb
            c = act[k0 + j - 1]
            du_vec[c] = pu8[j]
            dp_vec[c] = pp8[j]
        end
    end
    u_S = S(u_val, ForwardDiff.Partials{C,Float64}(ntuple(c -> @inbounds(du_vec[c]), Val(C))))
    p_S = S(p_val, ForwardDiff.Partials{C,Float64}(ntuple(c -> @inbounds(dp_vec[c]), Val(C))))
    return u_S, p_S
end

# ==============================================================================
# 8. Non-LTE & Fully-Ionised EOS Directly from f_total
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
                                  c(hi.S53_I), c(hi.v_ub_I), c(hi.f_id_I), c(hi.e_ion_I))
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
@inline function Base.:^(a::Real, b::SDual{N}) where {N}
    v = a^b.v
    f = v * log(a)
    return SDual(v, ntuple(i -> f * b.d[i], Val(N)))
end

FermiDirac.pval(x::SDual) = pval(x.v)

"""
    eos_nonlte_dens(ρ, T, nH2, nH, nHp, nHe, nHep, nHepp; ...) -> (u, p)

Exact specific internal energy `u` [erg g⁻¹] and gas pressure `p` [dyn cm⁻²]
derived analytically from `f_total` at fixed species populations (by the Helmholtz Envelope
Theorem, exact for both non-LTE primordial states and equilibrium multi-stage metal states).
Nested-ForwardDiff safe (uses non-`Real` `SDual{2}`).
"""
@inline _lift_hi_maybe(::Type{S}, hi::HeavyIons{S}) where {S} = hi
@inline _lift_hi_maybe(::Type{S}, hi::HeavyIons) where {S} =
    !hi.active ? empty_heavy_ions(S) :
    HeavyIons{S}(true, convert(S, hi.n_I), convert(S, hi.n_I_ion), convert(S, hi.ne_I),
                 convert(S, hi.S53_I), convert(S, hi.v_ub_I), convert(S, hi.f_id_I), convert(S, hi.e_ion_I))

@inline _hi_outer_const(::Type{S}, hi::HeavyIons) where {S} =
    !hi.active || (_outer_const(convert(S, hi.n_I)) && _outer_const(convert(S, hi.n_I_ion)) &&
                   _outer_const(convert(S, hi.ne_I)) && _outer_const(convert(S, hi.S53_I)) &&
                   _outer_const(convert(S, hi.v_ub_I)) && _outer_const(convert(S, hi.f_id_I)) &&
                   _outer_const(convert(S, hi.e_ion_I)))

@inline _hi_value(::Type{V}, hi::HeavyIons) where {V} =
    !hi.active ? empty_heavy_ions(V) :
    HeavyIons{V}(true, ForwardDiff.value(hi.n_I), ForwardDiff.value(hi.n_I_ion),
                 ForwardDiff.value(hi.ne_I), ForwardDiff.value(hi.S53_I),
                 ForwardDiff.value(hi.v_ub_I), ForwardDiff.value(hi.f_id_I),
                 ForwardDiff.value(hi.e_ion_I))

@inline _hi_val_const(::Type{S}, hi::HeavyIons) where {S<:ForwardDiff.Dual} =
    !hi.active || (_val_const(convert(S, hi.n_I)) && _val_const(convert(S, hi.n_I_ion)) &&
                   _val_const(convert(S, hi.ne_I)) && _val_const(convert(S, hi.S53_I)) &&
                   _val_const(convert(S, hi.v_ub_I)) && _val_const(convert(S, hi.f_id_I)) &&
                   _val_const(convert(S, hi.e_ion_I)))

@inline function _hi_strip_val_layer(::Type{S}, hi::HeavyIons) where {Tag,V<:ForwardDiff.Dual,C,S<:ForwardDiff.Dual{Tag,V,C}}
    V0 = ForwardDiff.valtype(V)
    S1 = ForwardDiff.Dual{Tag,V0,C}
    !hi.active && return empty_heavy_ions(S1)
    return HeavyIons{S1}(true,
                         _strip_val_layer(convert(S, hi.n_I)),
                         _strip_val_layer(convert(S, hi.n_I_ion)),
                         _strip_val_layer(convert(S, hi.ne_I)),
                         _strip_val_layer(convert(S, hi.S53_I)),
                         _strip_val_layer(convert(S, hi.v_ub_I)),
                         _strip_val_layer(convert(S, hi.f_id_I)),
                         _strip_val_layer(convert(S, hi.e_ion_I)))
end

const _EosBaseOut{V} = Tuple{V,V,Bool,V,V,V,V,V,Bool,V,V}

mutable struct _EosBaseVecSlot{V}
    valid::Bool
    kv::Vector{V}
    flags::Tuple{Bool,Bool,Bool,Bool,HSPar}
    out::_EosBaseOut{V}
end
function _EosBaseVecSlot{V}() where {V}
    z = zero(V)
    o0 = (z, z, false, z, z, z, z, z, false, z, z)
    return _EosBaseVecSlot{V}(false, fill(z, 23), (false, true, true, true, DEFAULT_HSPAR), o0)
end

mutable struct _EosBaseMemo
    f64::_EosBaseVecSlot{Float64}
    d1_slots::Dict{DataType,Any}
end
_EosBaseMemo() = _EosBaseMemo(_EosBaseVecSlot{Float64}(), Dict{DataType,Any}())

@inline function _get_eos_base_slot(d::Dict{DataType,Any}, ::Type{V}) where {V}
    sl = get(d, V, nothing)
    if sl === nothing
        sl = _EosBaseVecSlot{V}()
        d[V] = sl
    end
    return sl::_EosBaseVecSlot{V}
end

const _SLOT_EOS_BASE_MEMO = [_EosBaseMemo() for _ in 1:TITAN_MAX_SLOTS]

@inline function _get_eos_base_memo()
    s = titan_slot()
    s > 0 && return @inbounds _SLOT_EOS_BASE_MEMO[s]
    tls = task_local_storage()
    m = get(tls, :titan_eos_base_memo, nothing)
    if m === nothing
        m = _EosBaseMemo()
        tls[:titan_eos_base_memo] = m
    end
    return m::_EosBaseMemo
end

@inline function _eos_slot_check_and_store!(sl::_EosBaseVecSlot{V},
                                            ρ::V, T::V, nH2::V, nH::V, nHp::V, nHe::V, nHep::V, nHepp::V,
                                            nHm::V, nH2p::V, nLi::V, nLip::V, nD::V, nDp::V, nHD::V, n_n::V,
                                            hi::HeavyIons{V}, pairs::Bool, coulomb::Bool, hs::Bool, par::HSPar) where {V}
    fl = (hi.active, pairs, coulomb, hs, par)
    kv = sl.kv
    if sl.valid && sl.flags == fl &&
       @inbounds(kv[1] === ρ && kv[2] === T && kv[3] === nH2 && kv[4] === nH && kv[5] === nHp &&
                 kv[6] === nHe && kv[7] === nHep && kv[8] === nHepp && kv[9] === nHm && kv[10] === nH2p &&
                 kv[11] === nLi && kv[12] === nLip && kv[13] === nD && kv[14] === nDp && kv[15] === nHD &&
                 kv[16] === n_n && kv[17] === hi.n_I && kv[18] === hi.n_I_ion && kv[19] === hi.ne_I &&
                 kv[20] === hi.S53_I && kv[21] === hi.v_ub_I && kv[22] === hi.f_id_I && kv[23] === hi.e_ion_I)
        return sl.out
    end
    out = _eos_nonlte_base_terms(ρ, T, nH2, nH, nHp, nHe, nHep, nHepp, nHm, nH2p, nLi, nLip, nD, nDp, nHD, n_n, hi, pairs, coulomb, hs, par)
    @inbounds begin
        kv[1] = ρ; kv[2] = T; kv[3] = nH2; kv[4] = nH; kv[5] = nHp
        kv[6] = nHe; kv[7] = nHep; kv[8] = nHepp; kv[9] = nHm; kv[10] = nH2p
        kv[11] = nLi; kv[12] = nLip; kv[13] = nD; kv[14] = nDp; kv[15] = nHD
        kv[16] = n_n; kv[17] = hi.n_I; kv[18] = hi.n_I_ion; kv[19] = hi.ne_I
        kv[20] = hi.S53_I; kv[21] = hi.v_ub_I; kv[22] = hi.f_id_I; kv[23] = hi.e_ion_I
    end
    sl.flags = fl; sl.out = out; sl.valid = true
    return out
end

@inline function _eos_nonlte_base_cached(ρ::Float64, T::Float64, nH2::Float64, nH::Float64, nHp::Float64, nHe::Float64, nHep::Float64, nHepp::Float64,
                                         nHm::Float64, nH2p::Float64, nLi::Float64, nLip::Float64, nD::Float64, nDp::Float64, nHD::Float64, n_n::Float64,
                                         hi::HeavyIons{Float64}, pairs::Bool, coulomb::Bool, hs::Bool, par::HSPar)
    return _eos_slot_check_and_store!(_get_eos_base_memo().f64, ρ, T, nH2, nH, nHp, nHe, nHep, nHepp,
                                      nHm, nH2p, nLi, nLip, nD, nDp, nHD, n_n, hi, pairs, coulomb, hs, par)
end

@inline function _eos_nonlte_base_cached(ρ::V, T::V, nH2::V, nH::V, nHp::V, nHe::V, nHep::V, nHepp::V,
                                         nHm::V, nH2p::V, nLi::V, nLip::V, nD::V, nDp::V, nHD::V, n_n::V,
                                         hi::HeavyIons{V}, pairs::Bool, coulomb::Bool, hs::Bool, par::HSPar) where {Tag,C,V<:ForwardDiff.Dual{Tag,Float64,C}}
    if C <= 8
        sl1 = _get_eos_base_slot(_get_eos_base_memo().d1_slots, V)
        return _eos_slot_check_and_store!(sl1, ρ, T, nH2, nH, nHp, nHe, nHep, nHepp,
                                          nHm, nH2p, nLi, nLip, nD, nDp, nHD, n_n, hi, pairs, coulomb, hs, par)
    end
    return _eos_nonlte_base_terms(ρ, T, nH2, nH, nHp, nHe, nHep, nHepp, nHm, nH2p, nLi, nLip, nD, nDp, nHD, n_n, hi, pairs, coulomb, hs, par)
end

@inline function _eos_nonlte_base_cached(ρ::V, T::V, nH2::V, nH::V, nHp::V, nHe::V, nHep::V, nHepp::V,
                                         nHm::V, nH2p::V, nLi::V, nLip::V, nD::V, nDp::V, nHD::V, n_n::V,
                                         hi::HeavyIons{V}, pairs::Bool, coulomb::Bool, hs::Bool, par::HSPar) where {V}
    return _eos_nonlte_base_terms(ρ, T, nH2, nH, nHp, nHe, nHep, nHepp, nHm, nH2p, nLi, nLip, nD, nDp, nHD, n_n, hi, pairs, coulomb, hs, par)
end

@noinline function _eos_nonlte_base_terms(ρ::V, T::V, nH2::V, nH::V, nHp::V, nHe::V, nHep::V, nHepp::V,
                                nHm::V, nH2p::V, nLi::V, nLip::V, nD::V, nDp::V, nHD::V, n_n::V,
                                hi::HeavyIons{V}, pairs::Bool, coulomb::Bool, hs::Bool, par::HSPar) where {V}
    kT = K_BOLTZ * T
    n_heavy = nH2 + nH + nHp + nHe + nHep + nHepp + nHm + nH2p + nLi + nLip + nD + nDp + nHD + n_n + hi.n_I
    E_heavy = (1.5 * (n_heavy - nH2p) + 2.5 * nH2p) * kT +
              nH2 * E0_H2 + nH * E0_H + nHp * E0_HP + nHm * E0_HM + nH2p * E0_H2P +
              nHe * E0_HE + nHep * E0_HEP + nHepp * E0_HEPP +
              nLi * E0_LI + nLip * E0_LIP + nD * E0_D + nDp * E0_DP + nHD * E0_HD +
              hi.e_ion_I
    n_extra1 = nH2p + nLip + nDp
    ne = nHp + nHep + 2.0 * nHepp + n_extra1 - nHm + hi.ne_I
    ne_pos = pval(ne) > 0.0 ? ne : zero(ne)
    nc = ne_pos + nH + nH2 + nHe + nHep + nD + nHD + (hi.active ? hi.n_I : zero(ne))
    p_ub = hi.active ? (kT * nc * hi.v_ub_I) : zero(n_heavy * kT)
    if pval(nH2 + nHD) > 0.0
        e2, u2 = _h2_ep(T, nc; par)
        E_heavy += (nH2 + nHD) * e2
        p_ub    += (nH2 + nHD) * u2 * kT
    end
    has_nD = pval(nD) > 0.0
    nD_e1 = zero(V); nD_u1_kT = zero(V)
    if has_nD
        e1, u1 = _atom_ep(HI_DATA, T, nc, par.α_ub_H^3)
        nD_e1    = nD * e1
        nD_u1_kT = nD * u1 * kT
    end
    n_heavy_kT = n_heavy * kT
    Pe, Ee = electron_pe(ne_pos, T; pairs)
    n_neut_hs = nH2 + nH + nHe + nD + nHD
    has_ex = (coulomb && pval(ne_pos) > 0.0) || (hs && pval(n_neut_hs) > 0.0)
    dp_ex = zero(V); dE_ex = zero(V)
    if has_ex
        λ_s = _sdual_var(Val(2), one(V), 1)
        t_s = _sdual_var(Val(2), T, 2)
        fc = (coulomb && pval(ne_pos) > 0.0) ?
            f_coulomb(λ_s * ne_pos, λ_s * nHp, λ_s * nHep, λ_s * nHepp,
                      scale_heavy_ions(hi, λ_s), t_s; n_extra1 = λ_s * n_extra1) : zero(SDual{2,V})
        fh = (hs && pval(n_neut_hs) > 0.0) ?
            f_hs_bmcsl(λ_s * (nH2 + nHD), λ_s * (nH + nD), λ_s * nHe, λ_s * (nHp + nDp),
                       λ_s * nHep, λ_s * nHepp, t_s; par) : zero(SDual{2,V})
        f_s = fc + fh
        dp_ex = f_s.d[1] - f_s.v
        dE_ex = f_s.v - T * f_s.d[2]
    end
    return (E_heavy, p_ub, has_nD, nD_e1, nD_u1_kT, n_heavy_kT, Pe, Ee, has_ex, dp_ex, dE_ex)
end

function eos_nonlte_dens(ρ, T, nH2, nH, nHp, nHe, nHep, nHepp;
                         nHm = zero(ρ), nH2p = zero(ρ), nLi = zero(ρ), nLip = zero(ρ),
                         nD = zero(ρ), nDp = zero(ρ), nHD = zero(ρ), n_n = zero(ρ),
                         hi::HeavyIons = empty_heavy_ions(promote_type(typeof(ρ), typeof(T), Float64)),
                         pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                         par::HSPar = DEFAULT_HSPAR,
                         cr_E_exc = nothing, cr_P_ub = nothing)
    if cr_E_exc !== nothing && cr_P_ub !== nothing
        S_out = promote_type(typeof(ρ), typeof(T), typeof(nH2), typeof(nH), typeof(nHp), typeof(nHe),
                             typeof(nHep), typeof(nHepp), typeof(nHm), typeof(nH2p), typeof(nLi), typeof(nLip),
                             typeof(nD), typeof(nDp), typeof(nHD), typeof(n_n), typeof(hi.n_I),
                             typeof(cr_E_exc), typeof(cr_P_ub), Float64)
        if S_out <: ForwardDiff.Dual && _allfinite(cr_E_exc) && _allfinite(cr_P_ub)
            ρS = convert(S_out, ρ); TS = convert(S_out, T)
            sp8 = (convert(S_out, nH2), convert(S_out, nH), convert(S_out, nHp), convert(S_out, nHe),
                   convert(S_out, nHep), convert(S_out, nHepp))
            ex8 = (convert(S_out, nHm), convert(S_out, nH2p), convert(S_out, nLi), convert(S_out, nLip),
                   convert(S_out, nD), convert(S_out, nDp), convert(S_out, nHD), convert(S_out, n_n))
            if _outer_const(ρS) && _outer_const(TS) && all(_outer_const, sp8) && all(_outer_const, ex8) && _hi_outer_const(S_out, hi)
                V = ForwardDiff.valtype(S_out)
                ρV = ForwardDiff.value(ρS); TV = ForwardDiff.value(TS)
                hiV = _hi_value(V, _lift_hi_maybe(S_out, hi))
                bt = _eos_nonlte_base_cached(ρV, TV,
                                             map(ForwardDiff.value, sp8)...,
                                             map(ForwardDiff.value, ex8)...,
                                             hiV, pairs, coulomb, hs, par)
                E_h, p_u, has_nD, nD_e1, nD_u1_kT, nh_kT, Pe_v, Ee_v, has_ex, dp_ex, dE_ex = bt
                E_heavy = _lift_zero_outer(S_out, E_h) + convert(S_out, cr_E_exc)
                p_ub    = _lift_zero_outer(S_out, p_u) + convert(S_out, cr_P_ub)
                if has_nD
                    E_heavy += _lift_zero_outer(S_out, nD_e1)
                    p_ub    += _lift_zero_outer(S_out, nD_u1_kT)
                end
                p = _lift_zero_outer(S_out, nh_kT) + p_ub
                E = E_heavy
                p += _lift_zero_outer(S_out, Pe_v); E += _lift_zero_outer(S_out, Ee_v)
                if has_ex
                    p += _lift_zero_outer(S_out, dp_ex)
                    E += _lift_zero_outer(S_out, dE_ex)
                end
                return E / _lift_zero_outer(S_out, ρV), p
            end
            if ForwardDiff.valtype(S_out) <: ForwardDiff.Dual &&
               _val_const(ρS) && _val_const(TS) && all(_val_const, sp8) && all(_val_const, ex8) && _hi_val_const(S_out, hi)
                ρ1 = _strip_val_layer(ρS); T1 = _strip_val_layer(TS)
                hi1 = _hi_strip_val_layer(S_out, hi)
                bt = _eos_nonlte_base_cached(ρ1, T1,
                                             map(_strip_val_layer, sp8)...,
                                             map(_strip_val_layer, ex8)...,
                                             hi1, pairs, coulomb, hs, par)
                E_h, p_u, has_nD, nD_e1, nD_u1_kT, nh_kT, Pe_v, Ee_v, has_ex, dp_ex, dE_ex = bt
                E_heavy = _embed_val_layer(S_out, E_h) + convert(S_out, cr_E_exc)
                p_ub    = _embed_val_layer(S_out, p_u) + convert(S_out, cr_P_ub)
                if has_nD
                    E_heavy += _embed_val_layer(S_out, nD_e1)
                    p_ub    += _embed_val_layer(S_out, nD_u1_kT)
                end
                p = _embed_val_layer(S_out, nh_kT) + p_ub
                E = E_heavy
                p += _embed_val_layer(S_out, Pe_v); E += _embed_val_layer(S_out, Ee_v)
                if has_ex
                    p += _embed_val_layer(S_out, dp_ex)
                    E += _embed_val_layer(S_out, dE_ex)
                end
                return E / _embed_val_layer(S_out, ρ1), p
            end
        end
    end
    kT = K_BOLTZ * T
    n_heavy = nH2 + nH + nHp + nHe + nHep + nHepp + nHm + nH2p + nLi + nLip + nD + nDp + nHD + n_n + hi.n_I
    E_heavy = (1.5 * (n_heavy - nH2p) + 2.5 * nH2p) * kT +
              nH2 * E0_H2 + nH * E0_H + nHp * E0_HP + nHm * E0_HM + nH2p * E0_H2P +
              nHe * E0_HE + nHep * E0_HEP + nHepp * E0_HEPP +
              nLi * E0_LI + nLip * E0_LIP + nD * E0_D + nDp * E0_DP + nHD * E0_HD +
              hi.e_ion_I
    n_extra1 = nH2p + nLip + nDp
    ne = nHp + nHep + 2.0 * nHepp + n_extra1 - nHm + hi.ne_I
    ne_pos = pval(ne) > 0.0 ? ne : zero(ne)
    nc = ne_pos + nH + nH2 + nHe + nHep + nD + nHD + (hi.active ? hi.n_I : zero(ne))

    p_ub = hi.active ? (kT * nc * hi.v_ub_I) : zero(n_heavy * kT)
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
    eos_full_ion(ρ, T, X, Y, Z=0.0; ...) -> (u, p)

Fully-ionized primordial (`Z == 0`) continuation of `f_total` used solely by `LteCache`
above `log10(T) ≥ 6.6` or `log10(ρ) ≥ 2.0` where H and He are 100% ionized.
Fails loudly for `Z != 0`: metal-bearing compositions must use `eos_lte` or `eos_lte_nuc`.
"""
function eos_full_ion(ρ, T, X::Float64, Y::Float64, Z::Float64 = 0.0;
                      pairs::Bool = true, coulomb::Bool = true, par::HSPar = DEFAULT_HSPAR)
    Z == 0.0 || error("FreeEnergyEOS.eos_full_ion is restricted to primordial Z=0; use eos_lte or eos_lte_nuc for metals (Z=$Z)")
    z = zero(ρ)
    nHp   = ρ * X / M_H
    nHepp = ρ * Y / M_HE
    return eos_nonlte_dens(ρ, T, z, z, nHp, z, z, nHepp; pairs, coulomb, hs = false, par)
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

export EOSConvergenceError, DEFAULT_HSPAR, HSPar, MetalAtomData, METAL_BY_Z, HeavyIons, GasComp,
       empty_heavy_ions, eval_metal_stages, metal_comp_from_nuc, metal_comp_from_z, metal_ions_fixed_hhe,
       HI_DATA, HEI_DATA, HEII_DATA, H2_BOUND_LEVELS,
       u_offset, lnZ_atom, lnZ_H2, potekhin_ln_w_ratio,
       f_ii_pc00, f_ie_pc00, f_ee_ksdt, f_coulomb, f_hs_bmcsl,
       f_total, f_excess_7, delta_mu_ex_7,
       equilibrate, equilibrate_comp, eos_lte, eos_lte_up, eos_lte_nuc, eos_lte_nuc_full,
       EosLteNucPrecomp, precomp_eos_lte_nuc,
       eos_nonlte_dens, eos_full_ion, thermo_from_up

end # module FreeEnergyEOS
