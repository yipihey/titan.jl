"""
Unified, Maxwell-consistent analytical Helmholtz free-energy EOS for Titan.jl v2.

Covers primordial and metal-enriched astrophysical gas across
`ρ = 10⁻²⁴ … 10⁸ g cm⁻³`, `T = 10 … 10¹⁰ K`, and arbitrary composition `(X, Y, Z)` or
full nuclear abundance vectors `Y_nuc` (H, He, C, N, O, Ne, Mg, Si, …, ⁵⁶Ni):

    f_tot(T, {n_i}) = f_id,heavy + f_int+ub + f_id,e± + f_Coul + f_HS + f_rep   [erg cm⁻³]

Key properties:
- Single source of truth for both non-LTE kinetics (`delta_mu_ex`) and LTE equilibrium
  (`eos_lte`, `eos_full_ion`, `LteCache`), guaranteeing zero jump in the non-LTE → LTE limit.
- Spectrum selection is explicit. Verified external levels are published once and shared read-only.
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

include("MetalIonization.jl")
include("Helmholtz.jl")
include("Equilibrium.jl")
include("EquilibriumLifts.jl")
include("NonLTE.jl")
export EOSConvergenceError, DEFAULT_HSPAR, HSPar, MetalAtomData, METAL_BY_Z, HeavyIons, GasComp,
       METAL_Z_TRACE_LO, METAL_Z_TRACE_HI,
       empty_heavy_ions, eval_metal_stages, metal_comp_from_nuc, metal_comp_from_z, metal_ions_fixed_hhe,
       HI_DATA, HEI_DATA, HEII_DATA, H2_BOUND_LEVELS,
       u_offset, lnZ_atom, lnZ_H2, potekhin_ln_w_ratio,
       f_ii_pc00, f_ie_pc00, f_ee_ksdt, f_coulomb, f_hs_bmcsl,
       f_total, f_excess_7, delta_mu_ex_7,
       equilibrate, equilibrate_comp, eos_lte, eos_lte_up, eos_lte_nuc, eos_lte_nuc_full,
       EosLteNucPrecomp, precomp_eos_lte_nuc,
       eos_nonlte_dens, eos_full_ion, thermo_from_up

end # module FreeEnergyEOS
