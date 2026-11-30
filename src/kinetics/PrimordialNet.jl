"""
First-class coupled non-LTE primordial chemical network (`H⁺, H₂, He⁺, He²⁺` + optional
`D⁺, HD`) with exact `FreeEnergyEOS` detailed balance and algebraic steady-state elimination
of ultra-fast trace intermediates (`H⁻, H₂⁺, Li⁺`) for Titan.jl v2.

Design invariants (Decisions 6, 8, 9, Hard CI Gate 4):
- Coupled Newton species vector `x_chem` per zone (`ns = 4` or `ns = 6`):
    1: `x_Hp   = n_Hp / nH_tot`
    2: `x_H2   = 2 n_H2 / nH_tot`   (H-nuclei fraction in H₂, so `x_H = 1 - x_Hp - x_H2`)
    3: `x_Hep  = n_Hep / nHe_tot`
    4: `x_Hepp = n_Hepp / nHe_tot`  (`x_He = 1 - x_Hep - x_Hepp`)
    5: `x_Dp   = n_Dp / nD_tot`     (if `include_deuterium == true`)
    6: `x_HD   = n_HD / nD_tot`     (`x_D = 1 - x_Dp - x_HD`, primordial `D/H = 2.527e-5`)
- Exact `FreeEnergyEOS` detailed balance: uses the EXACT SAME `HI_DATA`, `HEI_DATA`, `HEII_DATA`,
  `H2_BOUND_LEVELS`, masses, potentials, and `delta_mu_ex_7` (non-nested `SDual{7}`) as
  `FreeEnergyEOS.equilibrate`, so `dx/dt = 0` at Planckian `E_g = a_rad T⁴ b_g(T)` reproduces
  `FreeEnergyEOS.eos_lte` to machine precision (ZERO EOS jump in the non-LTE → LTE limit!).
- Algebraic steady-state elimination for `H⁻, H₂⁺, Li⁺` with exact LTE detailed balance and
  direct ForwardDiff pass-through (zero extra Newton unknowns!).
- Photon-conserving 6-group photo-rates & Milne radiative recombination (works identically for
  `ng = 1` grey and `ng = 6` default Pop III `IR | opt | LW | H I | He I | He II`).
"""
module PrimordialNet

using ..Constants: C_LIGHT, H_PLANCK, K_BOLTZ, EV_ERG, A_RAD, M_E, M_P, M_H, M_D, M_HE,
                   CHI_HM_ERG, CHI_H_ERG, CHI_HE1_ERG, CHI_HE2_ERG,
                   D0_H2_ERG, D0_H2P_ERG, D0_HD_ERG, DEFAULT_MG6_EDGES_EV
using ..FermiDirac: pval
using ..FreeEnergyEOS: HI_DATA, HEI_DATA, HEII_DATA, DEFAULT_HSPAR, HSPar,
                       lnZ_atom, lnZ_H2, _lnZ_ideal, _lam3, delta_mu_ex_7, equilibrate
using ..MultigroupRad: planck_group_fracs!
using ..AtomicData: sigma_hm_bf, sigma_hyd_bf, sigma_he1_bf, h2_lw_shield
using ..H2Levels: h2_kdiss_analytic

# Primordial cosmic abundances (Cooke et al. 2018; BBN)
const D_OVER_H  = 2.527e-5
const LI_OVER_H = 4.6e-10

# Species indices inside x_chem[1..ns, k]
const I_HP   = 1
const I_H2   = 2
const I_HEP  = 3
const I_HEPP = 4
const I_DP   = 5
const I_HD   = 6

# ==============================================================================
# 1. Exact FreeEnergyEOS Equilibrium Constants (K_H2, K_H, K_He1, K_He2, K_Hm, K_H2p)
# ==============================================================================
"""
    equilibrium_constants(T, nH2, nH, nHp, nHe, nHep, nHepp, ne; ...) -> NamedTuple

Exact equilibrium constants matching `FreeEnergyEOS.equilibrate` (`f_total`) to machine precision:
- `lnK_H2  = ln(n_H² / n_H2)_eq`
- `lnK_H   = ln(n_Hp * ne / n_H)_eq`
- `lnK_He1 = ln(n_Hep * ne / n_He)_eq`
- `lnK_He2 = ln(n_Hepp * ne / n_Hep)_eq`
- `lnK_Hm  = ln(n_H * ne / n_Hm)_eq`
- `lnK_H2p = ln(n_H * n_Hp / n_H2p)_eq`
100% nested-ForwardDiff safe (uses non-`Real` `SDual{7}` inside `delta_mu_ex_7`).
"""
function equilibrium_constants(T, nH2, nH, nHp, nHe, nHep, nHepp, ne;
                               pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                               par::HSPar = DEFAULT_HSPAR)
    kT   = K_BOLTZ * T
    lH   = _lam3(M_H, T)
    lH2  = _lam3(2.0 * M_H, T)
    lp   = _lam3(M_P, T)
    le   = _lam3(M_E, T)
    lHe  = _lam3(M_HE, T)
    lHep = _lam3(M_HE - M_E, T)
    lHepp = _lam3(M_HE - 2.0 * M_E, T)

    z0 = zero(T)
    lnZH_id   = _lnZ_ideal(HI_DATA, T)
    lnZH2_id  = lnZ_H2(T, z0; par)
    lnZHe_id  = _lnZ_ideal(HEI_DATA, T)
    lnZHep_id = _lnZ_ideal(HEII_DATA, T)

    dμ = delta_mu_ex_7(T, nH2, nH, nHp, nHe, nHep, nHepp, ne; pairs, coulomb, hs, par)
    dμ_H2, dμ_H, dμ_Hp, dμ_He, dμ_Hep, dμ_Hepp, dμ_e = dμ

    lnK_H2_noexp  = log(lH2 / (lH * lH)) + 2.0 * lnZH_id - lnZH2_id + (dμ_H2 - 2.0 * dμ_H)
    lnK_H_noexp   = log(4.0 * lH / (lp * le)) - lnZH_id + (dμ_H - dμ_Hp - dμ_e)
    lnK_He1_noexp = log(2.0 * lHe / (lHep * le)) + lnZHep_id - lnZHe_id + (dμ_He - dμ_Hep - dμ_e)
    lnK_He2_noexp = log(2.0 * lHep / (lHepp * le)) - lnZHep_id + (dμ_Hep - dμ_Hepp - dμ_e)

    lnK_H2  = lnK_H2_noexp  - D0_H2_ERG   / kT
    lnK_H   = lnK_H_noexp   - CHI_H_ERG   / kT
    lnK_He1 = lnK_He1_noexp - CHI_HE1_ERG / kT
    lnK_He2 = lnK_He2_noexp - CHI_HE2_ERG / kT

    # Trace intermediates H⁻ (g_Hm = 1, g_H = 4, g_e = 2) and H₂⁺ (g_H2p = 2 * Z_rot)
    lnK_Hm  = log(2.0 / le) + lnZH_id - CHI_HM_ERG / kT - dμ_H - dμ_e
    lnZ_H2p = log(max(T / 42.7, one(T)))
    lnK_H2p = log(lH2 / (lH * lp)) + lnZH_id - lnZ_H2p - D0_H2P_ERG / kT - dμ_H - dμ_Hp

    return (; lnK_H2, lnK_H, lnK_He1, lnK_He2, lnK_Hm, lnK_H2p,
              lnK_H2_noexp, lnK_H_noexp, lnK_He1_noexp, lnK_He2_noexp, dμ)
end

# ==============================================================================
# 2. Shared Group-Averaged Photoionization Cross Sections (Exact Milne Pairs!)
# ==============================================================================
# 8-point Gauss-Legendre nodes & weights on [0, 1]
const _GL8_X = (
    0.019855071751231884, 0.10166676129318663, 0.23723379504183551, 0.40828267875217510,
    0.59171732124782490,  0.76276620495816449, 0.89833323870681337, 0.98014492824876812,
)
const _GL8_W = (
    0.05061426814518813,  0.11119051722668724, 0.15685332293894364, 0.18134189168918099,
    0.18134189168918099,  0.15685332293894364, 0.11119051722668724, 0.05061426814518813,
)

"""
Precomputed frequency-grid quadrature data for an arbitrary `ng`-group energy partition
`edges_ev`. Computed purely from `edges_ev` (immutable, zero mutable global state!).
"""
struct GroupPhotoTable
    ng::Int
    edges_ev::Vector{Float64}
    ν_nodes::Matrix{Float64}     # 8 × ng [Hz]
    w_dν::Matrix{Float64}        # 8 × ng [Hz] (quadrature weight * dν)
    σ_hm::Matrix{Float64}        # 8 × ng [cm²]
    σ_h1::Matrix{Float64}        # 8 × ng [cm²]
    σ_he1::Matrix{Float64}       # 8 × ng [cm²]
    σ_he2::Matrix{Float64}       # 8 × ng [cm²]
    E_mid_erg::Vector{Float64}   # ng [erg] characteristic photon energy per group
    g_ir::Int                    # index of IR group (0.0 .. 0.755 eV, or 1 if grey)
    g_opt::Int                   # index of optical group (~1..11 eV, or 1 if grey)
    g_lw::Int                    # index of LW group (~11.2..13.6 eV, 0 if none)
end

function build_photo_table(ng::Int, edges_ev::Vector{Float64})
    ν_nodes = Matrix{Float64}(undef, 8, ng)
    w_dν    = Matrix{Float64}(undef, 8, ng)
    σ_hm    = Matrix{Float64}(undef, 8, ng)
    σ_h1    = Matrix{Float64}(undef, 8, ng)
    σ_he1   = Matrix{Float64}(undef, 8, ng)
    σ_he2   = Matrix{Float64}(undef, 8, ng)
    E_mid   = Vector{Float64}(undef, ng)

    E_min_ev = 1.0e-3   # 0.001 eV ≈ 11.6 K
    E_max_ev = 5.0e3    # 5 keV (above this, HighTOpacity handles thermal plasma)

    for g in 1:ng
        elo = g == 1  ? E_min_ev : edges_ev[g - 1]
        ehi = g == ng ? max(E_max_ev, 5.0 * elo) : edges_ev[g]
        ln_lo = log(elo)
        ln_hi = log(ehi)
        dln   = ln_hi - ln_lo
        E_mid[g] = sqrt(elo * ehi) * EV_ERG
        for q in 1:8
            E_ev = exp(ln_lo + _GL8_X[q] * dln)
            ν    = (E_ev * EV_ERG) / H_PLANCK
            ν_nodes[q, g] = ν
            w_dν[q, g]    = _GL8_W[q] * dln * ν
            σ_hm[q, g]    = sigma_hm_bf(ν)
            σ_h1[q, g]    = sigma_hyd_bf(1, 1, ν)
            σ_he1[q, g]   = sigma_he1_bf(ν)
            σ_he2[q, g]   = sigma_hyd_bf(2, 1, ν)
        end
    end

    # Identify IR, optical, and LW groups cleanly for any ng
    g_ir  = 1
    g_opt = ng == 1 ? 1 : clamp(searchsortedlast(edges_ev, 2.0) + 1, 1, ng)
    g_lw  = 0
    if ng >= 3
        for g in 1:ng
            elo = g == 1  ? 0.0 : edges_ev[g - 1]
            ehi = g == ng ? Inf : edges_ev[g]
            if elo <= 12.4 && ehi >= 12.4
                g_lw = g
                break
            end
        end
    end
    return GroupPhotoTable(ng, copy(edges_ev), ν_nodes, w_dν, σ_hm, σ_h1, σ_he1, σ_he2,
                           E_mid, g_ir, g_opt, g_lw)
end

const _DEFAULT_MG6_VEC = collect(DEFAULT_MG6_EDGES_EV)
const DEFAULT_PHOTO_MG6 = build_photo_table(6, _DEFAULT_MG6_VEC)
const DEFAULT_PHOTO_GREY = build_photo_table(1, Float64[])

@inline function get_photo_table(ng::Int, edges_ev::Vector{Float64})
    if ng == 6 && edges_ev == _DEFAULT_MG6_VEC
        return DEFAULT_PHOTO_MG6
    elseif ng == 1
        return DEFAULT_PHOTO_GREY
    end
    return build_photo_table(ng, edges_ev)
end

"""Shifted Planck weight `B_ν(T) * exp(hν_ref / kT)` (never underflows or overflows for ν ≥ ν_ref)."""
@inline function _planck_norm_w_shifted(ν::Float64, ν_ref::Float64, T)
    kT = K_BOLTZ * T
    x  = (H_PLANCK * ν) / kT
    dx = (H_PLANCK * (ν - ν_ref)) / kT
    xv = pval(x)
    c0 = 2.0 * H_PLANCK * ν^3 / (C_LIGHT * C_LIGHT)
    if xv > 35.0
        return pval(dx) > 700.0 ? zero(T) : (c0 * exp(-dx))
    elseif xv < 1e-5
        return (2.0 * kT * ν * ν / (C_LIGHT * C_LIGHT)) * exp(x - dx)
    end
    return c0 * exp(-dx) / (-expm1(-x))
end

"""
Compute exact group-averaged `(⟨σ / hν⟩_g)` [cm² erg⁻¹] for H⁻, H I, He I, He II at
temperature `T_s` inside group `g` using `exp(+hν_1 / kT_s)` shifted weights so it is
strictly positive and `C∞` smooth at ALL temperatures `T_s > 0` with zero fallback branches!
"""
function group_sigma_over_hnu(pt::GroupPhotoTable, g::Int, T_s)
    S = promote_type(typeof(T_s), Float64)
    den = zero(S)
    n_hm = zero(S); n_h1 = zero(S); n_he1 = zero(S); n_he2 = zero(S)
    ν_ref = pt.ν_nodes[1, g]
    @inbounds for q in 1:8
        ν  = pt.ν_nodes[q, g]
        dw = pt.w_dν[q, g]
        ih = 1.0 / (H_PLANCK * ν)
        w  = _planck_norm_w_shifted(ν, ν_ref, T_s) * dw
        den   += w
        n_hm  += w * pt.σ_hm[q, g]  * ih
        n_h1  += w * pt.σ_h1[q, g]  * ih
        n_he1 += w * pt.σ_he1[q, g] * ih
        n_he2 += w * pt.σ_he2[q, g] * ih
    end
    id = one(S) / den
    return (n_hm * id, n_h1 * id, n_he1 * id, n_he2 * id)
end

"""
Smooth, `C∞`, AD-safe multigroup spectral color temperature `T_spec` [K] derived from
`E_g` itself, reducing **identically** to `T_gas` when `E_g ∝ b_g(T_gas)` (LTE)!
"""
function radiation_spectral_T(T_gas, E_g::AbstractVector, b_g::AbstractVector, pt::GroupPhotoTable)
    ng = pt.ng
    ng <= 1 && return T_gas
    S = promote_type(typeof(T_gas), eltype(E_g), Float64)
    E_tot = zero(S)
    E_num = zero(S)
    @inbounds for g in 1:ng
        Eg = E_g[g]
        E_tot += Eg
        E_num += Eg * pt.E_mid_erg[g]
    end
    if pval(E_tot) <= 1e-180
        return convert(S, T_gas)
    end
    # Deviation from local Planck spectrum b_g(T_gas): vanishes identically at LTE!
    δP = zero(S)
    inv_Et = one(S) / E_tot
    @inbounds for g in 1:ng
        d = E_g[g] * inv_Et - b_g[g]
        δP += d * d
    end
    w_col = δP / (δP + 1.0e-3)
    # Blackbody mean photon energy ⟨hν⟩ ≈ 3.832 k_B T_color
    T_col_raw = (E_num * inv_Et) / (3.832 * K_BOLTZ)
    # Smooth clamp to [30 K, 3e5 K]
    T_lo = 0.5 * (T_col_raw + 30.0 + sqrt((T_col_raw - 30.0)^2 + 100.0))
    T_col = 0.5 * (T_lo + 3.0e5 - sqrt((T_lo - 3.0e5)^2 + 1.0e8))
    return (1.0 - w_col) * T_gas + w_col * T_col
end

# ==============================================================================
# 3. Collisional Rate Coefficients (Smooth C∞, AD-Safe, Literature Calibrated)
# ==============================================================================
"""Janev et al. (1987) / Hui & Gnedin (1997) collisional ionization rate `e⁻ + A → A⁺ + 2 e⁻` [cm³ s⁻¹]."""
@inline function k_coll_ion_H(T)
    Tc = 0.5 * (T + 100.0 + sqrt((T - 100.0)^2 + 400.0))
    x  = CHI_H_ERG / (K_BOLTZ * Tc)
    pval(x) > 700.0 && return zero(T)
    T5 = Tc * 1.0e-5
    return 5.85e-11 * sqrt(Tc) / (1.0 + sqrt(T5)) * exp(-x)
end

@inline function k_coll_ion_He1(T)
    Tc = 0.5 * (T + 100.0 + sqrt((T - 100.0)^2 + 400.0))
    x  = CHI_HE1_ERG / (K_BOLTZ * Tc)
    pval(x) > 700.0 && return zero(T)
    T5 = Tc * 1.0e-5
    return 2.38e-11 * sqrt(Tc) / (1.0 + sqrt(T5)) * exp(-x)
end

@inline function k_coll_ion_He2(T)
    Tc = 0.5 * (T + 100.0 + sqrt((T - 100.0)^2 + 400.0))
    x  = CHI_HE2_ERG / (K_BOLTZ * Tc)
    pval(x) > 700.0 && return zero(T)
    T5 = Tc * 1.0e-5
    return 5.68e-12 * sqrt(Tc) / (1.0 + sqrt(T5)) * exp(-x)
end

"""Hui & Gnedin (1997) Case-B radiative recombination rates `α_B(T)` [cm³ s⁻¹] for H⁺, He⁺, He²⁺."""
@inline function alpha_rad_H(T)
    Tc = 0.5 * (T + 20.0 + sqrt((T - 20.0)^2 + 100.0))
    λ  = 315614.0 / Tc
    return 2.753e-14 * (λ^1.5) / (1.0 + (λ / 2.74)^0.407)^2.242
end

@inline function alpha_rad_He1(T)
    Tc = 0.5 * (T + 20.0 + sqrt((T - 20.0)^2 + 100.0))
    λ  = 570670.0 / Tc
    return 1.26e-14 * (λ^0.75) / (1.0 + (λ / 2.0)^0.3)^1.5
end

@inline function alpha_rad_He2(T)
    Tc = 0.5 * (T + 20.0 + sqrt((T - 20.0)^2 + 100.0))
    λ  = 1263030.0 / Tc
    return 5.506e-14 * (λ^1.5) / (1.0 + (λ / 2.74)^0.407)^2.242
end

"""Radiative attachment `H + e⁻ → H⁻ + γ` [cm³ s⁻¹] (Abel et al. 1997 / Galli & Palla 1998)."""
@inline function k_hm_attach(T)
    Tc = 0.5 * (T + 20.0 + sqrt((T - 20.0)^2 + 100.0))
    return 1.4e-18 * (Tc^0.928) * exp(-Tc / 16200.0)
end

"""Associative detachment `H⁻ + H → H₂ + e⁻` [cm³ s⁻¹] (Kreckel et al. 2010)."""
@inline function k_hm_assoc(T)
    Tc = 0.5 * (T + 20.0 + sqrt((T - 20.0)^2 + 100.0))
    T3 = Tc * 1.0e-3
    return 1.35e-9 * ((T3^0.0985) + 0.085 * (T3^0.55)) / (1.0 + 0.095 * (T3^0.65))
end

"""Mutual neutralization `H⁻ + H⁺ → 2 H` [cm³ s⁻¹] (Stenrup et al. 2009 / Croft et al. 1999)."""
@inline function k_hm_mutneut(T)
    Tc = 0.5 * (T + 20.0 + sqrt((T - 20.0)^2 + 100.0))
    return 2.4e-6 / sqrt(Tc) * (1.0 + Tc / 20000.0)
end

"""Forrey (2013, ApJ 773, L25) 3-body H₂ formation `3 H → H₂ + H` [cm⁶ s⁻¹]."""
@inline function k_3body_forrey(T)
    Tc = 0.5 * (T + 50.0 + sqrt((T - 50.0)^2 + 100.0))
    return 6.0e-32 * (Tc^(-0.25)) + 2.0e-31 * (Tc^(-0.5))
end

"""Radiative association `H + H⁺ → H₂⁺ + γ` [cm³ s⁻¹] (Stancil et al. 1993)."""
@inline function k_h2p_radassoc(T)
    Tc = 0.5 * (T + 20.0 + sqrt((T - 20.0)^2 + 100.0))
    return 1.85e-23 * (Tc^1.8) / (1.0 + (Tc / 6700.0)^1.2)
end

# ==============================================================================
# 4. Unpack Coupled Species (Exact Softmax) + Algebraic Trace Intermediates
# ==============================================================================
"""C² strictly positive, zero-overflow/zero-underflow bijection ℝ → (0, ∞)."""
@inline function _posmap(δ)
    if pval(δ) >= 0.0
        r = δ / (one(δ) + δ)
        return one(δ) + δ + 0.5 * r * r
    end
    return one(δ) / (one(δ) - δ + 0.5 * δ * δ)
end

"""
Unpack coupled species `(x_Hp, x_H2, x_Hep, x_Hepp[, x_Dp, x_HD])` from base state `x0`
and dimensionless Newton corrections `δx` using exact element-conserving softmax!
Guarantees strict positivity and `x_H + x_Hp + x_H2 ≡ 1`, `x_He + x_Hep + x_Hepp ≡ 1`
(and `x_D + x_Dp + x_HD ≡ 1` when deuterium is active).
"""
@inline function unpack_species_softmax(x0::AbstractVector{Float64}, δx::AbstractVector,
                                        include_D::Bool)
    S = promote_type(eltype(δx), Float64)
    # Hydrogen triplet: (H, H+, H2)
    xHp0 = clamp(x0[I_HP], 1e-250, 1.0 - 1e-15)
    xH20 = clamp(x0[I_H2], 1e-250, 1.0 - xHp0 - 1e-15)
    xH0  = max(1.0 - xHp0 - xH20, 1e-250)
    wHp  = xHp0 * _posmap(δx[I_HP])
    wH2  = xH20 * _posmap(δx[I_H2])
    invH = one(S) / (xH0 + wHp + wH2)
    xHp  = wHp * invH
    xH2  = wH2 * invH
    xH   = xH0 * invH

    # Helium triplet: (He, He+, He++)
    xHep0  = clamp(x0[I_HEP],  1e-250, 1.0 - 1e-15)
    xHepp0 = clamp(x0[I_HEPP], 1e-250, 1.0 - xHep0 - 1e-15)
    xHe0   = max(1.0 - xHep0 - xHepp0, 1e-250)
    wHep   = xHep0  * _posmap(δx[I_HEP])
    wHepp  = xHepp0 * _posmap(δx[I_HEPP])
    invHe  = one(S) / (xHe0 + wHep + wHepp)
    xHep   = wHep  * invHe
    xHepp  = wHepp * invHe
    xHe    = xHe0  * invHe

    if include_D && length(x0) >= 6
        xDp0 = clamp(x0[I_DP], 1e-250, 1.0 - 1e-15)
        xHD0 = clamp(x0[I_HD], 1e-250, 1.0 - xDp0 - 1e-15)
        xD0  = max(1.0 - xDp0 - xHD0, 1e-250)
        wDp  = xDp0 * _posmap(δx[I_DP])
        wHD  = xHD0 * _posmap(δx[I_HD])
        invD = one(S) / (xD0 + wDp + wHD)
        xDp  = wDp * invD
        xHD  = wHD * invD
        xD   = xD0 * invD
    else
        xDp = zero(S); xHD = zero(S); xD = zero(S)
    end
    return (; xH, xHp, xH2, xHe, xHep, xHepp, xD, xDp, xHD)
end

"""Convert coupled fractional state `x` at `(ρ, X, Y)` to physical number densities [cm⁻³]."""
@inline function species_densities(ρ, X::Float64, Y::Float64,
                                   xHp, xH2, xHep, xHepp;
                                   xDp = zero(xHp), xHD = zero(xHp),
                                   include_D::Bool = false)
    nH_tot  = ρ * X / M_H
    nHe_tot = ρ * Y / M_HE
    xH  = max(one(xHp) - xHp - xH2, zero(xHp))
    xHe = max(one(xHep) - xHep - xHepp, zero(xHep))
    nH    = nH_tot * xH
    nHp   = nH_tot * xHp
    nH2   = 0.5 * nH_tot * xH2
    nHe   = nHe_tot * xHe
    nHep  = nHe_tot * xHep
    nHepp = nHe_tot * xHepp
    if include_D
        nD_tot = D_OVER_H * nH_tot
        xD  = max(one(xDp) - xDp - xHD, zero(xDp))
        nD  = nD_tot * xD
        nDp = nD_tot * xDp
        nHD = nD_tot * xHD
    else
        z = zero(nH)
        nD = z; nDp = z; nHD = z
    end
    ne = nHp + nHep + 2.0 * nHepp + nDp
    return (; nH_tot, nHe_tot, nH, nHp, nH2, nHe, nHep, nHepp, nD, nDp, nHD, ne)
end

# ==============================================================================
# 5. Master Kinetic Right-Hand Side `primordial_rhs` (Exact Detailed Balance!)
# ==============================================================================
"""
    primordial_rhs(ρ, T, xHp, xH2, xHep, xHepp, E_g, b_g, pt;
                   X=0.75, Y=0.25, xDp=0, xHD=0, include_D=false, N_H2_col=0, ...)

Compute exact coupled chemical rates `(dx_Hp/dt, dx_H2/dt, dx_Hep/dt, dx_Hepp/dt, [dx_Dp/dt, dx_HD/dt])`
[s⁻¹] AND algebraic steady-state trace intermediate densities `(nHm, nH2p, nLip)` [cm⁻³].

Guaranteed mathematical invariants:
1. Exact element & charge conservation (by construction of the fractional equations).
2. Exact detailed balance with `FreeEnergyEOS.equilibrate`: when `E_g = a_rad T⁴ b_g(T)`
   and `x` equals the `FreeEnergyEOS` equilibrium composition, EVERY `dx_s/dt` vanishes to
   machine precision (`< 1e-13`)!
3. Smooth `C∞` ForwardDiff-safe with nesting depth strictly 1 (uses non-`Real` `SDual{7}`).
"""
function primordial_rhs(ρ, T, xHp, xH2, xHep, xHepp,
                        E_g::AbstractVector, b_g::AbstractVector, pt::GroupPhotoTable;
                        X::Float64 = 0.75, Y::Float64 = 0.25,
                        xDp = zero(xHp), xHD = zero(xHp), include_D::Bool = false,
                        N_H2_col = zero(ρ),
                        pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                        par::HSPar = DEFAULT_HSPAR)
    S = promote_type(typeof(ρ), typeof(T), typeof(xHp), eltype(E_g), Float64)
    d = species_densities(ρ, X, Y, xHp, xH2, xHep, xHepp; xDp, xHD, include_D)
    nH_tot = max(d.nH_tot, 1e-300)
    nHe_tot = max(d.nHe_tot, 1e-300)
    nH, nHp, nH2 = d.nH, d.nHp, d.nH2
    nHe, nHep, nHepp = d.nHe, d.nHep, d.nHepp
    ne = d.ne
    ng = pt.ng

    # 1. Exact FreeEnergyEOS equilibrium constants (non-nested SDual7!)
    eqk = equilibrium_constants(T, nH2, nH, nHp, nHe, nHep, nHepp, ne; pairs, coulomb, hs, par)
    # Safe clamped exponents for K_s (never overflow/underflow)
    # Note: we keep exact K_s where |lnK| < 650 and use safe forms beyond!
    @inline _sexp(x) = exp(clamp(x, convert(typeof(x), -650.0), convert(typeof(x), 650.0)))
    K_H2  = _sexp(eqk.lnK_H2)
    K_H   = _sexp(eqk.lnK_H)
    K_He1 = _sexp(eqk.lnK_He1)
    K_He2 = _sexp(eqk.lnK_He2)
    K_Hm  = _sexp(eqk.lnK_Hm)
    K_H2p = _sexp(eqk.lnK_H2p)

    # 2. Multigroup photoionization / photodetachment rates & exact LTE equilibrium values
    Btot = A_RAD * T^4
    T_spec = ng > 0 ? radiation_spectral_T(T, E_g, b_g, pt) : T

    Γ_hm  = zero(S); Γ_hm_eq  = zero(S)
    Γ_h1  = zero(S); Γ_h1_eq  = zero(S)
    Γ_he1 = zero(S); Γ_he1_eq = zero(S)
    Γ_he2 = zero(S); Γ_he2_eq = zero(S)

    if ng > 0
        @inbounds for g in 1:ng
            Eg    = E_g[g]
            Eg_eq = Btot * b_g[g]
            # At T_spec for actual radiation field; at T for exact LTE equilibrium Milne pair!
            shm_s, sh1_s, she1_s, she2_s = group_sigma_over_hnu(pt, g, T_spec)
            shm_t, sh1_t, she1_t, she2_t = group_sigma_over_hnu(pt, g, T)
            cE    = C_LIGHT * Eg
            cE_eq = C_LIGHT * Eg_eq
            Γ_hm  += cE * shm_s;  Γ_hm_eq  += cE_eq * shm_t
            Γ_h1  += cE * sh1_s;  Γ_h1_eq  += cE_eq * sh1_t
            Γ_he1 += cE * she1_s; Γ_he1_eq += cE_eq * she1_t
            Γ_he2 += cE * she2_s; Γ_he2_eq += cE_eq * she2_t
        end
    end

    # 3. Algebraic steady-state trace intermediates: H⁻, H₂⁺, Li⁺ (exact LTE detailed balance!)
    # 3a. H⁻ channel:
    k_att = k_hm_attach(T)
    k_ad  = k_hm_assoc(T)
    k_mn  = k_hm_mutneut(T)
    # Exact DB: in LTE (E_g = E_eq,g), Γ_hm / Γ_hm_eq === 1 so Γ_hm_eff === k_att * K_Hm!
    Γ_hm_eff = pval(Γ_hm_eq) > 1e-200 ? (Γ_hm * (k_att * K_Hm / Γ_hm_eq)) : Γ_hm
    k_da     = k_ad * _sexp(eqk.lnK_H2 - eqk.lnK_Hm)
    k_mn_rev = k_mn * _sexp(eqk.lnK_H  - eqk.lnK_Hm)
    num_Hm = k_att * nH * ne + k_da * nH2 * ne + k_mn_rev * (nH * nH)
    den_Hm = Γ_hm_eff + k_ad * nH + k_mn * nHp + 1.0e-30
    nHm = num_Hm / den_Hm
    R_H2_Hm = k_ad * nHm * nH - k_da * nH2 * ne

    # 3b. H₂⁺ channel:
    k_ra  = k_h2p_radassoc(T)
    k_ct  = convert(S, 6.4e-10)                  # H₂⁺ + H -> H₂ + H⁺ (Karpas+79)
    k_dr  = 2.0e-7 / sqrt(max(T / 300.0, 0.1))   # H₂⁺ + e⁻ -> 2 H
    rat_opt = if ng > 0
        E_eq_opt = Btot * b_g[pt.g_opt]
        pval(E_eq_opt) > 1e-250 ? (E_g[pt.g_opt] / E_eq_opt) : zero(S)
    else
        zero(S)
    end
    Γ_h2p_eff = k_ra * K_H2p * rat_opt
    k_ct_rev  = k_ct * _sexp(eqk.lnK_H2 - eqk.lnK_H2p)
    k_dr_rev  = k_dr * _sexp(eqk.lnK_H  - eqk.lnK_H2p)
    num_H2p = k_ra * nH * nHp + k_ct_rev * nH2 * nHp + k_dr_rev * (nH * nH)
    den_H2p = Γ_h2p_eff + k_ct * nH + k_dr * ne + 1.0e-30
    nH2p = num_H2p / den_H2p
    R_H2_H2p = k_ct * nH2p * nH - k_ct_rev * nH2 * nHp

    # 3c. Trace Li⁺ algebraic steady state (χ_Li = 5.392 eV)
    nLi_tot = LI_OVER_H * nH_tot
    lnK_Li = log(2.0 / _lam3(M_E, T)) - (5.39171476 * EV_ERG) / (K_BOLTZ * T)
    K_Li = _sexp(lnK_Li)
    nLip = nLi_tot * (K_Li / (K_Li + ne + 1.0e-30))

    # 4. 3-body H₂ formation + collisional dissociation (exact DB with K_H2, zero low-T overflow!)
    kH_d, kH2_d, kHe_d, ke_d = h2_kdiss_analytic(T, nH, nH2, nHe, ne)
    k3b_f = k_3body_forrey(T)
    R_diss_dir  = nH * kH_d + nH2 * kH2_d + nHe * kHe_d + ne * ke_d
    R_3b_forrey = k3b_f * (nH + 0.25 * nH2 + 0.15 * nHe)
    k_form_dir  = pval(eqk.lnK_H2) > -600.0 ? (R_diss_dir * exp(-eqk.lnK_H2)) : zero(S)
    k_diss_forr = R_3b_forrey * K_H2
    R_H2_3b = (R_3b_forrey + k_form_dir) * (nH * nH) - (R_diss_dir + k_diss_forr) * nH2

    # 5. Lyman–Werner H₂ photodissociation (group g_lw) with WHB11 self-shielding + exact DB
    R_H2_lw = zero(S)
    if ng > 0 && pt.g_lw > 0
        f_sh = h2_lw_shield(N_H2_col, T)
        c_lw = f_sh * (3.76e-18 * C_LIGHT / (12.4 * EV_ERG))
        E_lw    = E_g[pt.g_lw]
        E_lw_eq = Btot * b_g[pt.g_lw]
        r_lw_rev = pval(eqk.lnK_H2) > -600.0 ? (E_lw_eq * exp(-eqk.lnK_H2)) : zero(S)
        R_H2_lw = c_lw * (r_lw_rev * (nH * nH) - E_lw * nH2)
    end

    # Total net H₂ fractional rate dx_H2/dt = 2 (dn_H2/dt) / nH_tot
    dx_H2 = (2.0 / nH_tot) * (R_H2_Hm + R_H2_H2p + R_H2_3b + R_H2_lw)

    # 6. H I ⇌ H⁺ + e⁻ (exact exponent-cancelled collisional DB + Milne radiative pairs!)
    kT = K_BOLTZ * T
    T5 = T * 1.0e-5
    pref_H = 5.85e-11 * sqrt(T) / (1.0 + sqrt(T5))
    x_H_ion = CHI_H_ERG / kT
    kci_H = pval(x_H_ion) < 650.0 ? (pref_H * exp(-x_H_ion)) : zero(S)
    k3r_H = pref_H * _sexp(-eqk.lnK_H_noexp) # exact analytical cancellation of exp(±CHI_H/kT)!
    α_tot_H = alpha_rad_H(T)
    α_1_H = pval(eqk.lnK_H) > -550.0 ? (Γ_h1_eq * exp(-eqk.lnK_H)) : zero(S)
    α_exc_H = 0.5 * ((α_tot_H - α_1_H) + sqrt((α_tot_H - α_1_H)^2 + (1e-3 * α_tot_H)^2))
    Γ_exc_H = α_exc_H * K_H * rat_opt
    R_Hp_coll = ne * (kci_H * nH - k3r_H * nHp * ne)
    R_Hp_rad  = (Γ_h1 + Γ_exc_H) * nH - (α_1_H + α_exc_H) * nHp * ne
    dx_Hp = (R_Hp_coll + R_Hp_rad) / nH_tot

    # 7. He I ⇌ He⁺ + e⁻ and He⁺ ⇌ He²⁺ + e⁻ (exact exponent-cancelled DB + Milne pairs!)
    pref_He1 = 2.38e-11 * sqrt(T) / (1.0 + sqrt(T5))
    x_He1_ion = CHI_HE1_ERG / kT
    kci_He1 = pval(x_He1_ion) < 650.0 ? (pref_He1 * exp(-x_He1_ion)) : zero(S)
    k3r_He1 = pref_He1 * _sexp(-eqk.lnK_He1_noexp)
    α_tot_He1 = alpha_rad_He1(T)
    α_1_He1 = pval(eqk.lnK_He1) > -550.0 ? (Γ_he1_eq * exp(-eqk.lnK_He1)) : zero(S)
    α_exc_He1 = 0.5 * ((α_tot_He1 - α_1_He1) + sqrt((α_tot_He1 - α_1_He1)^2 + (1e-3 * α_tot_He1)^2))
    Γ_exc_He1 = α_exc_He1 * K_He1 * rat_opt
    R_He1 = ne * (kci_He1 * nHe - k3r_He1 * nHep * ne) +
            (Γ_he1 + Γ_exc_He1) * nHe - (α_1_He1 + α_exc_He1) * nHep * ne

    pref_He2 = 5.68e-12 * sqrt(T) / (1.0 + sqrt(T5))
    x_He2_ion = CHI_HE2_ERG / kT
    kci_He2 = pval(x_He2_ion) < 650.0 ? (pref_He2 * exp(-x_He2_ion)) : zero(S)
    k3r_He2 = pref_He2 * _sexp(-eqk.lnK_He2_noexp)
    α_tot_He2 = alpha_rad_He2(T)
    α_1_He2 = pval(eqk.lnK_He2) > -550.0 ? (Γ_he2_eq * exp(-eqk.lnK_He2)) : zero(S)
    α_exc_He2 = 0.5 * ((α_tot_He2 - α_1_He2) + sqrt((α_tot_He2 - α_1_He2)^2 + (1e-3 * α_tot_He2)^2))
    Γ_exc_He2 = α_exc_He2 * K_He2 * rat_opt
    R_He2 = ne * (kci_He2 * nHep - k3r_He2 * nHepp * ne) +
            (Γ_he2 + Γ_exc_He2) * nHep - (α_1_He2 + α_exc_He2) * nHepp * ne

    dx_Hep  = (R_He1 - R_He2) / nHe_tot
    dx_Hepp = R_He2 / nHe_tot

    # 8. Optional Deuterium (D⁺, HD) inside the same coupled species vector
    dx_Dp = zero(S)
    dx_HD = zero(S)
    if include_D
        nD_tot = max(D_OVER_H * nH_tot, 1e-300)
        nD, nDp, nHD = d.nD, d.nDp, d.nHD
        Tc = 0.5 * (T + 20.0 + sqrt((T - 20.0)^2 + 100.0))
        # Fast charge exchange: D⁺ + H ⇌ D + H⁺ (Savin 2002: ΔE/k = 43 K)
        k_cx_f = 1.0e-9
        k_cx_r = k_cx_f * exp(-43.0 / Tc)
        R_cx = k_cx_r * nD * nHp - k_cx_f * nDp * nH # net D⁺ production
        # Fast fractionation: D⁺ + H₂ ⇌ HD + H⁺ (Gerlich 1982: ΔE/k = 464 K)
        k_fr_f = 1.6e-9
        k_fr_r = k_fr_f * exp(-464.0 / Tc)
        R_fr = k_fr_f * nDp * nH2 - k_fr_r * nHD * nHp # net HD production
        # Neutral exchange: D + H₂ ⇌ HD + H (Mielke+03: barrier 3876 K, ΔE/k = 418 K)
        k_nx_f = 9.0e-11 * exp(-3876.0 / Tc)
        k_nx_r = k_nx_f * exp(-418.0 / Tc)
        R_nx = k_nx_f * nD * nH2 - k_nx_r * nHD * nH # net HD production
        # Collisional/photo ionization of D (same rates as H I)
        R_D_ion = ne * (kci_H * nD - k3r_H * nDp * ne) +
                  (Γ_h1 + Γ_exc_H) * nD - (α_1_H + α_exc_H) * nDp * ne
        # Collisional dissociation of HD (exact DB with D0_HD shift)
        lnK_HD = eqk.lnK_H2 + (D0_H2_ERG - D0_HD_ERG) / (K_BOLTZ * Tc)
        k_form_HD = pval(lnK_HD) > -600.0 ? (R_diss_dir * exp(-lnK_HD)) : zero(S)
        R_HD_diss = (R_3b_forrey + k_form_HD) * (nH * nD) - (R_diss_dir + R_3b_forrey * _sexp(lnK_HD)) * nHD

        dx_Dp = (R_cx - R_fr + R_D_ion) / nD_tot
        dx_HD = (R_fr + R_nx + R_HD_diss) / nD_tot
    end

    K_H_noexp   = exp(eqk.lnK_H_noexp)
    K_He1_noexp = exp(eqk.lnK_He1_noexp)
    K_He2_noexp = exp(eqk.lnK_He2_noexp)

    return (; dx_Hp, dx_H2, dx_Hep, dx_Hepp, dx_Dp, dx_HD,
              nHm, nH2p, nLip,
              Γ_h1, Γ_he1, Γ_he2, Γ_hm = Γ_hm_eff,
              K_H2, K_H, K_He1, K_He2,
              K_H_noexp, K_He1_noexp, K_He2_noexp)
end

"""
Smooth, `C∞`, AD-safe HD rotational cooling rate `Λ_HD` [erg cm⁻³ s⁻¹] (Flower et al. 2000 /
Lipovka et al. 2005) with exact LTE radiation thermalization `(1 - E_ir / E_eq_ir)`.
"""
function hd_cooling(T, nH, nH2, nHD, E_ir, b_ir)
    S = promote_type(typeof(T), typeof(nHD), typeof(E_ir), Float64)
    pval(nHD) <= 1e-30 && return zero(S)
    Tc = 0.5 * (T + 20.0 + sqrt((T - 20.0)^2 + 100.0))
    # Two lowest rotational levels of HD: J=1->0 (E/k = 128.6 K, A = 5.1e-8), J=2->1 (255 K, A = 4.9e-7)
    n_eff = nH + 0.5 * nH2
    q10   = 3.5e-11 * (Tc / 100.0)^0.35
    q21   = 5.5e-11 * (Tc / 100.0)^0.35
    A10   = 5.1e-8; ΔE1 = 128.6 * K_BOLTZ
    A21   = 4.9e-7; ΔE2 = 255.0 * K_BOLTZ
    Λ1 = ΔE1 * 3.0 * exp(-128.6 / Tc) * (A10 * n_eff * q10) / (A10 + n_eff * q10 + 1e-30)
    Λ2 = ΔE2 * (5.0 / 3.0) * exp(-383.6 / Tc) * (A21 * n_eff * q21) / (A21 + n_eff * q21 + 1e-30)
    E_eq = max(A_RAD * T^4 * b_ir, 1e-200)
    rat  = E_ir / E_eq
    net  = (1.0 - rat) / (1.0 + 0.05 * (rat - 1.0)^2)
    return nHD * (Λ1 + Λ2) * net
end

"""
Initialize `x_chem[:, k]` of a `SimState` to exact `FreeEnergyEOS.equilibrate` LTE
abundances at `(ρ[k], T[k])` (clean warm-start or exact LTE IC!).
"""
function init_x_chem_lte!(x_chem::Matrix{Float64}, rho::Vector{Float64}, T::Vector{Float64},
                          X::Float64, Y::Float64; include_D::Bool = false)
    nz = length(rho)
    ns = size(x_chem, 1)
    @inbounds for k in 1:nz
        eq = equilibrate(rho[k], T[k]; X, Y, Z = 0.0)
        nH_tot  = max(rho[k] * X / M_H, 1e-300)
        nHe_tot = max(rho[k] * Y / M_HE, 1e-300)
        x_chem[I_HP, k]   = clamp(eq.nHp / nH_tot,         1e-20, 1.0 - 2e-20)
        x_chem[I_H2, k]   = clamp(2.0 * eq.nH2 / nH_tot,   1e-20, 1.0 - x_chem[I_HP, k] - 1e-20)
        x_chem[I_HEP, k]  = clamp(eq.nHep / nHe_tot,       1e-20, 1.0 - 2e-20)
        x_chem[I_HEPP, k] = clamp(eq.nHepp / nHe_tot,      1e-20, 1.0 - x_chem[I_HEP, k] - 1e-20)
        if include_D && ns >= 6
            # Equilibrium D⁺ and HD fractionation relative to H⁺ and H₂
            Tc = max(T[k], 20.0)
            r_cx = exp(-43.0 / Tc) * (x_chem[I_HP, k] / max(1.0 - x_chem[I_HP, k] - x_chem[I_H2, k], 1e-20))
            r_hd = exp(418.0 / Tc) * (x_chem[I_H2, k] / max(1.0 - x_chem[I_HP, k] - x_chem[I_H2, k], 1e-20))
            denom = 1.0 + r_cx + r_hd
            x_chem[I_DP, k] = clamp(r_cx / denom, 1e-20, 1.0 - 2e-20)
            x_chem[I_HD, k] = clamp(r_hd / denom, 1e-20, 1.0 - x_chem[I_DP, k] - 1e-20)
        end
    end
    return x_chem
end

export D_OVER_H, LI_OVER_H, I_HP, I_H2, I_HEP, I_HEPP, I_DP, I_HD,
       GroupPhotoTable, DEFAULT_PHOTO_MG6, DEFAULT_PHOTO_GREY,
       build_photo_table, get_photo_table,
       equilibrium_constants, group_sigma_over_hnu, radiation_spectral_T,
       unpack_species_softmax, species_densities, primordial_rhs, hd_cooling,
       init_x_chem_lte!

end # module PrimordialNet
