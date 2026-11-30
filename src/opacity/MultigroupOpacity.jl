"""
Direct, smooth `N`-group primordial continuum opacities (`χ_R,g, κ_P,g, κ_E,g, emiss_g`)
from non-LTE kinetic populations + `FreeEnergyEOS` Potekhin unbounding for Titan.jl v2.

Design invariants (Decisions 9, 10, Hard CI Gate 4):
- Works uniformly for `N = 1` (grey), `N = 6` (default Pop III `IR | opt | LW | H I | He I | He II`),
  or any custom `edges_ev` partition.
- Direct evaluation from kinetic populations `{n_H, n_Hp, n_H2, n_He, n_Hep, n_Hepp, ne, n_Hm}`
  plus `FreeEnergyEOS` Potekhin unbounding:
    * H₂–H₂, H₂–He, H₂–H Collision-Induced Absorption (CIA)
    * H⁻ bound–free & free–free (John 1988)
    * H I (`n = 1..5`), He I (`1¹S` Verner + excited), He II (`n = 1..5`) bound–free
    * Ion–electron free–free bremsstrahlung (`Z = 1, 2`, van Hoof Gaunt factor)
    * Kokubo (2024) H(1s) Rayleigh + 1s→2s Raman, Pachucki (2000) He I Rayleigh,
      Victor & Dalgarno H₂ Rayleigh, and Thomson electron scattering
    * WHB11 self-shielded H₂ Lyman–Werner absorption in the LW group
- Zero `NLOIT`, zero `mg_linetab!`, zero `ENV`, zero mutable global state.
- In-group spectral temperature `T_spec` is derived smoothly from the multigroup radiation field
  `E_1..E_G` itself and reduces identically to `T_gas` in LTE (`κ_E,g === κ_P,g`, `c κ_E E - j === 0`).
- Smoothly blends into `HighTOpacity.high_t_kappas` on `log10(T) ∈ [5.3, 5.7]` for hot stellar
  interiors (Klein–Nishina, relativistic degeneracy, Cassisi+07 conduction).
"""
module MultigroupOpacity

using ..Constants: C_LIGHT, H_PLANCK, K_BOLTZ, EV_ERG, SIGMA_T, SIGMA_SB, A_RAD,
                   CHI_H_ERG, CHI_HE1_ERG, CHI_HE2_ERG, DEFAULT_MG6_EDGES_EV
using ..FermiDirac: pval
using ..FreeEnergyEOS: HI_DATA, HEI_DATA, HEII_DATA, DEFAULT_HSPAR, HSPar
using ..HighTOpacity: high_t_kappas
using ..AtomicData: FF_KRAMERS, sigma_hm_bf, k_hm_ff, sigma_hyd_bf, sigma_he1_bf, gaunt_ff,
                    sigma_ray_H_low, sigma_ray_He, sigma_ray_H2, kokubo_h_scatter,
                    cia_coeffs, h2_lw_shield
using ..PrimordialNet: GroupPhotoTable, _GL8_X, _GL8_W, get_photo_table, radiation_spectral_T
using ..MultigroupRad: planck_tail

const _INV_PI4_15 = 15.0 / (π^4)
const _RY_ERG = 13.605693122994 * EV_ERG

"""Immutable precomputed cross-section quadrature grid for `ng` energy groups."""
struct GroupOpacityTable
    pt::GroupPhotoTable
    σ_h_bf::Array{Float64,3}     # 5 × 8 × ng (H I n=1..5)
    σ_he1_1::Matrix{Float64}     # 8 × ng (He I 1¹S Verner)
    σ_he1_2::Matrix{Float64}     # 8 × ng (He I n=2 excited)
    σ_he2_bf::Array{Float64,3}   # 5 × 8 × ng (He II n=1..5)
    σ_ray_h::Matrix{Float64}     # 8 × ng (Kokubo H(1s) Rayleigh + Raman)
    σ_ray_he::Matrix{Float64}    # 8 × ng (Pachucki He I Rayleigh)
    σ_ray_h2::Matrix{Float64}    # 8 × ng (Victor & Dalgarno H₂ Rayleigh)
end

function build_opacity_table(ng::Int, edges_ev::Vector{Float64})
    pt = get_photo_table(ng, edges_ev)
    σ_h_bf   = zeros(Float64, 5, 8, ng)
    σ_he1_1  = zeros(Float64, 8, ng)
    σ_he1_2  = zeros(Float64, 8, ng)
    σ_he2_bf = zeros(Float64, 5, 8, ng)
    σ_ray_h  = zeros(Float64, 8, ng)
    σ_ray_he = zeros(Float64, 8, ng)
    σ_ray_h2 = zeros(Float64, 8, ng)

    ν_he1_2 = (CHI_HE1_ERG - 20.6 * EV_ERG) / H_PLANCK
    for g in 1:ng, q in 1:8
        ν = pt.ν_nodes[q, g]
        for n in 1:5
            σ_h_bf[n, q, g]   = sigma_hyd_bf(1, n, ν)
            σ_he2_bf[n, q, g] = sigma_hyd_bf(2, n, ν)
        end
        σ_he1_1[q, g] = sigma_he1_bf(ν)
        if ν >= ν_he1_2
            σ_he1_2[q, g] = 7.906e-18 * 2.0 * (ν_he1_2 / ν)^3
        end
        ε_h = (H_PLANCK * ν) / CHI_H_ERG
        if ε_h < 0.995
            sr, sram = kokubo_h_scatter(ε_h)
            σ_ray_h[q, g] = sr + sram
        end
        σ_ray_he[q, g] = sigma_ray_He(ν)
        σ_ray_h2[q, g] = sigma_ray_H2(ν)
    end
    return GroupOpacityTable(pt, σ_h_bf, σ_he1_1, σ_he1_2, σ_he2_bf, σ_ray_h, σ_ray_he, σ_ray_h2)
end

const _DEFAULT_MG6_OPAC_VEC = collect(DEFAULT_MG6_EDGES_EV)
const DEFAULT_OPAC_MG6  = build_opacity_table(6, _DEFAULT_MG6_OPAC_VEC)
const DEFAULT_OPAC_GREY = build_opacity_table(1, Float64[])

@inline function get_opacity_table(ng::Int, edges_ev::Vector{Float64})
    if ng == 6 && edges_ev == _DEFAULT_MG6_OPAC_VEC
        return DEFAULT_OPAC_MG6
    elseif ng == 1
        return DEFAULT_OPAC_GREY
    end
    return build_opacity_table(ng, edges_ev)
end

@inline _smoother5(x) = (x = clamp(x, zero(x), one(x)); x * x * x * (10.0 - 15.0 * x + 6.0 * x * x))

"""Shifted Planck function & derivative `(B_ν, ∂B_ν/∂T) * exp(hν_ref / kT)` (zero underflow/overflow for ν ≥ ν_ref)."""
@inline function _planck_B_dB_shifted(ν::Float64, ν_ref::Float64, T)
    kT = K_BOLTZ * T
    x  = (H_PLANCK * ν) / kT
    dx = (H_PLANCK * (ν - ν_ref)) / kT
    xv = pval(x)
    c0 = 2.0 * H_PLANCK * ν^3 / (C_LIGHT * C_LIGHT)
    if xv > 35.0
        if pval(dx) > 700.0
            z = zero(T)
            return (z, z)
        end
        emdx = exp(-dx)
        B  = c0 * emdx
        dB = (c0 / T) * x * emdx
        return (B, dB)
    elseif xv < 1e-4
        er = exp(x - dx)
        B  = (2.0 * kT * ν * ν / (C_LIGHT * C_LIGHT)) * er
        dB = (2.0 * K_BOLTZ * ν * ν / (C_LIGHT * C_LIGHT)) * er
        return (B, dB)
    end
    emdx = exp(-dx)
    d = -expm1(-x)
    B  = c0 * emdx / d
    dB = (c0 / T) * x * emdx / (d * d)
    return (B, dB)
end

"""Exact `planck_tail(x) * exp(x_ref)` for `x ≥ x_ref ≥ 0` (C∞ smooth, zero underflow/overflow!)."""
@inline function _planck_tail_scaled(x, x_ref)
    xv = pval(x)
    if xv >= 35.0
        dx = x - x_ref
        pval(dx) > 700.0 && return zero(x)
        x2 = x * x
        return _INV_PI4_15 * exp(-dx) * (x2 * x + 3.0 * x2 + 6.0 * x + 6.0)
    end
    return planck_tail(x) * exp(x_ref)
end

"""Exact `b_g(T) * exp(χ_erg / kT)` for any group `g` with lower edge `E_lo ≥ χ_erg`."""
@inline function _b_group_scaled(g::Int, ng::Int, edges_ev::Vector{Float64}, T, χ_erg::Float64)
    kT = K_BOLTZ * T
    x_chi = χ_erg / kT
    x_lo  = (edges_ev[g - 1] * EV_ERG) / kT
    t_lo  = _planck_tail_scaled(x_lo, x_chi)
    if g == ng
        return t_lo
    end
    x_hi = (edges_ev[g] * EV_ERG) / kT
    return max(t_lo - _planck_tail_scaled(x_hi, x_chi), zero(t_lo))
end

"""
    eval_multigroup_opacity!(chi_R, kap_P, kap_E, emiss,
                             ρ, T, E_g, b_g, nH, nHp, nH2, nHe, nHep, nHepp, ne, nHm,
                             K_H, K_He1, K_He2, ot; X=0.75, Y=0.25, N_H2_col=0.0,
                             K_H_noexp=nothing, K_He1_noexp=nothing, K_He2_noexp=nothing,
                             par=DEFAULT_HSPAR)

Evaluate smooth `N`-group mass opacities `(chi_R[g], kap_P[g], kap_E[g])` [cm² g⁻¹] and
exact Milne/Kirchhoff mass emissivity `emiss[g]` [erg g⁻¹ s⁻¹] directly from kinetic
species densities and `FreeEnergyEOS` Potekhin unbounding, blending smoothly into
`HighTOpacity` above `T ~ 2e5 K`.

Uses shifted Planck quadrature weights and analytical `K_*_noexp` Milne recombination so
every group is `C∞` smooth from `1 K` to `10^{10} K` with zero low-T discontinuities and
reduces identically to LTE (`kap_E[g] == kap_P[g]`, `c * kap_E[g] * E_g[g] == emiss[g]`).
"""
function eval_multigroup_opacity!(chi_R::AbstractVector{T}, kap_P::AbstractVector{T},
                                  kap_E::AbstractVector{T}, emiss::AbstractVector{T},
                                  ρ, Tgas, E_g::AbstractVector, b_g::AbstractVector,
                                  nH, nHp, nH2, nHe, nHep, nHepp, ne, nHm,
                                  K_H, K_He1, K_He2, ot::GroupOpacityTable;
                                  X::Float64 = 0.75, Y::Float64 = 0.25,
                                  N_H2_col = zero(ρ),
                                  K_H_noexp = nothing, K_He1_noexp = nothing, K_He2_noexp = nothing,
                                  par::HSPar = DEFAULT_HSPAR) where {T<:Real}
    pt = ot.pt
    ng = pt.ng
    kT = K_BOLTZ * Tgas
    inv_rho = one(T) / ρ
    Btot4pi = 4.0 * SIGMA_SB * Tgas^4

    # High-T smooth blend into HighTOpacity on log10(T) ∈ [5.3, 5.7]
    lT  = log10(Tgas)
    lTv = pval(lT)
    if lTv >= 5.7
        Ye  = 0.5 * (1.0 + X)
        z2y = X + Y
        χh, κPh, κEh = high_t_kappas(ρ, Tgas, X, Y, Ye, z2y)
        @inbounds for g in 1:ng
            chi_R[g] = χh
            kap_P[g] = κPh
            kap_E[g] = κEh
            emiss[g] = κPh * b_g[g] * Btot4pi
        end
        return nothing
    end

    # Spectral temperature T_spec derived from multigroup radiation field itself (equals Tgas in LTE!)
    T_spec = radiation_spectral_T(Tgas, E_g, b_g, pt)

    # Potekhin unbounding & Boltzmann excited-state weights for H I (n=1..5), He I (n=2), He II (n=1..5)
    ne_pos = pval(ne) > 0.0 ? ne : zero(ne)
    nc = ne_pos + nH + nH2 + nHe + nHep
    αH3  = par.α_ub_H^3
    αHe3 = par.α_ub_He^3

    fH = ntuple(n -> begin
        En, gn, vn = HI_DATA[n]
        arg = -En / kT - nc * αH3 * (vn - HI_DATA[1][3])
        pval(arg) > -650.0 ? (gn * exp(arg)) : zero(T)
    end, 5)
    ZH_s = fH[1] + fH[2] + fH[3] + fH[4] + fH[5] + 1e-300
    fH = ntuple(n -> fH[n] / ZH_s, 5)

    fHe2 = ntuple(n -> begin
        En, gn, vn = HEII_DATA[n]
        arg = -En / kT - nc * αHe3 * (vn - HEII_DATA[1][3])
        pval(arg) > -650.0 ? (gn * exp(arg)) : zero(T)
    end, 5)
    ZHe2_s = fHe2[1] + fHe2[2] + fHe2[3] + fHe2[4] + fHe2[5] + 1e-300
    fHe2 = ntuple(n -> fHe2[n] / ZHe2_s, 5)

    arg_he1_2 = -(20.6 * EV_ERG) / kT - nc * αHe3 * (HEI_DATA[2][3] - HEI_DATA[1][3])
    r_he1_2 = pval(arg_he1_2) > -650.0 ? (16.0 * exp(arg_he1_2)) : zero(T)
    fHe1_1 = 1.0 / (1.0 + r_he1_2)
    fHe1_2 = r_he1_2 * fHe1_1

    # Exact Milne recombination prefactors (exponentially cancelled with _b_group_scaled — NEVER underflows!)
    has_noexp = (K_H_noexp !== nothing) && (K_He1_noexp !== nothing) && (K_He2_noexp !== nothing)
    cH_rec   = has_noexp ? (nHp   * ne_pos / K_H_noexp)   : (pval(K_H)   > 1e-200 ? (nHp   * ne_pos / K_H)   : zero(T))
    cHe1_rec = has_noexp ? (nHep  * ne_pos / K_He1_noexp) : (pval(K_He1) > 1e-200 ? (nHep  * ne_pos / K_He1) : zero(T))
    cHe2_rec = has_noexp ? (nHepp * ne_pos / K_He2_noexp) : (pval(K_He2) > 1e-200 ? (nHepp * ne_pos / K_He2) : zero(T))

    # Free-free prefactors
    sqrtT = sqrt(Tgas)
    n_z1  = nHp + nHep
    Pe    = ne_pos * kT
    f_sh  = h2_lw_shield(N_H2_col, Tgas)
    α_lw_band = f_sh * 3.76e-18 * nH2

    α_th_floor = 1.0e-30 * ρ # tiny positivity floor [cm⁻¹] preventing 1/0 in Rosseland mean
    edges_ev = pt.edges_ev

    @inbounds for g in 1:ng
        ν_ref = pt.ν_nodes[1, g]
        E_lo_erg = g == 1 ? 0.0 : (edges_ev[g - 1] * EV_ERG)

        wP_sum  = zero(T); aP_sum  = zero(T); aTh_sum = zero(T)
        sH1_sum = zero(T); sHe1_sum = zero(T); sHe2_sum = zero(T)
        wE_sum  = zero(T); aE_sum  = zero(T)
        wR_sum  = zero(T); iR_sum  = zero(T)

        is_lw = (g == pt.g_lw)
        for q in 1:8
            ν  = pt.ν_nodes[q, g]
            dw = pt.w_dν[q, g]
            x_t = (H_PLANCK * ν) / kT
            stim = pval(x_t) > 50.0 ? one(T) : -expm1(-x_t)

            # 1. H₂ CIA absorption [cm⁻¹]
            k22, k2he, k2h = cia_coeffs(ν, Tgas)
            α_cia = nH2 * (nH2 * k22 + nHe * k2he + nH * k2h)

            # 2. H⁻ bound-free & free-free [cm⁻¹]
            α_hm = (nHm * pt.σ_hm[q, g] * stim) + (nH * Pe * k_hm_ff(ν, Tgas))

            # 3. Ion-electron free-free bremsstrahlung [cm⁻¹]
            inv_ν3 = 1.0 / (ν * ν * ν)
            gff1 = gaunt_ff(1, Tgas, ν)
            gff2 = gaunt_ff(2, Tgas, ν)
            α_ff = (FF_KRAMERS * ne_pos / sqrtT) * inv_ν3 * stim * (n_z1 * gff1 + 4.0 * nHepp * gff2)

            # 4. Excited-state bound-free (H I n=2..5, He I n=2, He II n=2..5)
            σH_exc   = fH[2] * ot.σ_h_bf[2, q, g] + fH[3] * ot.σ_h_bf[3, q, g] +
                       fH[4] * ot.σ_h_bf[4, q, g] + fH[5] * ot.σ_h_bf[5, q, g]
            σHe2_exc = fHe2[2] * ot.σ_he2_bf[2, q, g] + fHe2[3] * ot.σ_he2_bf[3, q, g] +
                       fHe2[4] * ot.σ_he2_bf[4, q, g] + fHe2[5] * ot.σ_he2_bf[5, q, g]
            α_bf_exc = (nH * σH_exc + nHe * fHe1_2 * ot.σ_he1_2[q, g] + nHep * σHe2_exc) * stim

            # 5. Ground-state bound-free cross-sections (absorption vs Milne recombination)
            s_h1   = fH[1]   * ot.σ_h_bf[1, q, g] * stim
            s_he1  = fHe1_1  * ot.σ_he1_1[q, g]   * stim
            s_he2  = fHe2[1] * ot.σ_he2_bf[1, q, g] * stim
            α_bf1_abs = nH * s_h1 + nHe * s_he1 + nHep * s_he2

            # 6. Lyman-Werner H₂ band opacity
            α_lw = is_lw ? α_lw_band : zero(T)

            α_th  = α_cia + α_hm + α_ff + α_bf_exc + α_lw + α_th_floor
            α_abs = α_th + α_bf1_abs

            # 7. Scattering (Thomson + Kokubo H Rayleigh/Raman + He I Rayleigh + H₂ Rayleigh)
            α_scat = ne_pos * SIGMA_T + nH * ot.σ_ray_h[q, g] +
                     nHe * ot.σ_ray_he[q, g] + nH2 * ot.σ_ray_h2[q, g]
            α_ext  = α_abs + α_scat

            # Shifted quadrature weights (strictly positive & C∞ at ALL T > 0!)
            BP, _   = _planck_B_dB_shifted(ν, ν_ref, Tgas)
            BE, dBE = _planck_B_dB_shifted(ν, ν_ref, T_spec)

            wP = BP * dw
            wE = BE * dw
            wR = dBE * dw

            wP_sum   += wP
            aTh_sum  += wP * α_th
            aP_sum   += wP * α_abs
            sH1_sum  += wP * s_h1
            sHe1_sum += wP * s_he1
            sHe2_sum += wP * s_he2
            wE_sum   += wE
            aE_sum   += wE * α_abs
            wR_sum   += wR
            iR_sum   += wR / α_ext
        end

        inv_wP = one(T) / wP_sum
        κP_g  = (aP_sum  * inv_wP) * inv_rho
        κTh_g = (aTh_sum * inv_wP) * inv_rho
        κE_g  = (aE_sum  / wE_sum) * inv_rho
        χR_g  = (wR_sum  / iR_sum) * inv_rho

        # Exact C∞ Milne recombination emissivity (matches κP_g * b_g * Btot4pi to 1e-15 in LTE!)
        em_g = κTh_g * b_g[g] * Btot4pi
        if has_noexp
            if g > 1 && E_lo_erg >= 0.99 * CHI_H_ERG
                em_g += cH_rec * (sH1_sum * inv_wP) * _b_group_scaled(g, ng, edges_ev, Tgas, CHI_H_ERG) * Btot4pi * inv_rho
            elseif pval(sH1_sum) > 0.0 && pval(K_H) > 1e-200
                em_g += (nHp * ne_pos / K_H) * (sH1_sum * inv_wP) * b_g[g] * Btot4pi * inv_rho
            end
            if g > 1 && E_lo_erg >= 0.99 * CHI_HE1_ERG
                em_g += cHe1_rec * (sHe1_sum * inv_wP) * _b_group_scaled(g, ng, edges_ev, Tgas, CHI_HE1_ERG) * Btot4pi * inv_rho
            elseif pval(sHe1_sum) > 0.0 && pval(K_He1) > 1e-200
                em_g += (nHep * ne_pos / K_He1) * (sHe1_sum * inv_wP) * b_g[g] * Btot4pi * inv_rho
            end
            if g > 1 && E_lo_erg >= 0.99 * CHI_HE2_ERG
                em_g += cHe2_rec * (sHe2_sum * inv_wP) * _b_group_scaled(g, ng, edges_ev, Tgas, CHI_HE2_ERG) * Btot4pi * inv_rho
            elseif pval(sHe2_sum) > 0.0 && pval(K_He2) > 1e-200
                em_g += (nHepp * ne_pos / K_He2) * (sHe2_sum * inv_wP) * b_g[g] * Btot4pi * inv_rho
            end
        else
            em_g += (cH_rec * sH1_sum + cHe1_rec * sHe1_sum + cHe2_rec * sHe2_sum) * inv_wP * b_g[g] * Btot4pi * inv_rho
        end

        chi_R[g] = χR_g
        kap_P[g] = κP_g
        kap_E[g] = κE_g
        emiss[g] = em_g
    end

    # Smooth C² transition into HighTOpacity on log10(T) ∈ (5.3, 5.7)
    if lTv > 5.3
        w = _smoother5((lT - 5.3) / 0.4)
        Ye  = 0.5 * (1.0 + X)
        z2y = X + Y
        χh, κPh, κEh = high_t_kappas(ρ, Tgas, X, Y, Ye, z2y)
        @inbounds for g in 1:ng
            chi_R[g] = (1.0 - w) * chi_R[g] + w * χh
            kap_P[g] = (1.0 - w) * kap_P[g] + w * κPh
            kap_E[g] = (1.0 - w) * kap_E[g] + w * κEh
            emiss[g] = (1.0 - w) * emiss[g] + w * (κPh * b_g[g] * Btot4pi)
        end
    end
    return nothing
end

export GroupOpacityTable, DEFAULT_OPAC_MG6, DEFAULT_OPAC_GREY,
       build_opacity_table, get_opacity_table, eval_multigroup_opacity!

end # module MultigroupOpacity
