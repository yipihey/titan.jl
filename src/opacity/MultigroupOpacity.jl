"""
Direct, smooth `N`-group primordial continuum opacities (`χ_R,g, κ_P,g, κ_E,g, emiss_g`)
from non-LTE kinetic populations + `FreeEnergyEOS` Potekhin unbounding for Titan.jl v2.

Upgrades from Titan v1 validation & cross-module consistency pass:
- Composite multi-interval Gauss-Legendre quadrature shared with `PrimordialNet.GroupPhotoTable`
  (splits every group at physical photoionization thresholds — zero grey/wide-group aliasing!).
- Tabulated van Hoof et al. (2014) relativistic free–free Gaunt tables (`data/gauntff/`).
- Shared `FreeEnergyEOS` partition functions (`n = 1..16` H I & He II + NIST ASD He I
  multiplets `data/hei_multiplets.tsv`) + Hubeny, Hummer & Lanz (1994) dissolved-level
  bound–free continuum with Potekhin (1996) unbounding `w_n`.
- 5-branch Kokubo (2024) harmonic Lyman–Werner subgrid (`LWSTRIDE = 32` over 8000 cells,
  ported from v1 `G2Opacity.jl:270–335`) eliminating Lyman-series pole aliasing and adding
  convergent Raman absorption `κ_Ram,g`.
- Direct physical folding of Klein–Nishina (`thermal_factor`), electron degeneracy
  (`degen_factor` + free–free degeneracy), and Cassisi et al. (2007) electron conduction
  (`kappa_cond_comp`) into EVERY group — completely eliminating the artificial `log10(T) ∈ [5.3, 5.7]`
  grey blend and `α_th_floor = 1e-30 * ρ`!
- Exact Milne recombination emissivity matching `κ_P,g * b_g * 4σT⁴` to machine precision in LTE.
"""
module MultigroupOpacity

using ..Constants: C_LIGHT, H_PLANCK, K_BOLTZ, EV_ERG, SIGMA_T, SIGMA_SB, A_RAD, M_E,
                   CHI_HM_ERG, CHI_H_ERG, CHI_HE1_ERG, CHI_HE2_ERG, DEFAULT_MG6_EDGES_EV
using ..FermiDirac: pval
using ..FreeEnergyEOS: HI_DATA, HEI_DATA, HEII_DATA, DEFAULT_HSPAR, HSPar
using ..HighTOpacity: thermal_factor, degen_factor, kappa_cond_comp, FF_B, FF_P
using ..AtomicData: KRAMERS_C, FF_KRAMERS, gaunt_bf, sigma_hm_bf, k_hm_ff, sigma_hyd_bf,
                    sigma_he1_bf, gaunt_ff, gaunt_ff_table, gaunt_ff_eval,
                    sigma_ray_H_low, sigma_ray_He, sigma_ray_H2,
                    KOKUBO_EPS0, KOKUBO_EPS1, kokubo_lw_table, cia_coeffs, h2_lw_shield
using ..PrimordialNet: GroupPhotoTable, get_photo_table, radiation_spectral_T
using ..MultigroupRad: planck_tail, planck_frac_scaled

const _INV_PI4_15 = 15.0 / (π^4)
const _RY_ERG     = 13.605693122994 * EV_ERG
const _NLEV_BF    = 16 # H I & He II bound–free levels matching FreeEnergyEOS HI_DATA/HEII_DATA
const _LWSTRIDE   = 8

"""Harmonic Kokubo (2024) H(1s) Rayleigh + 5-branch Raman subgrid for an LW group (v1 `G2Opacity.lwsub`)."""
struct LWSubgrid
    ν::Vector{Float64}
    st::Vector{Float64}   # harmonic-mean total σ_1s + σ_Ram [cm²]
    sr::Vector{Float64}   # harmonic-weighted Raman σ_Ram [cm²]
    q0::Vector{Int}       # lower bracketing node index in GroupOpacityTable flat arrays
    wa::Vector{Float64}   # linear interpolation weight in [0, 1]
end

"""Dissolved-level bound–free entry (Hubeny, Hummer & Lanz 1994, A&A 282, 151)."""
struct DissolvedEntry
    q::Int                # flat frequency node index
    n::Int                # lower principal quantum number (1.._NLEV_BF-1)
    n_eff::Float64        # effective upper quantum number n* = 1 / √(1/n² - ν/ν_1)
    σ_edge::Float64       # threshold Kramers-Gaunt cross section at ν [cm²]
end

"""Immutable precomputed composite cross-section quadrature grid for `ng` energy groups."""
struct GroupOpacityTable
    pt::GroupPhotoTable
    σ_h_bf::Matrix{Float64}          # _NLEV_BF × N_nodes (H I n=1..16)
    σ_he1_1::Vector{Float64}         # N_nodes (He I 1¹S Verner)
    σ_he1_2::Vector{Float64}         # N_nodes (He I n=2 excited)
    σ_he2_bf::Matrix{Float64}        # _NLEV_BF × N_nodes (He II n=1..16)
    σ_ray_h::Vector{Float64}         # N_nodes (H(1s) low-ε Rayleigh; LW group uses LWSubgrid!)
    σ_ray_he::Vector{Float64}        # N_nodes (Pachucki He I Rayleigh)
    σ_ray_h2::Vector{Float64}        # N_nodes (Victor & Dalgarno H₂ Rayleigh)
    dis_h::Vector{Vector{DissolvedEntry}}   # per-group H I HHL94 dissolved-level entries
    dis_he2::Vector{Vector{DissolvedEntry}} # per-group He II HHL94 dissolved-level entries
    lw_sub::Vector{Union{Nothing,LWSubgrid}}
end

function _build_lw_subgrid(pt::GroupPhotoTable)
    ng  = pt.ng
    sub = Vector{Union{Nothing,LWSubgrid}}(nothing, ng)
    νH  = CHI_H_ERG / H_PLANCK
    for g in 1:ng
        elo = pt.lo_ev[g]; ehi = pt.hi_ev[g]
        isfinite(ehi) || continue
        ν_lo = elo * EV_ERG / H_PLANCK
        ν_hi = ehi * EV_ERG / H_PLANCK
        # Apply Kokubo LW subgrid to any group lying inside [0.80 χ_H, 1.0001 χ_H]
        (ν_lo >= KOKUBO_EPS0 * νH && ν_hi <= 1.0001 * νH) || continue
        ktab = kokubo_lw_table()
        js = [j for j in eachindex(ktab.ε) if ν_lo <= ktab.ε[j] * νH < ν_hi]
        i1 = pt.g_start[g]; i2 = pt.g_start[g + 1] - 1
        (isempty(js) || i2 - i1 < 1) && continue
        νn = view(pt.ν_nodes, i1:i2)
        νs = Float64[]; st = Float64[]; sr = Float64[]; q0 = Int[]; wa = Float64[]
        for a in 1:_LWSTRIDE:length(js)
            c = js[a:min(a + _LWSTRIDE - 1, length(js))]
            h_inv = 0.0
            r_inv = 0.0
            e_avg = 0.0
            for j in c
                stot = ktab.s1[j] + ktab.sr[j]
                h_inv += 1.0 / stot
                r_inv += (ktab.sr[j] / stot) / stot
                e_avg += ktab.ε[j]
            end
            nc = length(c)
            x  = (e_avg / nc) * νH
            push!(νs, x)
            push!(st, nc / h_inv)
            push!(sr, r_inv / h_inv)
            loc = clamp(searchsortedlast(νn, x), 1, length(νn) - 1)
            push!(q0, i1 + loc - 1)
            push!(wa, clamp((x - νn[loc]) / (νn[loc + 1] - νn[loc]), 0.0, 1.0))
        end
        sub[g] = LWSubgrid(νs, st, sr, q0, wa)
    end
    return sub
end

function build_opacity_table(ng::Int, edges_ev::Vector{Float64})
    pt   = get_photo_table(ng, edges_ev)
    N    = length(pt.ν_nodes)
    σ_h_bf   = zeros(Float64, _NLEV_BF, N)
    σ_he1_1  = zeros(Float64, N)
    σ_he1_2  = zeros(Float64, N)
    σ_he2_bf = zeros(Float64, _NLEV_BF, N)
    σ_ray_h  = zeros(Float64, N)
    σ_ray_he = zeros(Float64, N)
    σ_ray_h2 = zeros(Float64, N)

    ν_he1_2 = (CHI_HE1_ERG - 20.6 * EV_ERG) / H_PLANCK
    νH  = CHI_H_ERG / H_PLANCK
    νHe2 = CHI_HE2_ERG / H_PLANCK

    for q in 1:N
        ν = pt.ν_nodes[q]
        for n in 1:_NLEV_BF
            σ_h_bf[n, q]   = sigma_hyd_bf(1, n, ν)
            σ_he2_bf[n, q] = sigma_hyd_bf(2, n, ν)
        end
        σ_he1_1[q] = sigma_he1_bf(ν)
        if ν >= ν_he1_2
            σ_he1_2[q] = 7.906e-18 * 2.0 * (ν_he1_2 / ν)^3
        end
        ε_h = (H_PLANCK * ν) / CHI_H_ERG
        if ε_h < 0.72
            σ_ray_h[q] = sigma_ray_H_low(ν)
        elseif ε_h < 0.995
            # Smooth non-resonant fallback for non-LW groups; LW group uses exact harmonic LWSubgrid
            σ_ray_h[q] = sigma_ray_H_low(min(ε_h, 0.72) * νH)
        end
        σ_ray_he[q] = sigma_ray_He(ν)
        σ_ray_h2[q] = sigma_ray_H2(ν)
    end

    # Precompute Hubeny, Hummer & Lanz (1994) dissolved-level bound–free entries per group
    dis_h   = [DissolvedEntry[] for _ in 1:ng]
    dis_he2 = [DissolvedEntry[] for _ in 1:ng]
    for g in 1:ng
        i1 = pt.g_start[g]; i2 = pt.g_start[g + 1] - 1
        for q in i1:i2
            ν  = pt.ν_nodes[q]
            ν3 = ν * ν * ν
            for n in 1:(_NLEV_BF - 1)
                νnH = νH / (n * n)
                if ν < νnH
                    dq = 1.0 / (n * n) - ν / νH
                    if dq > 0.0 && dq <= 1.0 / 1600.0
                        push!(dis_h[g], DissolvedEntry(q, n, 1.0 / sqrt(dq),
                                        KRAMERS_C / (Float64(n)^5 * ν3) * gaunt_bf(n, 1.0)))
                    end
                end
                νnHe = νHe2 / (n * n)
                if ν < νnHe
                    dq = 1.0 / (n * n) - ν / νHe2
                    if dq > 0.0 && dq <= 1.0 / 1600.0
                        push!(dis_he2[g], DissolvedEntry(q, n, 1.0 / sqrt(dq),
                                          16.0 * KRAMERS_C / (Float64(n)^5 * ν3) * gaunt_bf(n, 1.0)))
                    end
                end
            end
        end
    end

    lw_sub = _build_lw_subgrid(pt)
    return GroupOpacityTable(pt, σ_h_bf, σ_he1_1, σ_he1_2, σ_he2_bf,
                             σ_ray_h, σ_ray_he, σ_ray_h2, dis_h, dis_he2, lw_sub)
end

const _OPAC_LOCK  = ReentrantLock()
const _OPAC_CACHE = Dict{Tuple{Int,Vector{Float64}},GroupOpacityTable}()

function get_opacity_table(ng::Int, edges_ev::Vector{Float64})
    key = (ng, edges_ev)
    lock(_OPAC_LOCK) do
        t = get(_OPAC_CACHE, key, nothing)
        t === nothing || return t
        t = build_opacity_table(ng, edges_ev)
        _OPAC_CACHE[(ng, copy(edges_ev))] = t
        return t
    end
end

const _DEFAULT_MG6_OPAC_VEC = collect(DEFAULT_MG6_EDGES_EV)
@inline default_opac_mg6()  = get_opacity_table(6, _DEFAULT_MG6_OPAC_VEC)
@inline default_opac_grey() = get_opacity_table(1, Float64[])

@inline _smoothstep(x) = (x = clamp(x, zero(x), one(x)); x * x * (3.0 - 2.0 * x))

"""Shifted Planck function & derivative `(B_ν, ∂B_ν/∂T) * exp(hν_ref / kT)` (zero underflow/overflow)."""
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

"""Exact `b_g(T) * exp(χ_erg / kT)` for any group `g` with lower edge `E_lo ≥ χ_erg`."""
@inline function _b_group_scaled_chi(pt::GroupPhotoTable, g::Int, T, χ_erg::Float64)
    kT   = K_BOLTZ * T
    x_lo = (pt.lo_ev[g] * EV_ERG) / kT
    x_hi = isfinite(pt.hi_ev[g]) ? (pt.hi_ev[g] * EV_ERG) / kT : Inf
    bs   = planck_frac_scaled(x_lo, x_hi) # = b_g * exp(x_lo)
    dx   = (pt.lo_ev[g] * EV_ERG - χ_erg) / kT
    return pval(dx) > 700.0 ? zero(bs) : (bs * exp(-dx))
end

# Potekhin unbounding volume for arbitrary continuous effective quantum number n_eff (HHL94)
@inline _potekhin_v_cont(n_eff::Float64, Z::Int) =
    (4.0 * π / 3.0) * (((n_eff * n_eff) * 5.29177210903e-9 / Z)^3)

"""
    eval_multigroup_opacity!(chi_R, kap_P, kap_E, emiss,
                             ρ, T, E_g, b_g, nH, nHp, nH2, nHe, nHep, nHepp, ne, nHm,
                             K_H, K_He1, K_He2, ot; X=0.75, Y=0.25, N_H2_col=0.0,
                             K_H_noexp=nothing, K_He1_noexp=nothing, K_He2_noexp=nothing,
                             par=DEFAULT_HSPAR)

Evaluate smooth `N`-group mass opacities `(chi_R[g], kap_P[g], kap_E[g])` [cm² g⁻¹] and
exact Milne/Kirchhoff mass emissivity `emiss[g]` [erg g⁻¹ s⁻¹] directly from kinetic
species densities, `FreeEnergyEOS` Potekhin unbounding (`n = 1..16` + HHL94 dissolved
continuum), van Hoof (2014) free–free Gaunt tables, harmonic Kokubo (2024) LW scattering/Raman,
Klein–Nishina + degeneracy factors, and Cassisi (2007) electron conduction.

Zero artificial `log10(T) ∈ [5.3, 5.7]` grey blend and zero `1e-30 * ρ` opacity floor!
"""
function eval_multigroup_opacity!(chi_R::AbstractVector{T}, kap_P::AbstractVector{T},
                                  kap_E::AbstractVector{T}, emiss::AbstractVector{T},
                                  ρ, Tgas, E_g::AbstractVector, b_g::AbstractVector,
                                  nH, nHp, nH2, nHe, nHep, nHepp, ne, nHm,
                                  K_H, K_He1, K_He2, ot::GroupOpacityTable;
                                  X::Float64 = 0.75, Y::Float64 = 0.25,
                                  N_H2_col = zero(ρ),
                                  K_H_noexp = nothing, K_He1_noexp = nothing, K_He2_noexp = nothing,
                                  K_Hm1_noexp = nothing,
                                  par::HSPar = DEFAULT_HSPAR,
                                  cr_trip = nothing,
                                  sig_s_out::Union{Nothing,AbstractVector{T}} = nothing) where {T<:Real}
    pt = ot.pt
    ng = pt.ng
    kT = K_BOLTZ * Tgas
    inv_rho = one(T) / ρ
    Btot4pi = 4.0 * SIGMA_SB * Tgas^4

    # Spectral temperature T_spec derived from multigroup radiation field itself (equals Tgas in LTE!)
    T_spec = radiation_spectral_T(Tgas, E_g, b_g, pt)

    # Shared FreeEnergyEOS Potekhin unbounding & Boltzmann weights (or exact solved CR populations!)
    ne_pos = pval(ne) > 0.0 ? ne : zero(ne)
    nc     = ne_pos + nH + nH2 + nHe + nHep
    αH3    = par.α_ub_H^3
    αHe3   = par.α_ub_He^3

    has_cr = cr_trip !== nothing
    fH   = Vector{T}(undef, _NLEV_BF)
    fHe2 = Vector{T}(undef, _NLEV_BF)
    nH_sh   = Vector{T}(undef, _NLEV_BF)
    nHe2_sh = Vector{T}(undef, _NLEV_BF)
    if has_cr
        # Exact solved multilevel CR shell densities [cm⁻³] (summed over l sublevels!)
        fill!(nH_sh,   zero(T))
        fill!(nHe2_sh, zero(T))
        mH, mHe1, mHe2 = cr_trip.models
        @inbounds for i in 1:mH.N
            sn = mH.shell_n[i]
            sn <= _NLEV_BF && (nH_sh[sn] += cr_trip.H.n_lev[i])
        end
        @inbounds for i in 1:mHe2.N
            sn = mHe2.shell_n[i]
            sn <= _NLEV_BF && (nHe2_sh[sn] += cr_trip.He2.n_lev[i])
        end
        nHe1_1_cr = cr_trip.He1.n_lev[1]
        nHe1_2_cr = zero(T)
        @inbounds for i in 2:mHe1.N
            mHe1.shell_n[i] == 2 && (nHe1_2_cr += cr_trip.He1.n_lev[i])
        end
        inv_nH   = pval(nH)   > 0.0 ? one(T) / nH   : zero(T)
        inv_nHep = pval(nHep) > 0.0 ? one(T) / nHep : zero(T)
        @inbounds for n in 1:_NLEV_BF
            fH[n]   = nH_sh[n] * inv_nH
            fHe2[n] = nHe2_sh[n] * inv_nHep
        end
        fHe1_1 = pval(nHe) > 0.0 ? (nHe1_1_cr / nHe) : one(T)
        fHe1_2 = pval(nHe) > 0.0 ? (nHe1_2_cr / nHe) : zero(T)
    else
        ZH_s = zero(T)
        @inbounds for n in 1:_NLEV_BF
            En, gn, vn = HI_DATA[n]
            arg = -En / kT - nc * αH3 * (vn - HI_DATA[1][3])
            val = pval(arg) > -700.0 ? (gn * exp(arg)) : zero(T)
            fH[n] = val
            ZH_s += val
        end
        inv_ZH = one(T) / ZH_s
        @inbounds for n in 1:_NLEV_BF
            fH[n] *= inv_ZH
            nH_sh[n] = nH * fH[n]
        end

        ZHe2_s = zero(T)
        @inbounds for n in 1:_NLEV_BF
            En, gn, vn = HEII_DATA[n]
            arg = -En / kT - nc * αHe3 * (vn - HEII_DATA[1][3])
            val = pval(arg) > -700.0 ? (gn * exp(arg)) : zero(T)
            fHe2[n] = val
            ZHe2_s += val
        end
        inv_ZHe2 = one(T) / ZHe2_s
        @inbounds for n in 1:_NLEV_BF
            fHe2[n] *= inv_ZHe2
            nHe2_sh[n] = nHep * fHe2[n]
        end

        r_he1_2 = zero(T)
        for idx in 2:min(5, length(HEI_DATA))
            En, gn, vn = HEI_DATA[idx]
            arg = -En / kT - nc * αHe3 * (vn - HEI_DATA[1][3])
            pval(arg) > -700.0 && (r_he1_2 += gn * exp(arg))
        end
        fHe1_1 = one(T) / (one(T) + r_he1_2)
        fHe1_2 = r_he1_2 * fHe1_1
        nHe1_1_cr = nHe * fHe1_1
        nHe1_2_cr = nHe * fHe1_2
    end

    # Exact Milne recombination prefactors (exponentially cancelled with _b_group_scaled_chi!)
    has_noexp = (K_H_noexp !== nothing) && (K_He1_noexp !== nothing) && (K_He2_noexp !== nothing)
    cH_rec    = has_noexp ? (nHp   * ne_pos / K_H_noexp)   : (pval(K_H)   > 1e-200 ? (nHp   * ne_pos / K_H)   : zero(T))
    cHe1_rec  = has_noexp ? (nHep  * ne_pos / K_He1_noexp) : (pval(K_He1) > 1e-200 ? (nHep  * ne_pos / K_He1) : zero(T))
    cHe2_rec  = has_noexp ? (nHepp * ne_pos / K_He2_noexp) : (pval(K_He2) > 1e-200 ? (nHepp * ne_pos / K_He2) : zero(T))
    K_Hm1_val = K_Hm1_noexp !== nothing ? K_Hm1_noexp : (4.0 * (2.0 * π * M_E * kT / (H_PLANCK * H_PLANCK))^1.5)
    cHm_rec   = (nH_sh[1] * ne_pos) / K_Hm1_val

    # Relativistic Klein–Nishina + electron degeneracy + ungated Cassisi (2007) conduction!
    # (1 / κ_cond naturally vanishes as ~10⁻²³ at low ρ/T without any regime gate.)
    f_kn_deg = thermal_factor(Tgas) * degen_factor(ρ, Tgas)
    f_ff_deg = one(T) / (one(T) + FF_B * 2.7e11 * ρ / (Tgas * Tgas))^FF_P
    inv_κ_cond = one(T) / kappa_cond_comp(ρ, Tgas, X, Y, X + Y)

    sqrtT = sqrt(Tgas)
    n_z1  = nHp + nHep
    Pe    = ne_pos * kT

    gff_t1 = gaunt_ff_table(1)
    gff_t2 = gaunt_ff_table(2)

    # Scratch for LW harmonic subgrid smooth extinction (only allocated if LW group present)
    @inbounds for g in 1:ng
        i1 = pt.g_start[g]
        i2 = pt.g_start[g + 1] - 1
        ν_ref    = pt.ν_nodes[i1]
        E_lo_erg = pt.lo_ev[g] * EV_ERG

        wP_sum  = zero(T); aP_sum  = zero(T); aTh_sum = zero(T)
        sH1_sum = zero(T); sHe1_sum = zero(T); sHe2_sum = zero(T)
        sHm_sum = zero(T); em_hm_sum = zero(T)
        wE_sum  = zero(T); aE_sum  = zero(T); aSc_sum = zero(T)
        wR_sum  = zero(T); iR_sum  = zero(T)

        lws   = ot.lw_sub[g]
        xo_lw = lws === nothing ? nothing : Vector{T}(undef, i2 - i1 + 1)

        # Pre-accumulate HHL94 dissolved-level bound–free opacity on this group's nodes
        dh_list  = ot.dis_h[g]
        dhe_list = ot.dis_he2[g]

        for q in i1:i2
            ν  = pt.ν_nodes[q]
            dw = pt.w_dν[q]
            x_t  = (H_PLANCK * ν) / kT
            stim = pval(x_t) > 50.0 ? one(T) : -expm1(-x_t)

            # 1. H₂ CIA absorption [cm⁻¹]
            k22, k2he, k2h = cia_coeffs(ν, Tgas)
            α_cia = nH2 * (nH2 * k22 + nHe * k2he + nH * k2h)

            # 2. H⁻ free–free (thermal) vs H⁻ bound–free (non-LTE absorption + exact Milne emission)
            α_hm_ff = nH * Pe * k_hm_ff(ν, Tgas)
            s_hm_q  = pt.σ_hm[q]
            s_hm_st = s_hm_q > 0.0 ? (s_hm_q * stim) : zero(T)
            α_hm_bf = nHm * s_hm_st
            if s_hm_q > 0.0 && E_lo_erg < 0.99 * CHI_HM_ERG
                dE_hm = H_PLANCK * ν - CHI_HM_ERG
                if dE_hm >= 0.0
                    arg_hm = -dE_hm / kT
                    if pval(arg_hm) > -700.0
                        em_hm_sum += (8.0 * π * H_PLANCK / (C_LIGHT * C_LIGHT)) * (ν * ν * ν) * s_hm_q * exp(arg_hm) * dw
                    end
                end
            end

            # 3. Ion–electron free–free bremsstrahlung (exact van Hoof 2014 Gaunt + degeneracy)
            inv_ν3 = 1.0 / (ν * ν * ν)
            gff1 = gaunt_ff_eval(gff_t1, 1, Tgas, ν)
            gff2 = gaunt_ff_eval(gff_t2, 2, Tgas, ν)
            α_ff = (FF_KRAMERS * ne_pos / sqrtT) * inv_ν3 * stim * f_ff_deg *
                   (n_z1 * gff1 + 4.0 * nHepp * gff2)

            # 4. Excited-state bound–free (H I n=2..16, He I n=2, He II n=2..16)
            σH_exc   = zero(T)
            σHe2_exc = zero(T)
            for n in 2:_NLEV_BF
                sH  = ot.σ_h_bf[n, q]
                sH  > 0.0 && (σH_exc   += nH_sh[n]   * sH)
                sHe = ot.σ_he2_bf[n, q]
                sHe > 0.0 && (σHe2_exc += nHe2_sh[n] * sHe)
            end
            # Add HHL94 dissolved-level bound–free continuation below thresholds
            α_dis = zero(T)
            if !isempty(dh_list)
                for de in dh_list
                    de.q == q || continue
                    dv = _potekhin_v_cont(de.n_eff, 1) - HI_DATA[de.n][3]
                    d_frac = -expm1(-nc * αH3 * max(dv, 0.0))
                    α_dis += d_frac * nH_sh[de.n] * de.σ_edge
                end
            end
            if !isempty(dhe_list)
                for de in dhe_list
                    de.q == q || continue
                    dv = _potekhin_v_cont(de.n_eff, 2) - HEII_DATA[de.n][3]
                    d_frac = -expm1(-nc * αHe3 * max(dv, 0.0))
                    α_dis += d_frac * nHe2_sh[de.n] * de.σ_edge
                end
            end
            α_bf_exc = (σH_exc + nHe1_2_cr * ot.σ_he1_2[q] + σHe2_exc) * stim
            α_dis_st = α_dis * stim

            # 5. Ground-state bound–free cross sections (absorption vs exact Milne recombination)
            s_h1  = fH[1]   * ot.σ_h_bf[1, q]   * stim
            s_he1 = fHe1_1  * ot.σ_he1_1[q]     * stim
            s_he2 = fHe2[1] * ot.σ_he2_bf[1, q] * stim
            α_bf1_abs = nH_sh[1] * ot.σ_h_bf[1, q] * stim +
                        nHe1_1_cr * ot.σ_he1_1[q] * stim +
                        nHe2_sh[1] * ot.σ_he2_bf[1, q] * stim

            # Note: H₂ Lyman–Werner line self-shielding f_sh(N_H2, T) is applied once in
            # PrimordialNet's photodissociation rate (not duplicated into continuum opacity).
            # H⁻ bound–free absorption (α_hm_bf) is non-LTE and emits via exact Milne radiative
            # attachment (cHm_rec * ...), NEVER via thermal LTE nHm * 4π B_ν(T)!
            α_cont_th  = α_cia + α_hm_ff + α_ff + α_dis_st
            α_cont_abs = α_cont_th + α_hm_bf
            α_th    = has_cr ? α_cont_th  : (α_cont_th  + α_bf_exc)
            α_abs_P = has_cr ? α_cont_abs : (α_cont_abs + α_bf_exc + α_bf1_abs)
            α_abs_R = α_cont_abs + α_bf_exc + α_bf1_abs

            # 7. Smooth scattering (KN+degen Thomson + He I Rayleigh + H₂ Rayleigh [+ H(1s) if non-LW])
            α_scat_smooth = ne_pos * SIGMA_T * f_kn_deg + nHe * ot.σ_ray_he[q] + nH2 * ot.σ_ray_h2[q]
            if xo_lw !== nothing
                xo_lw[q - i1 + 1] = α_abs_R + α_scat_smooth
            end
            α_scat_tot = α_scat_smooth + (lws === nothing ? nH_sh[1] * ot.σ_ray_h[q] : zero(T))
            α_ext = α_abs_R + α_scat_tot

            BP, _   = _planck_B_dB_shifted(ν, ν_ref, Tgas)
            BE, dBE = _planck_B_dB_shifted(ν, ν_ref, T_spec)

            wP = BP * dw
            wE = BE * dw
            wR = dBE * dw

            wP_sum   += wP
            aTh_sum  += wP * α_th
            aP_sum   += wP * α_abs_P
            sH1_sum  += wP * s_h1
            sHe1_sum += wP * s_he1
            sHe2_sum += wP * s_he2
            sHm_sum  += wP * s_hm_st
            wE_sum   += wE
            aE_sum   += wE * α_abs_P
            aSc_sum  += wE * α_scat_tot
            if lws === nothing && pval(α_ext) > 0.0
                wR_sum += wR
                iR_sum += wR / α_ext
            end
        end

        inv_wP = one(T) / wP_sum
        κP_g  = (aP_sum  * inv_wP) * inv_rho
        κTh_g = (aTh_sum * inv_wP) * inv_rho
        κE_g  = (aE_sum  / wE_sum) * inv_rho
        σS_g  = (aSc_sum / wE_sum) * inv_rho

        # Exact harmonic Kokubo (2024) H(1s) Rayleigh + 5-branch Raman extinction in LW group!
        if lws !== nothing
            n1s = nH_sh[1]
            sd = zero(T); sr_acc = zero(T)
            ν_sub_ref = lws.ν[1]
            for m in eachindex(lws.ν)
                loc0 = lws.q0[m] - i1 + 1
                w_m  = lws.wa[m]
                χ_sm = (1.0 - w_m) * xo_lw[loc0] + w_m * xo_lw[loc0 + 1]
                χ_ν  = χ_sm + n1s * lws.st[m]
                pval(χ_ν) > 0.0 || continue
                _, dB_m = _planck_B_dB_shifted(lws.ν[m], ν_sub_ref, T_spec)
                sd     += dB_m
                sr_acc += dB_m / χ_ν
            end
            χR_rad = pval(sr_acc) > 0.0 ? (sd / sr_acc) * inv_rho : κE_g
        else
            χR_rad = pval(iR_sum) > 0.0 ? (wR_sum / iR_sum) * inv_rho : κE_g
        end

        # Fold Cassisi (2007) electron conduction directly into χ_R[g] (zero gate!)
        χR_g = one(T) / (one(T) / χR_rad + inv_κ_cond)

        # Exact Milne recombination emissivity (H⁻ radiative attachment + CR/Milne H I, He I, He II!)
        em_hm_g = if E_lo_erg >= 0.99 * CHI_HM_ERG
            cHm_rec * (sHm_sum * inv_wP) * _b_group_scaled_chi(pt, g, Tgas, CHI_HM_ERG) * Btot4pi * inv_rho
        else
            (cHm_rec * em_hm_sum) * inv_rho
        end
        em_g = κTh_g * b_g[g] * Btot4pi + em_hm_g
        if has_cr
            κ_bf_cr = (cr_trip.H.α_bf_net_g[g] + cr_trip.He1.α_bf_net_g[g] + cr_trip.He2.α_bf_net_g[g]) * inv_rho
            em_bf_cr = (cr_trip.H.α_E_sp_g[g] + cr_trip.He1.α_E_sp_g[g] + cr_trip.He2.α_E_sp_g[g]) * inv_rho
            κP_g += κ_bf_cr
            κE_g += κ_bf_cr
            em_g += em_bf_cr
        elseif has_noexp
            if g > 1 && E_lo_erg >= 0.99 * CHI_H_ERG
                em_g += cH_rec * (sH1_sum * inv_wP) * _b_group_scaled_chi(pt, g, Tgas, CHI_H_ERG) * Btot4pi * inv_rho
            elseif pval(sH1_sum) > 0.0 && pval(K_H) > 1e-200
                em_g += (nHp * ne_pos / K_H) * (sH1_sum * inv_wP) * b_g[g] * Btot4pi * inv_rho
            end
            if g > 1 && E_lo_erg >= 0.99 * CHI_HE1_ERG
                em_g += cHe1_rec * (sHe1_sum * inv_wP) * _b_group_scaled_chi(pt, g, Tgas, CHI_HE1_ERG) * Btot4pi * inv_rho
            elseif pval(sHe1_sum) > 0.0 && pval(K_He1) > 1e-200
                em_g += (nHep * ne_pos / K_He1) * (sHe1_sum * inv_wP) * b_g[g] * Btot4pi * inv_rho
            end
            if g > 1 && E_lo_erg >= 0.99 * CHI_HE2_ERG
                em_g += cHe2_rec * (sHe2_sum * inv_wP) * _b_group_scaled_chi(pt, g, Tgas, CHI_HE2_ERG) * Btot4pi * inv_rho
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
        if sig_s_out !== nothing
            # Consistent Rosseland-basis scattering opacity via group single-scattering albedo:
            # σ_s,eff = χR_rad * σS_g / (σS_g + κE_g) ∈ [0, χR_rad] — conserves photons identically
            # in pure scattering (κE_g = 0 => σ_s,eff = χR_rad) and vanishes for pure absorption (σS_g = 0).
            ext_E = σS_g + κE_g
            sig_s_out[g] = pval(ext_E) > 0.0 ? χR_rad * (σS_g / ext_E) : zero(T)
        end
    end
    return nothing
end

export LWSubgrid, DissolvedEntry, GroupOpacityTable, default_opac_mg6, default_opac_grey,
       build_opacity_table, get_opacity_table, eval_multigroup_opacity!

end # module MultigroupOpacity
