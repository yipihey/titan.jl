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
- Direct physical folding of Klein–Nishina (`thermal_factor`) and electron degeneracy
  (`degen_factor` + free–free degeneracy, evaluated with the free-electron density) into EVERY group —
  completely eliminating the artificial `log10(T) ∈ [5.3, 5.7]` grey blend and `α_th_floor = 1e-30 * ρ`!
- `chi_R[g]` is PURELY radiative.  Electron conduction (Cassisi et al. 2007, `kappa_cond_comp`) is NOT folded
  into the photon extinction; it is a gas-energy heat flux (see `electron_conduction_flux`, Residuals row 6e).
- Exact Milne/Kirchhoff emissivity: `emiss = 4π κ_P B_g` whenever the populations are at their Saha values (the H⁻ induced term
  uses the Saha population of the actual n_e; away from Saha the net opacity and the spontaneous
  emission differ as they must).  The VEF source function is `vef_source` (net κ_P, no stimulated term).
"""
module MultigroupOpacity

using ..Constants: C_LIGHT, H_PLANCK, K_BOLTZ, EV_ERG, SIGMA_T, SIGMA_SB, A_RAD, M_E, M_H, M_HE, M_AMU,
                   CHI_HM_ERG, CHI_H_ERG, CHI_HE1_ERG, CHI_HE2_ERG, DEFAULT_MG6_EDGES_EV,
                   TITAN_MAX_SLOTS, titan_slot
using ..FermiDirac: pval
using ..FreeEnergyEOS: HI_DATA, HEI_DATA, HEII_DATA, DEFAULT_HSPAR, HSPar, lnZ_atom
using ..HighTOpacity: thermal_factor, degen_factor, FF_B, FF_P
using ..AtomicData: KRAMERS_C, FF_KRAMERS, gaunt_bf, sigma_hm_bf, k_hm_ff, sigma_hyd_bf,
                    sigma_he1_bf, gaunt_ff, gaunt_ff_table, gaunt_ff_eval,
                    sigma_ray_H_low, sigma_ray_He, sigma_ray_H2,
                    KOKUBO_EPS0, KOKUBO_EPS1, kokubo_lw_table, h2_lw_shield
import ..CollisionInduced as CIA
using ..ModelAtom: CR_SUMMARY_MAXG, CRTripletSummary, solve_cr_triplet, solve_cr_triplet_summary
using ..FreeEnergyEOS: EOSConvergenceError
using ..PrimordialNet: GroupPhotoTable, get_photo_table, radiation_spectral_T, equilibrium_constants, _scx, _he1_ion_ub_shift
using ..MultigroupRad: planck_tail, planck_frac_scaled

const _INV_PI4_15 = 15.0 / (π^4)
const _RY_ERG     = 13.605693122994 * EV_ERG
const _NLEV_BF    = 16 # H I & He II bound–free levels matching FreeEnergyEOS HI_DATA/HEII_DATA
const _LWSTRIDE   = 8
const _SLOT_OPAC_SH_WS = [Dict{DataType,Any}() for _ in 1:TITAN_MAX_SLOTS]
@inline function _get_opac_sh_ws(::Type{T}) where {T}
    s = titan_slot()
    d = s > 0 ? (@inbounds _SLOT_OPAC_SH_WS[s]) :
        get!(() -> Dict{DataType,Any}(), task_local_storage(), :titan_opac_sh_ws)::Dict{DataType,Any}
    p = get(d, T, nothing)
    if p === nothing
        p = (Vector{T}(undef, _NLEV_BF), Vector{T}(undef, _NLEV_BF))
        d[T] = p
    end
    return p::Tuple{Vector{T},Vector{T}}
end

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
    cia::Union{Nothing,CIA.Projection}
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

function build_opacity_table(ng::Int, edges_ev::Vector{Float64};cia=nothing)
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
        elseif ε_h < 1.0 - 1.0 / 1600.0
            # Smooth non-resonant fallback for non-LW groups up to the n_eff = 40 series-limit cut; LW group uses LWSubgrid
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
                             σ_ray_h, σ_ray_he, σ_ray_h2, dis_h, dis_he2, lw_sub, cia)
end

const _OPAC_LOCK  = ReentrantLock()
const _OPAC_CACHE = Dict{Tuple{Int,Vector{Float64}},GroupOpacityTable}()
const _CIA_CACHE = Dict{Tuple{Int,Vector{Float64},String},GroupOpacityTable}()

# Resolve the verified inputs once, before any residual, including at
# restart. Never substitute the historical table for missing data.
function register_cia!(load,pt,transitions,sha)
    isempty(sha) && throw(ArgumentError("Missing CIA manifest identity"))
    cia = CIA.project(load,pt,transitions)
    table = build_opacity_table(pt.ng,pt.edges_ev;cia)
    lock(_OPAC_LOCK) do
        get!(_CIA_CACHE,(pt.ng,copy(pt.edges_ev),sha),table)
    end
end
const _DEFAULT_MG6_OPAC_VEC = collect(DEFAULT_MG6_EDGES_EV)
const _DEFAULT_OPAC_MG6  = build_opacity_table(6, _DEFAULT_MG6_OPAC_VEC)
const _DEFAULT_OPAC_GREY = build_opacity_table(1, Float64[])
@inline default_opac_mg6()  = _DEFAULT_OPAC_MG6
@inline default_opac_grey() = _DEFAULT_OPAC_GREY

function get_opacity_table(ng::Int, edges_ev::Vector{Float64}, cia_sha::String="")
    if !isempty(cia_sha)
        return lock(_OPAC_LOCK) do
            get(_CIA_CACHE,(ng,edges_ev,cia_sha)) do
                throw(ArgumentError("No verified collision-induced absorption tables for this grid and manifest"))
            end
        end
    end
    if ng == 6 && edges_ev == _DEFAULT_MG6_OPAC_VEC
        return _DEFAULT_OPAC_MG6
    elseif ng == 1 && isempty(edges_ev)
        return _DEFAULT_OPAC_GREY
    end
    key = (ng, edges_ev)
    lock(_OPAC_LOCK) do
        t = get(_OPAC_CACHE, key, nothing)
        t === nothing || return t
        t = build_opacity_table(ng, edges_ev)
        _OPAC_CACHE[(ng, copy(edges_ev))] = t
        return t
    end
end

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

"""`(E_lo,g - χ_erg) / kT` for group `g`: `b_g(T) exp(χ_erg/kT) = bs_g exp(-dx)` with `bs_g = b_g exp(x_lo)`."""
@inline _dx_chi(pt::GroupPhotoTable, g::Int, T, χ_erg::Float64) = (pt.lo_ev[g] * EV_ERG - χ_erg) / (K_BOLTZ * T)

"""`bs_g = b_g(T) exp(x_lo)` (scaled Planck group fraction, finite for every `x_lo`)."""
@inline function _b_group_scaled_bs(pt::GroupPhotoTable, g::Int, T)
    kT   = K_BOLTZ * T
    x_lo = (pt.lo_ev[g] * EV_ERG) / kT
    x_hi = isfinite(pt.hi_ev[g]) ? (pt.hi_ev[g] * EV_ERG) / kT : Inf
    return planck_frac_scaled(x_lo, x_hi)
end

# Potekhin unbounding volume for arbitrary continuous effective quantum number n_eff (HHL94)
@inline _potekhin_v_cont(n_eff::Float64, Z::Int) =
    (4.0 * π / 3.0) * (((n_eff * n_eff) * 5.29177210903e-9 / Z)^3)

@inline function _vef_extinction(κP, σS, ρ, T)
    den = κP + σS
    pval(den) > 0.0 || throw(EOSConvergenceError(Float64(pval(ρ)), Float64(pval(T)), Float64(pval(den)),
                                                 "vef_source: kappa_P + sigma_S <= 0"))
    return den
end

"""
    vef_source(emiss, κ_P, σ_S, E, ρ, T) -> S [erg s⁻¹ cm⁻² sr⁻¹]

VEF source function of a group, `S = (η/4π + σ_S J)/(κ_P + σ_S)` with the spontaneous emissivity `η = emiss`, the NET Planck
mean `κ_P` (stimulated emission already subtracted: it must not be counted again as a source), the scattering opacity `σ_S`
and `J = cE/4π`.  Exactly `B_g` in an LTE bath (`η/4π = κ_P B_g`, `J = B_g`) for any `σ_S`, and `B_g` for `σ_S = 0` for any `J`.
`κ_P + σ_S <= 0` (net gain without scattering) has no source function: the typed trial-failure error is raised (the stage
driver rejects the step).  The energy and flux equations are not affected.
"""
@inline function vef_source(emiss, κP, σS, E, ρ, T)
    den = _vef_extinction(κP, σS, ρ, T)
    return (emiss + σS * C_LIGHT * E) / (4.0 * π * den)
end

"""
    electron_mass_density(n_e, X, Y) -> ρ_e [g cm⁻³]

Free-electron mass-density equivalent `ρ_e = n_e · (mass per electron of the fully ionized H/He gas)
= n_e / (X/m_H + 2Y/m_He)`.  Equals ρ at full ionization (the published degeneracy formulas, written for a fully ionized
gas, are then recovered exactly), and 0 in a neutral gas.  Used for the electron-degeneracy corrections only.
"""
@inline function electron_mass_density(n_e, X, Y)
    z_rem = one(X + Y) - X - Y
    denom = X / M_H + 2.0 * Y / M_HE + (pval(z_rem) > 0.0 ? z_rem / (2.0 * M_AMU) : zero(z_rem))
    return pval(denom) > 1.0e-30 ? (n_e / denom) : (n_e * (2.0 * M_AMU))
end

"""
    eval_multigroup_opacity!(chi_R, kap_P, kap_E, emiss,
                             ρ, T, E_g, b_g, nH, nHp, nH2, nHe, nHep, nHepp, ne, nHm,
                             ot; X=0.75, Y=0.25, N_H2_col=0.0, lnK_Hm1=nothing,
                             par=DEFAULT_HSPAR)

Evaluate smooth `N`-group mass opacities `(chi_R[g], kap_P[g], kap_E[g])` [cm² g⁻¹] and
exact Milne/Kirchhoff mass emissivity `emiss[g]` [erg g⁻¹ s⁻¹] directly from kinetic
species densities, `FreeEnergyEOS` Potekhin unbounding (`n = 1..16` + HHL94 dissolved
continuum), van Hoof (2014) free–free Gaunt tables, harmonic Kokubo (2024) LW scattering/Raman,
Klein–Nishina + degeneracy factors (degeneracy evaluated at the free-electron density).
`chi_R[g]` is the purely radiative Rosseland-basis extinction (no conduction).
`kap_P[g]` is the NET (stimulated-emission-corrected) Planck mean; `sig_s_out[g]` is the E-weighted scattering opacity `σ_S,g`.
`emiss[g]` is the spontaneous emissivity η (Kirchhoff `η = 4π κ_P B_g` in LTE); the VEF source function is
`vef_source(emiss, κ_P, σ_S, E)`.  The H⁻ induced term uses the Saha population of the actual n_e (the HHL94 dissolved levels keep the thermal Kirchhoff form).

Zero artificial `log10(T) ∈ [5.3, 5.7]` grey blend and zero `1e-30 * ρ` opacity floor!
"""
function eval_multigroup_opacity!(chi_R::AbstractVector{T}, kap_P::AbstractVector{T},
                                  kap_E::AbstractVector{T}, emiss::AbstractVector{T},
                                  ρ, Tgas, E_g::AbstractVector, b_g::AbstractVector,
                                  nH, nHp, nH2, nHe, nHep, nHepp, ne, nHm,
                                  ot::GroupOpacityTable;
                                  X = 0.75, Y = 0.25,
                                  n_I = zero(ρ),
                                  n_z2_I = zero(ρ),
                                  N_H2_col = zero(ρ),
                                  lnK_Hm1 = nothing,
                                  par::HSPar = DEFAULT_HSPAR,
                                  cr_trip = nothing, line_background = nothing,
                                  sig_s_out::Union{Nothing,AbstractVector{T}} = nothing) where {T<:Real}
    pt = ot.pt
    ng = pt.ng
    kT = K_BOLTZ * Tgas
    inv_rho = one(T) / ρ
    Btot4pi = 4.0 * SIGMA_SB * Tgas^4
    cia = ot.cia
    binary = cia === nothing ? nothing : CIA.brackets(cia.spectrum,Tgas)

    # In each band the photon shape is Planckian at the gas temperature.
    # Its normalization is set by the evolved band energy.
    T_spec = radiation_spectral_T(Tgas, E_g, b_g, pt)

    # Shared FreeEnergyEOS Potekhin unbounding & Boltzmann weights (or exact solved CR populations!)
    ne_pos = pval(ne) > 0.0 ? ne : zero(ne)
    nc     = ne_pos + nH + nH2 + nHe + nHep + n_I
    αH3    = par.α_ub_H^3
    αHe3   = par.α_ub_He^3

    # Unified multilevel CR atom populations (compute if caller did not pass pre-solved cr_trip)
    cr = if cr_trip !== nothing
        cr_trip
    else
        eqk = equilibrium_constants(Tgas, nH2, nH, nHp, nHe, nHep, nHepp, ne; par)
        _, dμ_H, dμ_Hp, dμ_He, dμ_Hep, dμ_Hepp, dμ_e = eqk.dμ
        dlnZ_H   = lnZ_atom(HI_DATA,   Tgas, nc, αH3)  - eqk.lnZH_id
        dlnZ_He  = lnZ_atom(HEI_DATA,  Tgas, nc, αHe3) - eqk.lnZHe_id
        dlnZ_Hep = lnZ_atom(HEII_DATA, Tgas, nc, αHe3) - eqk.lnZHep_id
        dmu_H   = (dμ_H   + dlnZ_H)   - dμ_Hp   - dμ_e
        dmu_He2 = (dμ_Hep + dlnZ_Hep) - dμ_Hepp - dμ_e
        dmu_He1 = (dμ_He  + dlnZ_He)  - (dμ_Hep + dlnZ_Hep) - dμ_e - _he1_ion_ub_shift(nc * αHe3 * HEII_DATA[1][3])
        if ng <= CR_SUMMARY_MAXG
            solve_cr_triplet_summary(Tgas, ne, nH, nHp, nHe, nHep, nHepp,
                                     E_g, ng, pt.edges_ev;
                                     nc = nc, α3_H = αH3, α3_He = αHe3,
                                     dmu_H = dmu_H, dmu_He1 = dmu_He1, dmu_He2 = dmu_He2)
        else
            solve_cr_triplet(Tgas, ne, nH, nHp, nHe, nHep, nHepp,
                             E_g, ng, pt.edges_ev;
                             nc = nc, α3_H = αH3, α3_He = αHe3,
                             dmu_H = dmu_H, dmu_He1 = dmu_He1, dmu_He2 = dmu_He2)
        end
    end
    nH_sh, nHe2_sh = _get_opac_sh_ws(T)
    nHe1_1_cr, nHe1_2_cr = if cr isa CRTripletSummary
        @inbounds for s in 1:_NLEV_BF
            nH_sh[s]   = convert(T, cr.H.n_sh[s])
            nHe2_sh[s] = convert(T, cr.He2.n_sh[s])
        end
        (convert(T, cr.He1.n_sh[1]), convert(T, cr.He1.n_sh[2]))
    else
        fill!(nH_sh, zero(T))
        fill!(nHe2_sh, zero(T))
        mH, mHe1, mHe2 = cr.models
        @inbounds for i in 1:mH.N
            sn = mH.shell_n[i]
            sn <= _NLEV_BF && (nH_sh[sn] += cr.H.n_lev[i])
        end
        @inbounds for i in 1:mHe2.N
            sn = mHe2.shell_n[i]
            sn <= _NLEV_BF && (nHe2_sh[sn] += cr.He2.n_lev[i])
        end
        n1_he1 = convert(T, cr.He1.n_lev[1])
        n2_he1 = zero(T)
        @inbounds for i in 2:mHe1.N
            mHe1.shell_n[i] == 2 && (n2_he1 += cr.He1.n_lev[i])
        end
        (n1_he1, n2_he1)
    end

    # H⁻ Milne radiative attachment prefactor (exponentially cancelled with _b_group_scaled_chi)
    # c_Hm_rec = n_H(1s) n_e / K_Hm1 is applied in log form (`_scx`): K_Hm1 = exp(lnK_Hm1) underflows/overflows
    # when the excess chemical potential of H is O(10²-10³) kT (dense hot plasma), where n_H(1s) is 1e-100 or less.
    lnK_Hm1_val = lnK_Hm1 !== nothing ? lnK_Hm1 :
                  log(4.0 * (2.0 * π * M_E * kT / (H_PLANCK * H_PLANCK))^1.5)

    # Relativistic Klein–Nishina + electron degeneracy + ungated Cassisi (2007) conduction!
    # (1 / κ_cond naturally vanishes as ~10⁻²³ at low ρ/T without any regime gate.)
    # Degeneracy corrections are functions of the FREE-electron density: ρ_e = n_e · (mass per electron of the fully
    # ionized H/He gas) = n_e / (X/m_H + 2Y/m_He) equals ρ at full ionization (recovering the published formulas
    # exactly) and 0 in a neutral gas.  Conduction is NOT folded into the photon extinction (gas-energy flux).
    ρ_e = electron_mass_density(ne_pos, X, Y)
    f_kn_deg = thermal_factor(Tgas) * degen_factor(ρ_e, Tgas)
    f_ff_deg = one(T) / (one(T) + FF_B * 2.7e11 * ρ_e / (Tgas * Tgas))^FF_P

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
            # CIA here enters only the harmonic total extinction. The
            # thermal averages use a separate, resolved frequency grid.
            α_cia = cia === nothing ? zero(T) : CIA.absorption(cia.spectrum,q,binary,nH2,nHe,nH)

            # 2. H⁻ free–free (thermal) vs H⁻ bound–free (non-LTE absorption + exact Milne emission)
            α_hm_ff = nH * Pe * k_hm_ff(ν, Tgas)
            s_hm_q  = pt.σ_hm[q]
            s_hm_st = s_hm_q > 0.0 ? (s_hm_q * stim) : zero(T)
            # Net absorption σ (n(H⁻) - n*(H⁻) e^{-hν/kT}): the induced attachment term uses the SAHA population n* = n(H 1s) n_e / K
            # of the actual n_e, n_H (the same n* that sets the Milne spontaneous emission below, ∝ n* σ e^{-(hν-χ)/kT} with
            # c_Hm = n* e^{-χ/kT}), not the non-LTE n(H⁻): κ_net = n*σ(1-e^{-x}) = η/(4πB) exactly when n(H⁻) = n*.
            st_hm = zero(T)
            if s_hm_q > 0.0
                dE_hm = H_PLANCK * ν - CHI_HM_ERG
                if dE_hm >= 0.0
                    arg_hm = -dE_hm / kT
                    if pval(arg_hm) > -700.0
                        st_hm = s_hm_q * _scx(-lnK_Hm1_val + arg_hm, nH_sh[1], ne_pos)
                        if E_lo_erg < 0.99 * CHI_HM_ERG
                            em_hm_sum += (8.0 * π * H_PLANCK / (C_LIGHT * C_LIGHT)) * (ν * ν * ν) * s_hm_q * exp(arg_hm) * dw
                        end
                    end
                end
            end
            α_hm_bf = s_hm_q > 0.0 ? (nHm * s_hm_q - st_hm) : zero(T)

            # 3. Ion–electron free–free bremsstrahlung (exact van Hoof 2014 Gaunt + degeneracy + ionized Z>2 metals)
            inv_ν3 = 1.0 / (ν * ν * ν)
            gff1 = gaunt_ff_eval(gff_t1, 1, Tgas, ν)
            gff2 = gaunt_ff_eval(gff_t2, 2, Tgas, ν)
            α_ff = (FF_KRAMERS * ne_pos / sqrtT) * inv_ν3 * stim * f_ff_deg *
                   (n_z1 * gff1 + (4.0 * nHepp + n_z2_I) * gff2)

            # 4. Excited-state bound–free (for harmonic Rosseland extinction; Planck/energy bf comes from unified CR)
            σH_exc   = zero(T)
            σHe2_exc = zero(T)
            for n in 2:_NLEV_BF
                sH  = ot.σ_h_bf[n, q]
                sH  > 0.0 && (σH_exc   += nH_sh[n]   * sH)
                sHe = ot.σ_he2_bf[n, q]
                sHe > 0.0 && (σHe2_exc += nHe2_sh[n] * sHe)
            end
            # Add HHL94 dissolved-level bound–free continuation below thresholds (plus undissolved n_eff >= 40
            # Doppler-merged series-limit quasi-continuum resonant scattering so low-density Lyman/He II groups
            # have continuous extinction across [1 - 1/1600, 1] χ without spurious sub-threshold Rosseland windows).
            α_dis = zero(T)
            α_qcont_scat = zero(T)
            if !isempty(dh_list)
                for de in dh_list
                    de.q == q || continue
                    dv = _potekhin_v_cont(de.n_eff, 1) - HI_DATA[de.n][3]
                    arg_ub = -nc * αH3 * max(dv, 0.0)
                    d_frac = -expm1(arg_ub)
                    b_frac = exp(arg_ub)
                    α_tot_de = nH_sh[de.n] * de.σ_edge
                    α_dis += d_frac * α_tot_de
                    α_qcont_scat += b_frac * α_tot_de * stim
                end
            end
            if !isempty(dhe_list)
                for de in dhe_list
                    de.q == q || continue
                    dv = _potekhin_v_cont(de.n_eff, 2) - HEII_DATA[de.n][3]
                    arg_ub = -nc * αHe3 * max(dv, 0.0)
                    d_frac = -expm1(arg_ub)
                    b_frac = exp(arg_ub)
                    α_tot_de = nHe2_sh[de.n] * de.σ_edge
                    α_dis += d_frac * α_tot_de
                    α_qcont_scat += b_frac * α_tot_de * stim
                end
            end
            α_dis_st = α_dis * stim
            α_bf_exc = (σH_exc + nHe1_2_cr * ot.σ_he1_2[q] + σHe2_exc) * stim

            # 5. Ground-state bound–free extinction (for harmonic Rosseland mean; exact CR bf added below)
            α_bf1_abs = nH_sh[1] * ot.σ_h_bf[1, q] * stim +
                        nHe1_1_cr * ot.σ_he1_1[q] * stim +
                        nHe2_sh[1] * ot.σ_he2_bf[1, q] * stim

            # Note: H₂ Lyman–Werner line self-shielding f_sh(N_H2, T) is applied once in
            # PrimordialNet's photodissociation rate (not duplicated into continuum opacity).
            # H⁻ bound–free absorption (α_hm_bf) is non-LTE and emits via exact Milne radiative
            # attachment (cHm_rec * ...), NEVER via thermal LTE nHm * 4π B_ν(T)!
            # All H I, He I, He II bound–free absorption/stimulated/recombination come from the unified CR atom.
            α_cont_th  = α_hm_ff + α_ff + α_dis_st
            α_cont_abs = α_cont_th + α_hm_bf
            α_th    = α_cont_th
            α_abs_P = α_cont_abs
            α_abs_R = α_cont_abs + α_bf_exc + α_bf1_abs + α_cia

            # 7. Smooth scattering (KN+degen Thomson + He I Rayleigh + H₂ Rayleigh + series-limit quasi-continuum [+ H(1s) if non-LW])
            α_scat_smooth = ne_pos * SIGMA_T * f_kn_deg + nHe * ot.σ_ray_he[q] + nH2 * ot.σ_ray_h2[q] + α_qcont_scat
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

        χR_g = χR_rad

        # Exact Milne recombination emissivity (H⁻ radiative attachment + unified CR H I, He I, He II!)
        em_hm_g = if E_lo_erg >= 0.99 * CHI_HM_ERG
            _scx(-lnK_Hm1_val - _dx_chi(pt, g, Tgas, CHI_HM_ERG), nH_sh[1], ne_pos) *
                (sHm_sum * inv_wP) * _b_group_scaled_bs(pt, g, Tgas) * Btot4pi * inv_rho
        else
            (_scx(-lnK_Hm1_val, nH_sh[1], ne_pos) * em_hm_sum) * inv_rho
        end
        κ_bf_cr  = (cr.H.α_bf_net_g[g] + cr.He1.α_bf_net_g[g] + cr.He2.α_bf_net_g[g]) * inv_rho
        em_bf_cr = (cr.H.α_E_sp_g[g]   + cr.He1.α_E_sp_g[g]   + cr.He2.α_E_sp_g[g])   * inv_rho
        κP_g += κ_bf_cr
        κE_g += κ_bf_cr
        em_g  = κTh_g * b_g[g] * Btot4pi + em_hm_g + em_bf_cr

        # A line sees the monochromatic CIA coefficient, so retain the
        # other sources separately before adding the thermal mean.
        if line_background !== nothing
            line_background[1][g] = κP_g
            line_background[2][g] = em_g
        end
        if cia !== nothing && !isempty(cia.groups[g])
            κcia = CIA.mean(cia,pt,g,Tgas,binary,nH2,nHe,nH)*inv_rho
            κP_g += κcia
            κE_g += κcia
            em_g += κcia * b_g[g] * Btot4pi
        end

        chi_R[g] = χR_g
        kap_P[g] = κP_g
        kap_E[g] = κE_g
        emiss[g] = em_g
        sig_s_out !== nothing && (sig_s_out[g] = σS_g)
    end
    return nothing
end

export LWSubgrid, DissolvedEntry, GroupOpacityTable, default_opac_mg6, default_opac_grey,
       build_opacity_table, get_opacity_table, eval_multigroup_opacity!, electron_mass_density, vef_source

end # module MultigroupOpacity
