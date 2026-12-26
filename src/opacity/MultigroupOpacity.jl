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

using ForwardDiff
using ..Constants: C_LIGHT, H_PLANCK, K_BOLTZ, EV_ERG, SIGMA_T, SIGMA_SB, A_RAD, M_E, M_H, M_HE, M_AMU,
                   CHI_HM_ERG, CHI_H_ERG, CHI_HE1_ERG, CHI_HE2_ERG, DEFAULT_MG6_EDGES_EV,
                   TITAN_MAX_SLOTS, titan_slot
using ..FermiDirac: pval
using ..FreeEnergyEOS: HI_DATA, HEI_DATA, HEII_DATA, DEFAULT_HSPAR, HSPar, lnZ_atom
using ..HighTOpacity: thermal_factor, degen_factor, FF_B, FF_P
using ..AtomicData: KRAMERS_C, FF_KRAMERS, RY_ERG, GauntTable, _lag4,
                    _AFF1, _BFF1, _CFF1, _DFF1, _EFF1, _FFF1,
                    _AFF2, _BFF2, _CFF2, _DFF2, _EFF2, _FFF2,
                    gaunt_bf, sigma_hm_bf, k_hm_ff, sigma_hyd_bf,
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

# 1-lane temperature jet types for AD-exact O(1)-lane evaluation + chain-rule lifting
const _OpJet1 = ForwardDiff.Dual{Nothing,Float64,1}
const _OpJet2 = ForwardDiff.Dual{Nothing,_OpJet1,1}

@inline _op_jet_type(::Type{Float64}) = Float64
@inline _op_jet_type(::Type{ForwardDiff.Dual{Tag,V,C}}) where {Tag,V,C} = ForwardDiff.Dual{Nothing,_op_jet_type(V),1}
@inline _op_t_jet(::Type{Float64}, t::Float64) = t
@inline function _op_t_jet(::Type{ForwardDiff.Dual{Tag,V,C}}, t::Float64) where {Tag,V,C}
    J = _op_jet_type(V)
    return ForwardDiff.Dual{Nothing,J,1}(_op_t_jet(V, t), ForwardDiff.Partials{1,J}((one(J),)))
end

@inline _op_zero_partials(v::ForwardDiff.Dual{Tag,Float64,W}) where {Tag,W} =
    all(p -> p === 0.0, ForwardDiff.partials(v).values)
@inline _op_poszero_dual(v::ForwardDiff.Dual{Tag,Float64,W}) where {Tag,W} =
    ForwardDiff.value(v) === 0.0 && _op_zero_partials(v)

@inline _op_lift_jet1(::Type{Float64}, x::_OpJet1, ::Float64, ::Bool) = ForwardDiff.value(x)
@inline function _op_lift_jet1(::Type{S}, x::_OpJet1, Ts::S, t_const::Bool) where {Tag,W,S<:ForwardDiff.Dual{Tag,Float64,W}}
    if t_const
        p0 = ForwardDiff.partials(x)[1] * 0.0
        return S(ForwardDiff.value(x), ForwardDiff.Partials{W,Float64}(ntuple(_ -> p0, Val(W))))
    end
    return S(ForwardDiff.value(x), ForwardDiff.partials(x)[1] * ForwardDiff.partials(Ts))
end

@inline _op_lift_gen(::Type{S}, x::Float64, ::S) where {S} = convert(S, x)
@inline function _op_lift_gen(::Type{S}, x::ForwardDiff.Dual{Tag1,Float64,1},
                              Ts::S) where {Tag,W,S<:ForwardDiff.Dual{Tag,Float64,W},Tag1}
    return _op_lift_jet1(S, _OpJet1(ForwardDiff.value(x), ForwardDiff.partials(x)), Ts, _op_zero_partials(Ts))
end
@inline function _op_lift_gen(::Type{S}, x::ForwardDiff.Dual{TagJ,X,1},
                              Ts::S) where {Tag,TagV,W,V<:ForwardDiff.Dual{TagV,Float64,W},C,S<:ForwardDiff.Dual{Tag,V,C},TagJ,X}
    tv = ForwardDiff.value(Ts)
    val_V = _op_lift_gen(V, ForwardDiff.value(x), tv)
    der_V = _op_lift_gen(V, ForwardDiff.partials(x)[1], tv)
    z_prod = der_V * zero(V)
    ps = ForwardDiff.partials(Ts).values
    return S(val_V, ForwardDiff.Partials{C,V}(ntuple(Val(C)) do c
        pc = @inbounds ps[c]
        _op_poszero_dual(pc) ? z_prod : (der_V * pc)
    end))
end
@inline function _op_lift_gen(::Type{S}, x::ForwardDiff.Dual{Tag,X,1}, Ts::S) where {S<:ForwardDiff.Dual,Tag,X}
    tv = ForwardDiff.value(Ts)
    V = typeof(tv)
    return S(_op_lift_gen(V, ForwardDiff.value(x), tv), _op_lift_gen(V, ForwardDiff.partials(x)[1], tv) * ForwardDiff.partials(Ts))
end

"""Harmonic Kokubo (2024) H(1s) Rayleigh + 5-branch Raman subgrid for an LW group (v1 `G2Opacity.lwsub`)."""
struct LWSubgrid
    ν::Vector{Float64}
    st::Vector{Float64}   # harmonic-mean total σ_1s + σ_Ram [cm²]
    sr::Vector{Float64}   # harmonic-weighted Raman σ_Ram [cm²]
    q0::Vector{Int}       # lower bracketing node index in GroupOpacityTable flat arrays
    wa::Vector{Float64}   # linear interpolation weight in [0, 1]
end

# C² Quintic-Hermite ln(T) spline parameters for compressed LW derivative-Planck weights
const _LWTAB_TMIN   = 5.0
const _LWTAB_TMAX   = 1.0e9
const _LWTAB_NINT   = 384
const _LWTAB_UMIN   = log(_LWTAB_TMIN)
const _LWTAB_UMAX   = log(_LWTAB_TMAX)
const _LWTAB_DU     = (_LWTAB_UMAX - _LWTAB_UMIN) / _LWTAB_NINT
const _LWTAB_DU2    = _LWTAB_DU * _LWTAB_DU
const _LWTAB_INV_DU = 1.0 / _LWTAB_DU
const _LWTAB_TKNOT  = Float64[exp(_LWTAB_UMIN + (k - 1) * _LWTAB_DU) for k in 1:(_LWTAB_NINT + 1)]
const _LWTAB_INVT   = Float64[1.0 / T for T in _LWTAB_TKNOT]

"""
Stieltjes–Padé `[1/2]` Lebesgue-compressed LW harmonic subgrid (`<= 56` sorted quantile bins)
with `C²` Quintic-Hermite `ln(T)` pre-tabulated normalized `dB/dT` weights:
exact as `n_1s -> 0` (both value and `∂/∂n_1s`), exact harmonic mean as `n_1s -> ∞`,
`< 5e-6` across intermediate optical depths, and zero runtime `exp`/`expm1` calls.
"""
struct _LWCompSubgrid
    nbins::Int
    n_gl::Int
    ν_ref::Float64
    loc0::Vector{Int}       # 1-based local GL interval index (q0 - i1 + 1)
    wa::Vector{Float64}     # linear interpolation weight in [0, 1]
    ν_mean::Vector{Float64} # bin mean frequency [Hz] (fallback outside [_LWTAB_TMIN, _LWTAB_TMAX])
    cnt::Vector{Float64}    # number of raw subgrid points in bin
    st_A::Vector{Float64}   # arithmetic mean σ_tot [cm²]
    st_H::Vector{Float64}   # harmonic mean σ_tot [cm²]
    st_P::Vector{Float64}   # √(st_A * st_H) [cm²]
    st_AP::Vector{Float64}  # st_A + st_P [cm²]
    knots::Matrix{Float64}  # (3 * nbins) × (_LWTAB_NINT + 1) Quintic-Hermite knots for W_b(T) = (Σ_{m∈b} dB_m) / (Σ dB)
end

"""Dissolved-level bound–free entry (Hubeny, Hummer & Lanz 1994, A&A 282, 151)."""
struct DissolvedEntry
    q::Int                # flat frequency node index
    n::Int                # lower principal quantum number (1.._NLEV_BF-1)
    n_eff::Float64        # effective upper quantum number n* = 1 / √(1/n² - ν/ν_1)
    σ_edge::Float64       # threshold Kramers-Gaunt cross section at ν [cm²]
end

const _OPAC_TABLE_UID = Threads.Atomic{Int}(0)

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
    # Precomputed O(1) node & CSR tables for fast 1-lane jet evaluation
    uid::Int
    hν_k::Vector{Float64}            # H_PLANCK * ν_q / K_BOLTZ [K]
    dhν_k::Vector{Float64}           # H_PLANCK * (ν_q - ν_ref_g) / K_BOLTZ [K]
    c0_dw::Vector{Float64}           # (2 h ν_q³ / c²) * w_dν[q]
    rj_dw::Vector{Float64}           # (2 k_B ν_q² / c²) * w_dν[q]
    em_hm_pref::Vector{Float64}      # (8π h / c²) * ν_q³ * σ_hm[q] * w_dν[q]
    dE_hm_shift_k::Vector{Float64}   # (hν_q - max(E_lo_g, χ_Hm)) / K_BOLTZ [K]
    dE_hm_raw_k::Vector{Float64}     # (hν_q - χ_Hm) / K_BOLTZ [K]
    hm_bf_active::Vector{Bool}       # σ_hm[q] > 0 && hν_q >= χ_Hm
    g_has_hm_bf::Vector{Bool}        # any node in group g has hm_bf_active
    g_dE_hm_lo_k::Vector{Float64}    # max(E_lo_g - χ_Hm, 0) / K_BOLTZ [K]
    hm_ff_active::Vector{Bool}       # λ_q > 0.1823 μm
    hm_ff_c::Matrix{Float64}         # 6 × N_nodes precomputed λ-polynomial coefficients (× 1e-29)
    ff_pref::Vector{Float64}         # FF_KRAMERS / ν_q³
    gff1_y0::Vector{Float64}         # (log10(hν_q) - t1.lu0) / t1.d
    gff2_y0::Vector{Float64}         # (log10(hν_q) - t2.lu0) / t2.d
    gff1_y0_min::Float64
    gff1_y0_max::Float64
    gff2_y0_min::Float64
    gff2_y0_max::Float64
    n_min_h::Vector{Int}             # smallest n >= 2 with σ_h_bf[n, q] > 0 (else _NLEV_BF + 1)
    n_min_he2::Vector{Int}           # smallest n >= 2 with σ_he2_bf[n, q] > 0 (else _NLEV_BF + 1)
    dis_h_qptr::Vector{Int}          # length N_nodes + 1 CSR offsets
    dis_h_n::Vector{Int}
    dis_h_dv::Vector{Float64}        # max(_potekhin_v_cont(n_eff, 1) - HI_DATA[n][3], 0.0)
    dis_h_sig::Vector{Float64}
    dis_he2_qptr::Vector{Int}        # length N_nodes + 1 CSR offsets
    dis_he2_n::Vector{Int}
    dis_he2_dv::Vector{Float64}      # max(_potekhin_v_cont(n_eff, 2) - HEII_DATA[n][3], 0.0)
    dis_he2_sig::Vector{Float64}
    lw_comp::Vector{Union{Nothing,_LWCompSubgrid}}
    max_lw_bins::Int
    max_lw_gl::Int
end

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

@inline function _store_lw_jet2_knot!(knots::Matrix{Float64}, r::Int, k_knot::Int, v::_OpJet2)
    v0 = ForwardDiff.value(v)
    v1 = ForwardDiff.partials(v)[1]
    b  = 3 * (r - 1)
    @inbounds begin
        knots[b + 1, k_knot] = ForwardDiff.value(v0)
        knots[b + 2, k_knot] = ForwardDiff.value(v1) * _LWTAB_DU
        knots[b + 3, k_knot] = ForwardDiff.partials(v1)[1] * _LWTAB_DU2
    end
    return nothing
end

@inline function _eval_lw_qh_row(knots::Matrix{Float64}, idx::Int, r::Int,
                                 h10::V, h20::V, h01::V, h11::V, h21::V) where {V}
    b = 3 * (r - 1)
    @inbounds begin
        y0 = knots[b + 1, idx]
        return y0 + (h01 * (knots[b + 1, idx + 1] - y0) +
                     h10 * knots[b + 2, idx] + h11 * knots[b + 2, idx + 1] +
                     h20 * knots[b + 3, idx] + h21 * knots[b + 3, idx + 1])
    end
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

function _build_lw_comp_subgrid(lws::LWSubgrid, i1::Int, n_gl::Int)
    M = length(lws.ν)
    bin_members = Vector{Int}[]
    loc0_v   = Int[]
    wa_v     = Float64[]
    ν_mean_v = Float64[]
    cnt_v    = Float64[]
    st_A_v   = Float64[]
    st_H_v   = Float64[]
    st_P_v   = Float64[]
    st_AP_v  = Float64[]

    for loc in 1:max(n_gl - 1, 1), half in 1:2
        ms = Int[]
        for m in 1:M
            l0 = lws.q0[m] - i1 + 1
            l0 == loc || continue
            in_half = half == 1 ? (lws.wa[m] < 0.5) : (lws.wa[m] >= 0.5)
            in_half && push!(ms, m)
        end
        isempty(ms) && continue
        sort!(ms; by = m -> lws.st[m])
        nm = length(ms)
        n_qbins = min(4, nm)
        for qb in 1:n_qbins
            a = ((qb - 1) * nm) ÷ n_qbins + 1
            b = (qb * nm) ÷ n_qbins
            a <= b || continue
            sub_m = ms[a:b]
            nb_m  = length(sub_m)
            s_wa = 0.0; s_ν = 0.0; s_st = 0.0; s_inv = 0.0
            for m in sub_m
                s_wa  += lws.wa[m]
                s_ν   += lws.ν[m]
                s_st  += lws.st[m]
                s_inv += 1.0 / lws.st[m]
            end
            stA = s_st / nb_m
            stH = nb_m / s_inv
            stP = sqrt(stA * stH)
            push!(bin_members, sub_m)
            push!(loc0_v,   loc)
            push!(wa_v,     s_wa / nb_m)
            push!(ν_mean_v, s_ν / nb_m)
            push!(cnt_v,    Float64(nb_m))
            push!(st_A_v,   stA)
            push!(st_H_v,   stH)
            push!(st_P_v,   stP)
            push!(st_AP_v,  stA + stP)
        end
    end

    nbins = length(bin_members)
    knots = Matrix{Float64}(undef, 3 * nbins, _LWTAB_NINT + 1)
    ν_ref = lws.ν[1]
    d1_one = _OpJet1(1.0, ForwardDiff.Partials((0.0,)))
    dB_raw = Vector{_OpJet2}(undef, M)
    for k_knot in 1:(_LWTAB_NINT + 1)
        u_k   = _LWTAB_UMIN + (k_knot - 1) * _LWTAB_DU
        u_jet = _OpJet2(_OpJet1(u_k, ForwardDiff.Partials((1.0,))), ForwardDiff.Partials((d1_one,)))
        T_jet = exp(u_jet)
        sd = zero(_OpJet2)
        @inbounds for m in 1:M
            _, dBm = _planck_B_dB_shifted(lws.ν[m], ν_ref, T_jet)
            dB_raw[m] = dBm
            sd += dBm
        end
        inv_sd = one(_OpJet2) / sd
        @inbounds for b in 1:nbins
            sb = zero(_OpJet2)
            for m in bin_members[b]
                sb += dB_raw[m]
            end
            _store_lw_jet2_knot!(knots, b, k_knot, sb * inv_sd)
        end
    end
    return _LWCompSubgrid(nbins, n_gl, ν_ref, loc0_v, wa_v, ν_mean_v, cnt_v,
                          st_A_v, st_H_v, st_P_v, st_AP_v, knots)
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

    n_min_h   = fill(_NLEV_BF + 1, N)
    n_min_he2 = fill(_NLEV_BF + 1, N)

    for q in 1:N
        ν = pt.ν_nodes[q]
        for n in 1:_NLEV_BF
            sh  = sigma_hyd_bf(1, n, ν)
            she = sigma_hyd_bf(2, n, ν)
            σ_h_bf[n, q]   = sh
            σ_he2_bf[n, q] = she
            if n >= 2 && sh > 0.0 && n < n_min_h[q]
                n_min_h[q] = n
            end
            if n >= 2 && she > 0.0 && n < n_min_he2[q]
                n_min_he2[q] = n
            end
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

    # Precompute Hubeny, Hummer & Lanz (1994) dissolved-level bound–free entries per group + CSR by node q
    dis_h   = [DissolvedEntry[] for _ in 1:ng]
    dis_he2 = [DissolvedEntry[] for _ in 1:ng]
    dis_h_qptr   = Vector{Int}(undef, N + 1)
    dis_h_n      = Int[]
    dis_h_dv     = Float64[]
    dis_h_sig    = Float64[]
    dis_he2_qptr = Vector{Int}(undef, N + 1)
    dis_he2_n    = Int[]
    dis_he2_dv   = Float64[]
    dis_he2_sig  = Float64[]

    for g in 1:ng
        i1 = pt.g_start[g]; i2 = pt.g_start[g + 1] - 1
        for q in i1:i2
            dis_h_qptr[q]   = length(dis_h_n) + 1
            dis_he2_qptr[q] = length(dis_he2_n) + 1
            ν  = pt.ν_nodes[q]
            ν3 = ν * ν * ν
            for n in 1:(_NLEV_BF - 1)
                νnH = νH / (n * n)
                if ν < νnH
                    dq = 1.0 / (n * n) - ν / νH
                    if dq > 0.0 && dq <= 1.0 / 1600.0
                        neff = 1.0 / sqrt(dq)
                        sig  = KRAMERS_C / (Float64(n)^5 * ν3) * gaunt_bf(n, 1.0)
                        push!(dis_h[g], DissolvedEntry(q, n, neff, sig))
                        push!(dis_h_n,   n)
                        push!(dis_h_dv,  max(_potekhin_v_cont(neff, 1) - HI_DATA[n][3], 0.0))
                        push!(dis_h_sig, sig)
                    end
                end
                νnHe = νHe2 / (n * n)
                if ν < νnHe
                    dq = 1.0 / (n * n) - ν / νHe2
                    if dq > 0.0 && dq <= 1.0 / 1600.0
                        neff = 1.0 / sqrt(dq)
                        sig  = 16.0 * KRAMERS_C / (Float64(n)^5 * ν3) * gaunt_bf(n, 1.0)
                        push!(dis_he2[g], DissolvedEntry(q, n, neff, sig))
                        push!(dis_he2_n,   n)
                        push!(dis_he2_dv,  max(_potekhin_v_cont(neff, 2) - HEII_DATA[n][3], 0.0))
                        push!(dis_he2_sig, sig)
                    end
                end
            end
        end
    end
    dis_h_qptr[N + 1]   = length(dis_h_n) + 1
    dis_he2_qptr[N + 1] = length(dis_he2_n) + 1

    # Precompute node constants for 1-lane temperature jet evaluation
    hν_k          = Vector{Float64}(undef, N)
    dhν_k         = Vector{Float64}(undef, N)
    c0_dw         = Vector{Float64}(undef, N)
    rj_dw         = Vector{Float64}(undef, N)
    em_hm_pref    = Vector{Float64}(undef, N)
    dE_hm_shift_k = zeros(Float64, N)
    dE_hm_raw_k   = zeros(Float64, N)
    hm_bf_active  = falses(N)
    g_has_hm_bf   = falses(ng)
    g_dE_hm_lo_k  = zeros(Float64, ng)
    hm_ff_active  = falses(N)
    hm_ff_c       = zeros(Float64, 6, N)
    ff_pref       = Vector{Float64}(undef, N)
    gff1_y0       = Vector{Float64}(undef, N)
    gff2_y0       = Vector{Float64}(undef, N)
    t1 = gaunt_ff_table(1)
    t2 = gaunt_ff_table(2)

    for g in 1:ng
        i1 = pt.g_start[g]; i2 = pt.g_start[g + 1] - 1
        ν_ref    = pt.ν_nodes[i1]
        E_lo_erg = pt.lo_ev[g] * EV_ERG
        E_hm_ref = max(E_lo_erg, CHI_HM_ERG)
        g_dE_hm_lo_k[g] = max(E_lo_erg - CHI_HM_ERG, 0.0) / K_BOLTZ
        for q in i1:i2
            ν  = pt.ν_nodes[q]
            dw = pt.w_dν[q]
            hν = H_PLANCK * ν
            hν_k[q]  = hν / K_BOLTZ
            dhν_k[q] = (H_PLANCK * (ν - ν_ref)) / K_BOLTZ
            c0_dw[q] = (2.0 * H_PLANCK * (ν * ν * ν) / (C_LIGHT * C_LIGHT)) * dw
            rj_dw[q] = (2.0 * K_BOLTZ * (ν * ν) / (C_LIGHT * C_LIGHT)) * dw
            em_hm_pref[q] = (8.0 * π * H_PLANCK / (C_LIGHT * C_LIGHT)) * (ν * ν * ν) * dw
            if pt.σ_hm[q] > 0.0 && hν >= CHI_HM_ERG
                hm_bf_active[q]  = true
                g_has_hm_bf[g]   = true
                dE_hm_raw_k[q]   = (hν - CHI_HM_ERG) / K_BOLTZ
                dE_hm_shift_k[q] = max(hν - E_hm_ref, 0.0) / K_BOLTZ
            end
            if ν > 0.0
                λ = (C_LIGHT / ν) * 1.0e4
                if λ > 0.3645
                    hm_ff_active[q] = true
                    λc  = min(λ, 50.0)
                    il  = 1.0 / λc
                    fac = (λ > 50.0 ? (λ / 50.0)^2 : 1.0) * 1.0e-29
                    for n in 1:6
                        hm_ff_c[n, q] = fac * (λc * λc * _AFF1[n] + _BFF1[n] +
                                               il * (_CFF1[n] + il * (_DFF1[n] + il * (_EFF1[n] + il * _FFF1[n]))))
                    end
                elseif λ > 0.1823
                    hm_ff_active[q] = true
                    il = 1.0 / λ
                    for n in 1:4
                        hm_ff_c[n, q] = 1.0e-29 * (λ * λ * _AFF2[n] + _BFF2[n] +
                                                   il * (_CFF2[n] + il * (_DFF2[n] + il * (_EFF2[n] + il * _FFF2[n]))))
                    end
                end
            end
            ff_pref[q] = FF_KRAMERS / (ν * ν * ν)
            l10_hν_k   = log10(hν / K_BOLTZ)
            gff1_y0[q] = (l10_hν_k - t1.lu0) / t1.d
            gff2_y0[q] = (l10_hν_k - t2.lu0) / t2.d
        end
    end

    gff1_min = N > 0 ? minimum(gff1_y0) : 0.0
    gff1_max = N > 0 ? maximum(gff1_y0) : 0.0
    gff2_min = N > 0 ? minimum(gff2_y0) : 0.0
    gff2_max = N > 0 ? maximum(gff2_y0) : 0.0

    lw_sub  = _build_lw_subgrid(pt)
    lw_comp = Vector{Union{Nothing,_LWCompSubgrid}}(nothing, ng)
    total_lw_bins = 0
    max_lw_gl     = 0
    for g in 1:ng
        lws = lw_sub[g]
        lws === nothing && continue
        i1   = pt.g_start[g]
        n_gl = pt.g_start[g + 1] - i1
        lwc  = _build_lw_comp_subgrid(lws, i1, n_gl)
        lw_comp[g] = lwc
        total_lw_bins += lwc.nbins
        max_lw_gl = max(max_lw_gl, n_gl)
    end

    uid = Threads.atomic_add!(_OPAC_TABLE_UID, 1) + 1
    return GroupOpacityTable(
        pt, σ_h_bf, σ_he1_1, σ_he1_2, σ_he2_bf,
        σ_ray_h, σ_ray_he, σ_ray_h2, dis_h, dis_he2, lw_sub, cia,
        uid, hν_k, dhν_k, c0_dw, rj_dw, em_hm_pref,
        dE_hm_shift_k, dE_hm_raw_k, hm_bf_active, g_has_hm_bf, g_dE_hm_lo_k,
        hm_ff_active, hm_ff_c, ff_pref,
        gff1_y0, gff2_y0, gff1_min, gff1_max, gff2_min, gff2_max,
        n_min_h, n_min_he2,
        dis_h_qptr, dis_h_n, dis_h_dv, dis_h_sig,
        dis_he2_qptr, dis_he2_n, dis_he2_dv, dis_he2_sig,
        lw_comp, total_lw_bins, max_lw_gl,
    )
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

# ==============================================================================
# Per-slot direct-mapped 1-lane temperature jet cache + typed scratch buffers
# ==============================================================================
const _OPAC_TCACHE_MASK = 0x01ff # 512 lazy buckets per worker slot (covers all 300 zones across BandAssembly + GMRES)

mutable struct _OpacTJetBuf{V}
    uid::Int
    t_bits::UInt64
    stim::Vector{V}
    k_hm::Vector{V}
    ff1::Vector{V}
    ff2::Vector{V}
    wP_n::Vector{V}
    wR_n::Vector{V}
    hm_st_fac::Vector{V}
    has_wR::Vector{Bool}
    K_hm_ff_P::Vector{V}
    K_ff1_P::Vector{V}
    K_ff2_P::Vector{V}
    K_shm_P::Vector{V}
    K_shm_st_P::Vector{V}
    K_shm_ind_P::Vector{V}
    em_hm_low::Vector{V}
    bs_g_P::Vector{V}
    K_ray_he_P::Vector{V}
    K_ray_h2_P::Vector{V}
    K_ray_h_P::Vector{V}
    lw_w::Vector{V}
end

function _OpacTJetBuf{V}(N::Int, ng::Int, n_lw::Int) where {V}
    return _OpacTJetBuf{V}(
        0, UInt64(0),
        Vector{V}(undef, N), Vector{V}(undef, N), Vector{V}(undef, N), Vector{V}(undef, N),
        Vector{V}(undef, N), Vector{V}(undef, N), Vector{V}(undef, N),
        falses(ng),
        Vector{V}(undef, ng), Vector{V}(undef, ng), Vector{V}(undef, ng),
        Vector{V}(undef, ng), Vector{V}(undef, ng), Vector{V}(undef, ng),
        Vector{V}(undef, ng), Vector{V}(undef, ng),
        Vector{V}(undef, ng), Vector{V}(undef, ng), Vector{V}(undef, ng),
        Vector{V}(undef, n_lw),
    )
end

@inline function _ensure_tbuf!(b::_OpacTJetBuf{V}, N::Int, ng::Int, n_lw::Int) where {V}
    if length(b.stim) < N
        resize!(b.stim, N); resize!(b.k_hm, N); resize!(b.ff1, N); resize!(b.ff2, N)
        resize!(b.wP_n, N); resize!(b.wR_n, N); resize!(b.hm_st_fac, N)
    end
    if length(b.K_hm_ff_P) < ng
        resize!(b.has_wR, ng)
        resize!(b.K_hm_ff_P, ng); resize!(b.K_ff1_P, ng); resize!(b.K_ff2_P, ng)
        resize!(b.K_shm_P, ng); resize!(b.K_shm_st_P, ng); resize!(b.K_shm_ind_P, ng)
        resize!(b.em_hm_low, ng); resize!(b.bs_g_P, ng)
        resize!(b.K_ray_he_P, ng); resize!(b.K_ray_h2_P, ng); resize!(b.K_ray_h_P, ng)
    end
    length(b.lw_w) < n_lw && resize!(b.lw_w, n_lw)
    return b
end

struct _OpacSlotJet1Cache
    buckets::Vector{Union{Nothing,_OpacTJetBuf{_OpJet1}}}
    gcol1::Vector{_OpJet1}
    gcol2::Vector{_OpJet1}
    fallback::_OpacTJetBuf{_OpJet1}
    function _OpacSlotJet1Cache()
        t1 = gaunt_ff_table(1)
        t2 = gaunt_ff_table(2)
        new(Vector{Union{Nothing,_OpacTJetBuf{_OpJet1}}}(nothing, Int(_OPAC_TCACHE_MASK) + 1),
            Vector{_OpJet1}(undef, size(t1.g, 1)),
            Vector{_OpJet1}(undef, size(t2.g, 1)),
            _OpacTJetBuf{_OpJet1}(0, 0, 0))
    end
end

const _SLOT_OPAC_J1 = Vector{Union{Nothing,_OpacSlotJet1Cache}}(nothing, TITAN_MAX_SLOTS)
const _SLOT_OPAC_SH_WS = [Dict{DataType,Any}() for _ in 1:TITAN_MAX_SLOTS]

@inline function _get_slot_j1_cache()::_OpacSlotJet1Cache
    s = titan_slot()
    if s > 0
        c = @inbounds _SLOT_OPAC_J1[s]
        if c === nothing
            c = _OpacSlotJet1Cache()
            @inbounds _SLOT_OPAC_J1[s] = c
        end
        return c
    end
    return get!(_OpacSlotJet1Cache, task_local_storage(), :titan_opac_j1_cache)::_OpacSlotJet1Cache
end

struct _OpacTypedWS{T,J}
    nH_sh::Vector{T}
    nHe2_sh::Vector{T}
    xo_lw::Vector{T}
    jbuf::_OpacTJetBuf{J}
    gcol1::Vector{J}
    gcol2::Vector{J}
end

@inline function _get_opac_typed_ws(::Type{T}, max_lw_gl::Int) where {T}
    s = titan_slot()
    d = s > 0 ? (@inbounds _SLOT_OPAC_SH_WS[s]) :
        get!(() -> Dict{DataType,Any}(), task_local_storage(), :titan_opac_sh_ws)::Dict{DataType,Any}
    J = _op_jet_type(T)
    w = get(d, T, nothing)
    if w === nothing
        n1 = size(gaunt_ff_table(1).g, 1)
        n2 = size(gaunt_ff_table(2).g, 1)
        w = _OpacTypedWS{T,J}(
            Vector{T}(undef, _NLEV_BF),
            Vector{T}(undef, _NLEV_BF),
            Vector{T}(undef, max(max_lw_gl, 16)),
            _OpacTJetBuf{J}(0, 0, 0),
            Vector{J}(undef, n1),
            Vector{J}(undef, n2),
        )
        d[T] = w
    end
    ws = w::_OpacTypedWS{T,J}
    length(ws.xo_lw) < max_lw_gl && resize!(ws.xo_lw, max_lw_gl)
    return ws
end

function _fill_opac_tbuf!(buf::_OpacTJetBuf{V}, gcol1::Vector{V}, gcol2::Vector{V},
                          ot::GroupOpacityTable, T1::V) where {V}
    pt = ot.pt
    ng = pt.ng
    N  = length(pt.ν_nodes)
    _ensure_tbuf!(buf, N, ng, ot.max_lw_bins)
    zV = zero(V)
    oV = one(V)

    # 1. H⁻ free–free polynomial in √(5040 / clamp(T, 1400, 20000)) (zero pow calls!)
    Tc  = clamp(T1, 1400.0, 20000.0)
    θ1  = 5040.0 / Tc
    sθ  = sqrt(θ1)
    θ15 = θ1 * sθ
    θ2  = θ1 * θ1
    θ25 = θ2 * sθ
    θ3  = θ2 * θ1
    θ35 = θ3 * sθ
    hm_c = ot.hm_ff_c
    @inbounds for q in 1:N
        if ot.hm_ff_active[q]
            s = θ1 * hm_c[1, q] + θ15 * hm_c[2, q] + θ2 * hm_c[3, q] +
                θ25 * hm_c[4, q] + θ3 * hm_c[5, q] + θ35 * hm_c[6, q]
            buf.k_hm[q] = pval(s) > 0.0 ? s : zV
        else
            buf.k_hm[q] = zV
        end
    end

    # 2. Hoisted van Hoof (2014) 2D 4-point Lagrange Gaunt pre-contraction (1 log10 instead of 576!)
    inv_T1 = oV / T1
    inv_sT = oV / sqrt(T1)
    l10_T1 = log10(T1)
    t1 = gaunt_ff_table(1); nu1, ng1 = size(t1.g); inv_d1 = 1.0 / t1.d
    t2 = gaunt_ff_table(2); nu2, ng2 = size(t2.g); inv_d2 = 1.0 / t2.d

    x0_1 = (log10(RY_ERG / K_BOLTZ) - l10_T1 - t1.lg0) * inv_d1
    ix1  = clamp(floor(Int, pval(x0_1)) + 1, 2, ng1 - 2)
    wx1  = _lag4(clamp((x0_1 + 1.0) - ix1, -1.0, 2.0))
    l10_d1 = l10_T1 * inv_d1
    iy1_lo = N > 0 ? max(1,   clamp(floor(Int, pval(ot.gff1_y0_min - l10_d1)) + 1, 2, nu1 - 2) - 1) : 1
    iy1_hi = N > 0 ? min(nu1, clamp(floor(Int, pval(ot.gff1_y0_max - l10_d1)) + 1, 2, nu1 - 2) + 2) : 0
    @inbounds for r in iy1_lo:iy1_hi
        gcol1[r] = wx1[1] * t1.g[r, ix1 - 1] + wx1[2] * t1.g[r, ix1] +
                   wx1[3] * t1.g[r, ix1 + 1] + wx1[4] * t1.g[r, ix1 + 2]
    end

    x0_2 = (log10(4.0 * RY_ERG / K_BOLTZ) - l10_T1 - t2.lg0) * inv_d2
    ix2  = clamp(floor(Int, pval(x0_2)) + 1, 2, ng2 - 2)
    wx2  = _lag4(clamp((x0_2 + 1.0) - ix2, -1.0, 2.0))
    l10_d2 = l10_T1 * inv_d2
    iy2_lo = N > 0 ? max(1,   clamp(floor(Int, pval(ot.gff2_y0_min - l10_d2)) + 1, 2, nu2 - 2) - 1) : 1
    iy2_hi = N > 0 ? min(nu2, clamp(floor(Int, pval(ot.gff2_y0_max - l10_d2)) + 1, 2, nu2 - 2) + 2) : 0
    @inbounds for r in iy2_lo:iy2_hi
        gcol2[r] = wx2[1] * t2.g[r, ix2 - 1] + wx2[2] * t2.g[r, ix2] +
                   wx2[3] * t2.g[r, ix2 + 1] + wx2[4] * t2.g[r, ix2 + 2]
    end

    # 3. Single-exp shifted Planck weights, free–free node factors, and pre-integrated group moments
    lw_off = 0
    t_primal = Float64(pval(T1))
    in_lw_tab = isfinite(t_primal) && t_primal >= _LWTAB_TMIN && t_primal <= _LWTAB_TMAX

    @inbounds for g in 1:ng
        i1 = pt.g_start[g]
        i2 = pt.g_start[g + 1] - 1
        E_lo_erg  = pt.lo_ev[g] * EV_ERG
        is_low_hm = E_lo_erg < 0.99 * CHI_HM_ERG
        lwc       = ot.lw_comp[g]
        has_lws   = ot.lw_sub[g] !== nothing

        x_ref = ot.hν_k[i1] * inv_T1
        e_ref = pval(x_ref) > 700.0 ? zV : exp(-x_ref)
        wP_sum = zV
        wR_sum = zV

        for q in i1:i2
            x  = ot.hν_k[q] * inv_T1
            dx = ot.dhν_k[q] * inv_T1
            xv = pval(x)
            if xv > 50.0
                stim_q = oV
                if pval(dx) > 700.0
                    wP_q = zV; wR_q = zV
                else
                    emdx = dx == 0.0 ? oV : exp(-dx)
                    wP_q = ot.c0_dw[q] * emdx
                    wR_q = (wP_q * inv_T1) * x
                end
            elseif xv > 35.0
                emdx   = dx == 0.0 ? oV : exp(-dx)
                stim_q = oV - emdx * e_ref
                wP_q   = ot.c0_dw[q] * emdx
                wR_q   = (wP_q * inv_T1) * x
            elseif xv < 1.0e-4
                stim_q = -expm1(-x)
                er     = exp(x_ref)
                wP_q   = (ot.rj_dw[q] * T1) * er
                wR_q   = ot.rj_dw[q] * er
            else
                emdx   = dx == 0.0 ? oV : exp(-dx)
                stim_q = xv < 1.0e-2 ? -expm1(-x) : (oV - emdx * e_ref)
                inv_d  = oV / stim_q
                wP_q   = (ot.c0_dw[q] * emdx) * inv_d
                wR_q   = ((wP_q * inv_T1) * x) * inv_d
            end
            buf.stim[q] = stim_q
            buf.wP_n[q] = wP_q
            wP_sum += wP_q
            if !has_lws
                buf.wR_n[q] = wR_q
                wR_sum += wR_q
            end

            y0_1 = ot.gff1_y0[q] - l10_d1
            iy1  = clamp(floor(Int, pval(y0_1)) + 1, 2, nu1 - 2)
            wy1  = _lag4(clamp((y0_1 + 1.0) - iy1, -1.0, 2.0))
            g1_q = wy1[1] * gcol1[iy1 - 1] + wy1[2] * gcol1[iy1] + wy1[3] * gcol1[iy1 + 1] + wy1[4] * gcol1[iy1 + 2]

            y0_2 = ot.gff2_y0[q] - l10_d2
            iy2  = clamp(floor(Int, pval(y0_2)) + 1, 2, nu2 - 2)
            wy2  = _lag4(clamp((y0_2 + 1.0) - iy2, -1.0, 2.0))
            g2_q = wy2[1] * gcol2[iy2 - 1] + wy2[2] * gcol2[iy2] + wy2[3] * gcol2[iy2 + 1] + wy2[4] * gcol2[iy2 + 2]

            ff_s = (ot.ff_pref[q] * inv_sT) * stim_q
            buf.ff1[q] = ff_s * g1_q
            buf.ff2[q] = ff_s * g2_q

            if ot.hm_bf_active[q]
                arg_raw = -ot.dE_hm_raw_k[q] * inv_T1
                if pval(arg_raw) > -700.0
                    sh_k = ot.dE_hm_shift_k[q]
                    buf.hm_st_fac[q] = pt.σ_hm[q] * (sh_k == 0.0 ? oV : exp(-sh_k * inv_T1))
                else
                    buf.hm_st_fac[q] = zV
                end
            else
                buf.hm_st_fac[q] = zV
            end
        end

        inv_wP = oV / wP_sum
        has_r  = !has_lws && pval(wR_sum) > 0.0
        buf.has_wR[g] = has_r
        inv_wR = has_r ? (oV / wR_sum) : zV

        k_hmff = zV; k_ff1 = zV; k_ff2 = zV
        k_shm  = zV; k_shm_st = zV; k_shm_ind = zV; em_low = zV
        k_rhe  = zV; k_rh2 = zV; k_rh = zV

        for q in i1:i2
            wp = buf.wP_n[q] * inv_wP
            buf.wP_n[q] = wp
            has_r && (buf.wR_n[q] *= inv_wR)
            k_hmff += wp * buf.k_hm[q]
            k_ff1  += wp * buf.ff1[q]
            k_ff2  += wp * buf.ff2[q]
            s_hm_q = pt.σ_hm[q]
            if s_hm_q > 0.0
                k_shm     += wp * s_hm_q
                k_shm_st  += wp * (s_hm_q * buf.stim[q])
                hm_ind_q   = buf.hm_st_fac[q]
                k_shm_ind += wp * hm_ind_q
                if is_low_hm && ot.hm_bf_active[q]
                    em_low += ot.em_hm_pref[q] * hm_ind_q
                end
            end
            k_rhe += wp * ot.σ_ray_he[q]
            k_rh2 += wp * ot.σ_ray_h2[q]
            !has_lws && (k_rh += wp * ot.σ_ray_h[q])
        end

        buf.K_hm_ff_P[g]   = k_hmff
        buf.K_ff1_P[g]     = k_ff1
        buf.K_ff2_P[g]     = k_ff2
        buf.K_shm_P[g]     = k_shm
        buf.K_shm_st_P[g]  = k_shm_st
        buf.K_shm_ind_P[g] = k_shm_ind
        buf.em_hm_low[g]   = em_low
        buf.bs_g_P[g]      = is_low_hm ? zV : _b_group_scaled_bs(pt, g, T1)
        buf.K_ray_he_P[g]  = k_rhe
        buf.K_ray_h2_P[g]  = k_rh2
        buf.K_ray_h_P[g]   = k_rh

        if lwc !== nothing
            nb_lw = lwc.nbins
            if in_lw_tab
                idx = clamp(floor(Int, (log(t_primal) - _LWTAB_UMIN) * _LWTAB_INV_DU) + 1, 1, _LWTAB_NINT)
                t   = log1p((T1 - _LWTAB_TKNOT[idx]) * _LWTAB_INVT[idx]) * _LWTAB_INV_DU
                t2p = t * t; t3p = t2p * t; t4p = t2p * t2p; t5p = t3p * t2p
                h01 = 10.0 * t3p - 15.0 * t4p + 6.0 * t5p
                h10 = t - 6.0 * t3p + 8.0 * t4p - 3.0 * t5p
                h11 = -4.0 * t3p + 7.0 * t4p - 3.0 * t5p
                h20 = 0.5 * t2p - 1.5 * t3p + 1.5 * t4p - 0.5 * t5p
                h21 = 0.5 * (t3p - 2.0 * t4p + t5p)
                knots = lwc.knots
                for b in 1:nb_lw
                    buf.lw_w[lw_off + b] = _eval_lw_qh_row(knots, idx, b, h10, h20, h01, h11, h21)
                end
            else
                sd_lw = zV
                for b in 1:nb_lw
                    _, dBm = _planck_B_dB_shifted(lwc.ν_mean[b], lwc.ν_ref, T1)
                    wb = dBm * lwc.cnt[b]
                    buf.lw_w[lw_off + b] = wb
                    sd_lw += wb
                end
                if pval(sd_lw) > 0.0
                    inv_sd = oV / sd_lw
                    for b in 1:nb_lw
                        buf.lw_w[lw_off + b] *= inv_sd
                    end
                end
            end
            lw_off += nb_lw
        end
    end
    return buf
end

@inline function _lookup_or_fill_j1!(ot::GroupOpacityTable, tval::Float64)::_OpacTJetBuf{_OpJet1}
    sc = _get_slot_j1_cache()
    if !(isfinite(tval) && tval > 0.0)
        return _fill_opac_tbuf!(sc.fallback, sc.gcol1, sc.gcol2, ot, _OpJet1(tval, ForwardDiff.Partials((1.0,))))
    end
    bits = reinterpret(UInt64, tval)
    uid  = ot.uid
    h = Int(((bits ⊻ (bits >> 17) ⊻ (bits >> 33) ⊻ (UInt64(uid) * 0x9e3779b97f4a7c15)) & _OPAC_TCACHE_MASK)) + 1
    b = @inbounds sc.buckets[h]
    if b !== nothing && b.uid == uid && b.t_bits == bits && length(b.stim) == length(ot.pt.ν_nodes)
        return b
    end
    if b === nothing
        b = _OpacTJetBuf{_OpJet1}(length(ot.pt.ν_nodes), ot.pt.ng, ot.max_lw_bins)
        @inbounds sc.buckets[h] = b
    end
    _fill_opac_tbuf!(b, sc.gcol1, sc.gcol2, ot, _OpJet1(tval, ForwardDiff.Partials((1.0,))))
    b.uid    = uid
    b.t_bits = bits
    return b
end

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
    zT = zero(T)
    oT = one(T)
    Tgas_T = convert(T, Tgas)
    kT = K_BOLTZ * Tgas_T
    inv_Tgas = oT / Tgas_T
    inv_rho = oT / ρ
    Btot4pi = 4.0 * SIGMA_SB * (Tgas_T * Tgas_T)^2
    cia = ot.cia
    binary = cia === nothing ? nothing : CIA.brackets(cia.spectrum, Tgas_T)

    # Shared FreeEnergyEOS Potekhin unbounding & Boltzmann weights (or exact solved CR populations!)
    ne_pos = pval(ne) > 0.0 ? convert(T, ne) : zT
    nc     = ne_pos + nH + nH2 + nHe + nHep + n_I
    αH3    = par.α_ub_H^3
    αHe3   = par.α_ub_He^3

    # Unified multilevel CR atom populations (compute if caller did not pass pre-solved cr_trip)
    cr = if cr_trip !== nothing
        cr_trip
    else
        eqk = equilibrium_constants(Tgas_T, nH2, nH, nHp, nHe, nHep, nHepp, ne; par)
        _, dμ_H, dμ_Hp, dμ_He, dμ_Hep, dμ_Hepp, dμ_e = eqk.dμ
        dlnZ_H   = lnZ_atom(HI_DATA,   Tgas_T, nc, αH3)  - eqk.lnZH_id
        dlnZ_He  = lnZ_atom(HEI_DATA,  Tgas_T, nc, αHe3) - eqk.lnZHe_id
        dlnZ_Hep = lnZ_atom(HEII_DATA, Tgas_T, nc, αHe3) - eqk.lnZHep_id
        dmu_H   = (dμ_H   + dlnZ_H)   - dμ_Hp   - dμ_e
        dmu_He2 = (dμ_Hep + dlnZ_Hep) - dμ_Hepp - dμ_e
        dmu_He1 = (dμ_He  + dlnZ_He)  - (dμ_Hep + dlnZ_Hep) - dμ_e - _he1_ion_ub_shift(nc * αHe3 * HEII_DATA[1][3])
        if ng <= CR_SUMMARY_MAXG
            solve_cr_triplet_summary(Tgas_T, ne, nH, nHp, nHe, nHep, nHepp,
                                     E_g, ng, pt.edges_ev;
                                     nc = nc, α3_H = αH3, α3_He = αHe3,
                                     dmu_H = dmu_H, dmu_He1 = dmu_He1, dmu_He2 = dmu_He2)
        else
            solve_cr_triplet(Tgas_T, ne, nH, nHp, nHe, nHep, nHepp,
                             E_g, ng, pt.edges_ev;
                             nc = nc, α3_H = αH3, α3_He = αHe3,
                             dmu_H = dmu_H, dmu_He1 = dmu_He1, dmu_He2 = dmu_He2)
        end
    end

    ws = _get_opac_typed_ws(T, ot.max_lw_gl)
    nH_sh, nHe2_sh, xo_lw = ws.nH_sh, ws.nHe2_sh, ws.xo_lw
    nHe1_1_cr, nHe1_2_cr = if cr isa CRTripletSummary
        @inbounds for s in 1:_NLEV_BF
            nH_sh[s]   = convert(T, cr.H.n_sh[s])
            nHe2_sh[s] = convert(T, cr.He2.n_sh[s])
        end
        (convert(T, cr.He1.n_sh[1]), convert(T, cr.He1.n_sh[2]))
    else
        fill!(nH_sh, zT)
        fill!(nHe2_sh, zT)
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
        n2_he1 = zT
        @inbounds for i in 2:mHe1.N
            mHe1.shell_n[i] == 2 && (n2_he1 += cr.He1.n_lev[i])
        end
        (n1_he1, n2_he1)
    end

    # H⁻ Milne radiative attachment prefactor (exponentially cancelled with _b_group_scaled_chi)
    lnK_Hm1_val = lnK_Hm1 !== nothing ? convert(T, lnK_Hm1) :
                  log(4.0 * (2.0 * π * M_E * kT / (H_PLANCK * H_PLANCK))^1.5)

    # Relativistic Klein–Nishina + electron degeneracy (evaluated at free-electron density ρ_e)
    ρ_e = electron_mass_density(ne_pos, X, Y)
    f_kn_deg  = thermal_factor(Tgas_T) * degen_factor(ρ_e, Tgas_T)
    f_ff_deg  = oT / (oT + FF_B * 2.7e11 * ρ_e / (Tgas_T * Tgas_T))^FF_P
    ne_thom   = ne_pos * SIGMA_T * f_kn_deg
    ne_ff_deg = ne_pos * f_ff_deg
    n_z1      = convert(T, nHp + nHep)
    n_z2_eff  = convert(T, 4.0 * nHepp + n_z2_I)
    nH_Pe     = convert(T, nH * (ne_pos * kT))
    nHm_T     = convert(T, nHm)
    nHe_T     = convert(T, nHe)
    nH2_T     = convert(T, nH2)

    # Guard rare pathological case where nH(1s) == 0 with Dual partials while -lnK_Hm1 + log(ne) > 680
    hm_scx_safe = !(Float64(pval(nH_sh[1])) == 0.0 &&
                    Float64(pval(-lnK_Hm1_val)) + log(max(Float64(pval(ne_pos)), 1.0e-300)) > 680.0)

    # 1st-order & Float64 calls share the 512-bucket per-slot _OpJet1 cache; nested (>1st-order) Duals use typed jet scratch
    is_first_order = (T === Float64) || ((T <: ForwardDiff.Dual) && (ForwardDiff.valtype(T) === Float64))
    tval = Float64(pval(Tgas_T))
    if is_first_order
        tbuf = _lookup_or_fill_j1!(ot, tval)
        t_const = (T === Float64) ? true : _op_zero_partials(Tgas_T)
        @inline _L1(v::_OpJet1) = _op_lift_jet1(T, v, Tgas_T, t_const)
        _eval_opac_groups!(chi_R, kap_P, kap_E, emiss, sig_s_out, line_background,
                           ot, tbuf, _L1, cr,
                           inv_rho, Tgas_T, inv_Tgas, Btot4pi, b_g,
                           nc, αH3, αHe3, nH_sh, nHe2_sh, nHe1_1_cr, nHe1_2_cr,
                           lnK_Hm1_val, hm_scx_safe, ne_pos, ne_thom, ne_ff_deg,
                           n_z1, n_z2_eff, nH_Pe, nHm_T, nHe_T, nH2_T, nH,
                           cia, binary, xo_lw)
    else
        tjet = _op_t_jet(T, tval)
        tbuf_g = _fill_opac_tbuf!(ws.jbuf, ws.gcol1, ws.gcol2, ot, tjet)
        @inline _LG(v) = _op_lift_gen(T, v, Tgas_T)
        _eval_opac_groups!(chi_R, kap_P, kap_E, emiss, sig_s_out, line_background,
                           ot, tbuf_g, _LG, cr,
                           inv_rho, Tgas_T, inv_Tgas, Btot4pi, b_g,
                           nc, αH3, αHe3, nH_sh, nHe2_sh, nHe1_1_cr, nHe1_2_cr,
                           lnK_Hm1_val, hm_scx_safe, ne_pos, ne_thom, ne_ff_deg,
                           n_z1, n_z2_eff, nH_Pe, nHm_T, nHe_T, nH2_T, nH,
                           cia, binary, xo_lw)
    end
    return nothing
end

@inline function _eval_opac_groups!(chi_R::AbstractVector{T}, kap_P::AbstractVector{T},
                                    kap_E::AbstractVector{T}, emiss::AbstractVector{T},
                                    sig_s_out::Union{Nothing,AbstractVector{T}},
                                    line_background,
                                    ot::GroupOpacityTable, tbuf::_OpacTJetBuf, lift_fn::F, cr,
                                    inv_rho::T, Tgas_T::T, inv_Tgas::T, Btot4pi::T, b_g::AbstractVector,
                                    nc, αH3::Float64, αHe3::Float64,
                                    nH_sh::Vector{T}, nHe2_sh::Vector{T}, nHe1_1_cr::T, nHe1_2_cr::T,
                                    lnK_Hm1_val::T, hm_scx_safe::Bool, ne_pos::T, ne_thom::T, ne_ff_deg::T,
                                    n_z1::T, n_z2_eff::T, nH_Pe::T, nHm_T::T, nHe_T::T, nH2_T::T, nH_raw,
                                    cia, binary, xo_lw::Vector{T}) where {T<:Real,F}
    pt = ot.pt
    ng = pt.ng
    zT = zero(T)
    nc_αH3  = nc * αH3
    nc_αHe3 = nc * αHe3
    lw_off  = 0

    @inbounds for g in 1:ng
        i1 = pt.g_start[g]
        i2 = pt.g_start[g + 1] - 1
        E_lo_erg  = pt.lo_ev[g] * EV_ERG
        is_low_hm = E_lo_erg < 0.99 * CHI_HM_ERG
        lwc       = ot.lw_comp[g]
        has_lws   = lwc !== nothing
        has_hm_g  = ot.g_has_hm_bf[g]

        c_hm_ref = (has_hm_g && hm_scx_safe) ?
                   _scx(-lnK_Hm1_val - ot.g_dE_hm_lo_k[g] * inv_Tgas, nH_sh[1], ne_pos) : zT

        aTh_g = nH_Pe * lift_fn(tbuf.K_hm_ff_P[g]) +
                ne_ff_deg * (n_z1 * lift_fn(tbuf.K_ff1_P[g]) + n_z2_eff * lift_fn(tbuf.K_ff2_P[g]))
        aHm_bf_g = nHm_T * lift_fn(tbuf.K_shm_P[g])
        em_hm_low_g = zT
        if has_hm_g && hm_scx_safe
            aHm_bf_g -= c_hm_ref * lift_fn(tbuf.K_shm_ind_P[g])
            is_low_hm && (em_hm_low_g = c_hm_ref * lift_fn(tbuf.em_hm_low[g]))
        end

        aSc_g = ne_thom + nHe_T * lift_fn(tbuf.K_ray_he_P[g]) +
                nH2_T * lift_fn(tbuf.K_ray_h2_P[g]) +
                (has_lws ? zT : nH_sh[1] * lift_fn(tbuf.K_ray_h_P[g]))

        has_r  = tbuf.has_wR[g]
        wR_acc = zT
        iR_sum = zT

        for q in i1:i2
            stim_q  = lift_fn(tbuf.stim[q])
            α_cia   = cia === nothing ? zT : CIA.absorption(cia.spectrum, q, binary, nH2_T, nHe_T, nH_raw)
            α_hm_ff = ot.hm_ff_active[q] ? (nH_Pe * lift_fn(tbuf.k_hm[q])) : zT

            s_hm_q = pt.σ_hm[q]
            st_hm  = zT
            if ot.hm_bf_active[q]
                if hm_scx_safe
                    st_hm = c_hm_ref * lift_fn(tbuf.hm_st_fac[q])
                else
                    arg_hm = -ot.dE_hm_raw_k[q] * inv_Tgas
                    if pval(arg_hm) > -700.0
                        scx_q = _scx(-lnK_Hm1_val + arg_hm, nH_sh[1], ne_pos)
                        st_hm = s_hm_q * scx_q
                        aHm_bf_g -= lift_fn(tbuf.wP_n[q]) * st_hm
                        is_low_hm && (em_hm_low_g += ot.em_hm_pref[q] * st_hm)
                    end
                end
            end
            α_hm_bf = s_hm_q > 0.0 ? (nHm_T * s_hm_q - st_hm) : zT

            α_ff = ne_ff_deg * (n_z1 * lift_fn(tbuf.ff1[q]) + n_z2_eff * lift_fn(tbuf.ff2[q]))

            σ_bf_tot = nH_sh[1] * ot.σ_h_bf[1, q] + nHe1_1_cr * ot.σ_he1_1[q] +
                       nHe1_2_cr * ot.σ_he1_2[q] + nHe2_sh[1] * ot.σ_he2_bf[1, q]
            for n in ot.n_min_h[q]:_NLEV_BF
                σ_bf_tot += nH_sh[n] * ot.σ_h_bf[n, q]
            end
            for n in ot.n_min_he2[q]:_NLEV_BF
                σ_bf_tot += nHe2_sh[n] * ot.σ_he2_bf[n, q]
            end
            α_bf_tot = σ_bf_tot * stim_q

            α_dis_st     = zT
            α_qcont_scat = zT
            p1_h  = ot.dis_h_qptr[q];   p2_h  = ot.dis_h_qptr[q + 1] - 1
            p1_he = ot.dis_he2_qptr[q]; p2_he = ot.dis_he2_qptr[q + 1] - 1
            if p1_h <= p2_h || p1_he <= p2_he
                α_dis = zT; α_qsc_raw = zT
                for idx_d in p1_h:p2_h
                    arg_ub   = -nc_αH3 * ot.dis_h_dv[idx_d]
                    d_frac   = -expm1(arg_ub)
                    b_frac   = exp(arg_ub)
                    α_tot_de = nH_sh[ot.dis_h_n[idx_d]] * ot.dis_h_sig[idx_d]
                    α_dis     += d_frac * α_tot_de
                    α_qsc_raw += b_frac * α_tot_de
                end
                for idx_d in p1_he:p2_he
                    arg_ub   = -nc_αHe3 * ot.dis_he2_dv[idx_d]
                    d_frac   = -expm1(arg_ub)
                    b_frac   = exp(arg_ub)
                    α_tot_de = nHe2_sh[ot.dis_he2_n[idx_d]] * ot.dis_he2_sig[idx_d]
                    α_dis     += d_frac * α_tot_de
                    α_qsc_raw += b_frac * α_tot_de
                end
                α_dis_st     = α_dis * stim_q
                α_qcont_scat = α_qsc_raw * stim_q
                wp_q = lift_fn(tbuf.wP_n[q])
                aTh_g += wp_q * α_dis_st
                aSc_g += wp_q * α_qcont_scat
            end

            α_abs_R       = α_hm_ff + α_ff + α_dis_st + α_hm_bf + α_bf_tot + α_cia
            α_scat_smooth = ne_thom + nHe_T * ot.σ_ray_he[q] + nH2_T * ot.σ_ray_h2[q] + α_qcont_scat
            if has_lws
                xo_lw[q - i1 + 1] = α_abs_R + α_scat_smooth
            elseif has_r
                α_ext = α_abs_R + α_scat_smooth + nH_sh[1] * ot.σ_ray_h[q]
                if pval(α_ext) > 0.0
                    wR_q    = lift_fn(tbuf.wR_n[q])
                    wR_acc += wR_q
                    iR_sum += wR_q / α_ext
                end
            end
        end

        aP_g  = aTh_g + aHm_bf_g
        κTh_g = aTh_g * inv_rho
        κP_g  = aP_g  * inv_rho
        κE_g  = κP_g
        σS_g  = aSc_g * inv_rho

        # Stieltjes–Padé compressed harmonic Kokubo (2024) H(1s) Rayleigh + 5-branch Raman extinction in LW group
        if has_lws
            n1s   = nH_sh[1]
            nb_lw = lwc.nbins
            sd_lw = zT; sr_acc = zT
            for b in 1:nb_lw
                loc0  = lwc.loc0[b]
                w_b   = lwc.wa[b]
                χ_sm  = (1.0 - w_b) * xo_lw[loc0] + w_b * xo_lw[loc0 + 1]
                n_stP = n1s * lwc.st_P[b]
                den   = χ_sm * (χ_sm + n1s * lwc.st_AP[b]) + (n1s * lwc.st_H[b]) * n_stP
                pval(den) > 0.0 || continue
                wb_T    = lift_fn(tbuf.lw_w[lw_off + b])
                sd_lw  += wb_T
                sr_acc += wb_T * (χ_sm + n_stP) / den
            end
            lw_off += nb_lw
            χR_g = pval(sr_acc) > 0.0 ? (sd_lw / sr_acc) * inv_rho : κE_g
        else
            χR_g = pval(iR_sum) > 0.0 ? (wR_acc / iR_sum) * inv_rho : κE_g
        end

        # Exact Milne recombination emissivity (H⁻ radiative attachment + unified CR H I, He I, He II!)
        em_hm_g = if !is_low_hm
            c_hm_em = (has_hm_g && hm_scx_safe && E_lo_erg >= CHI_HM_ERG) ?
                      c_hm_ref :
                      _scx(-lnK_Hm1_val - _dx_chi(pt, g, Tgas_T, CHI_HM_ERG), nH_sh[1], ne_pos)
            c_hm_em * lift_fn(tbuf.K_shm_st_P[g]) * lift_fn(tbuf.bs_g_P[g]) * Btot4pi * inv_rho
        else
            em_hm_low_g * inv_rho
        end

        κ_bf_cr  = (cr.H.α_bf_net_g[g] + cr.He1.α_bf_net_g[g] + cr.He2.α_bf_net_g[g]) * inv_rho
        em_bf_cr = (cr.H.α_E_sp_g[g]   + cr.He1.α_E_sp_g[g]   + cr.He2.α_E_sp_g[g])   * inv_rho
        κP_g += κ_bf_cr
        κE_g += κ_bf_cr
        em_g  = κTh_g * b_g[g] * Btot4pi + em_hm_g + em_bf_cr

        if line_background !== nothing
            line_background[1][g] = κP_g
            line_background[2][g] = em_g
        end
        if cia !== nothing && !isempty(cia.groups[g])
            κcia = CIA.mean(cia, pt, g, Tgas_T, binary, nH2_T, nHe_T, nH_raw) * inv_rho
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
