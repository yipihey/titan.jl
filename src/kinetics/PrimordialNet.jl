"""
Coupled non-LTE primordial chemical network (`H⁺, H₂, He⁺, He²⁺` + optional `D⁺, HD`)
with published literature rates, `FreeEnergyEOS` detailed balance, runtime multilevel CR
atomic ionization/recombination (`ModelAtom.solve_cr_triplet`), and algebraic steady-state
elimination of fast trace intermediates (`H⁻, H₂⁺, Li⁺`).

Physical sources and validity ranges:
- Atomic H I, He I, He II ionization/recombination & line cooling: unified runtime
  multilevel collisional–radiative QSS solver (`ModelAtom.solve_cr_triplet`, Bates–Kingston–
  McWhirter 1962) with CHIANTI v10.1 / Johnson (1972) / Pengelly–Seaton (1964) collisions,
  Stobbe/Verner bound–free cross sections, and `FreeEnergyEOS` Potekhin unbounding.
- Reference collisional ionization (`k_coll_ion_*`): Voronov (1997, ADNDT 65, 1, `10³–10⁸ K`)
  plus AAZN97 `k1_aazn` (Janev et al. 1987); these are reference/scale functions, not used by the
  runtime CR atoms (the fit parameters live once, in `ModelAtom`).
- H⁻ channel:
  - `H(1s) + γ ⇌ H⁻ + e⁻`: John (1988, A&A 193, 189) Milne pair (the same thermal-average attachment rate is used for every `ng`, including `ng = 0`).
  - `H⁻ + H → H₂ + e⁻`: Kreckel et al. (2010, Science 329, 69, `1–10⁵ K`).
  - `H⁻ + H⁺ → 2 H`: Croft, Dickinson & Gadea (1999) / GA08 k5 (`10–10⁵ K`).
  - `H⁻ + e⁻ → H + 2 e⁻`: Abel et al. (1997, k14; Janev et al. 1987), v1 continuation below 3000 K.
  - `H⁻ + H⁺ → H₂⁺ + e⁻`: Poulaert et al. (1978) / GA08 k16 (`10–10⁵ K`).
- H₂⁺ channel:
  - `H + H⁺ → H₂⁺ + γ`: Stancil, Babb & Dalgarno (1993) / GA08 k3 (`1–32000 K`).
  - `H₂⁺ + H → H₂ + H⁺`: Karpas et al. (1979) / AAZN97 k10 (`6.4e-10`).
  - `H₂⁺ + e⁻ → 2 H`: Schneider et al. (1994) / AAZN97 k18 (`10–10⁵ K`).
- Three-body H₂ formation ⇌ collisional dissociation (detailed-balance paired, no double counting):
  - `3 H → H₂ + H`: Palla, Salpeter & Stahler (1983, ApJ 271, 632, k4 = `5.5e-29 / T`).
  - `2 H + H₂ → 2 H₂`: PSS83 k6 = `k4 / 8`.
  - `2 H + He → H₂ + He`: Walkauskas & Kaufman (1975) / GA08 k32 (`6.9e-32 T^-0.4`).
  - `H₂ + e⁻ → 2 H + e⁻`: Trevisan & Tennyson (2002a) / GA08 k8.
- Lyman–Werner H₂ photodissociation uses local LW-group `E_g` and a log-space
  detailed-balance reverse rate. The H₂ shielding factor (Wolcott-Green,
  Haiman & Bryan 2011, MNRAS 418, 838) multiplies both directions of the H₂
  and HD pairs here. The continuum opacity omits this molecular absorption.
- Deuterium / HD network & cooling: Savin (2002) `k50–k51`, Gerlich (1982) / Galli & Palla
  (2002) `k52–k53`, Clark et al. (2011) `k54–k55`, Kreckel et al. (2010) `k56`, Coppola et al.
  (2011) `hd_lte` (`10–30000 K`), Wrathmall, Gusdorf & Flower (2007) `hd_low` (`10–6000 K`).
"""
module PrimordialNet

using ..Constants: C_LIGHT, H_PLANCK, K_BOLTZ, EV_ERG, A_RAD, M_E, M_P, M_H, M_D, M_HE,
                   CHI_HM_ERG, CHI_H_ERG, CHI_HE1_ERG, CHI_HE2_ERG,
                   D0_H2_ERG, D0_H2P_ERG, D0_HD_ERG, DEFAULT_MG6_EDGES_EV, TITAN_MAX_SLOTS, titan_slot
using ..FermiDirac: pval
using ..FreeEnergyEOS: HI_DATA, HEI_DATA, HEII_DATA, V_H2_UNIT, DEFAULT_HSPAR, HSPar, HeavyIons, empty_heavy_ions,
                       lnZ_atom, lnZ_H2, _lnZ_ideal, _lam3, delta_mu_ex_7, _mixture_shifts, equilibrate
using ..MultigroupRad: planck_group_fracs!, planck_frac_scaled
using ForwardDiff
using ..AtomicData: sigma_hm_bf, sigma_hyd_bf, sigma_he1_bf, h2_lw_shield
using ..H2Levels: h2_kdiss_analytic, ir_balance
using ..ModelAtom: CRTripletThermo, solve_cr_triplet, voronov_ion, VORONOV97_H, VORONOV97_HE1, VORONOV97_HE2

# Primordial cosmic abundances (Cooke et al. 2018; BBN)
using ..Composition: D_OVER_H
const LI_OVER_H   = 4.6e-10
const CHI_LI_ERG  = 5.39171476 * EV_ERG
const _KEV_AAZN   = 11605.0

# Species indices inside x_chem[1..ns, k]
const I_HP   = 1
const I_H2   = 2
const I_HEP  = 3
const I_HEPP = 4
const I_DP   = 5
const I_HD   = 6

# ==============================================================================
# 1. Exact Partition Functions & FreeEnergyEOS Equilibrium Constants
# ==============================================================================
"""
H₂⁺ internal partition function (rotation `B = 29.9 cm⁻¹ → θ_r = 43 K`, ortho:para 3:1,
vibration `θ_v = 3305 K`, unpaired electron spin 2; ported from v1 `ChemNet.jl:139`).
"""
function Zint_H2p(T)
    Zr = zero(T)
    for J in 0:60
        ex = -Float64(J * (J + 1)) * 43.0 / T
        pval(ex) > -700.0 && (Zr += (iseven(J) ? 1.0 : 3.0) * (2 * J + 1) * exp(ex))
    end
    xv = 3305.0 / T
    Zv = pval(xv) < 700.0 ? one(T) / (-expm1(-xv)) : one(T)
    return 2.0 * Zr * Zv
end

# Li I electronic levels (ground 2s g=2 + quantum-defect hydrogenic n ≤ 10; v1 ChemNet.jl:127–135)
const _LI_LEVELS = let
    lv = Tuple{Float64,Float64}[(0.0, 2.0)]
    δ  = (0.40, 0.05, 0.0, 0.0)
    Ry = 13.605693 * EV_ERG
    for n in 2:10, l in 0:min(n - 1, 3)
        (n == 2 && l == 0) && continue
        ns = n - δ[l + 1]
        push!(lv, (CHI_LI_ERG - Ry / (ns * ns), 2.0 * (2 * l + 1)))
    end
    lv
end

"""Li I electronic partition function `Z_Li(T)` (`Z_Li(0) = 2`; v1 `ChemNet.jl:135`)."""
function Z_Li_el(T)
    kT = K_BOLTZ * T
    z  = zero(T)
    @inbounds for (E, g) in _LI_LEVELS
        ex = -E / kT
        pval(ex) > -700.0 && (z += g * exp(ex))
    end
    return z
end

"""
    equilibrium_constants(T, nH2, nH, nHp, nHe, nHep, nHepp, ne; ...) -> NamedTuple

Exact equilibrium constants matching `FreeEnergyEOS.equilibrate` (`f_total`) to machine precision:
- `lnK_H2  = ln(n_H² / n_H2)_eq`
- `lnK_H   = ln(n_Hp * ne / n_H)_eq`
- `lnK_He1 = ln(n_Hep * ne / n_He)_eq`
- `lnK_He2 = ln(n_Hepp * ne / n_Hep)_eq`
- `lnK_Hm  = ln(n_H * ne / n_Hm)_eq`     (`g_H g_e / g_Hm = Z_H * 2 / 2 = Z_H`, `Z_H(0) = 4`)
- `lnK_H2p = ln(n_H * n_Hp / n_H2p)_eq`  (`g_H g_Hp / g_H2p = 2 Z_H / Zint_H2p`)
- `lnK_Li  = ln(n_Lip * ne / n_Li)_eq`   (`g_Lip g_e / g_Li = 2 / Z_Li_el`, `→ 1` at low T)
100% nested-ForwardDiff safe (uses non-`Real` `SDual{7}` inside `delta_mu_ex_7`).
"""
const _EQK_FIELDS = (
    :lnK_H2, :lnK_H, :lnK_He1, :lnK_He2, :lnK_Hm, :lnK_H2p, :lnK_Li,
    :lnK_H2_noexp, :lnK_H_noexp, :lnK_He1_noexp, :lnK_He2_noexp,
    :lnK_H1_noexp, :lnK_He1_1_noexp, :lnK_He2_1_noexp,
    :lnK_Hm_noexp, :lnK_Hm1_noexp, :lnK_H2p_noexp, :lnK_Li_noexp,
    :f1_H, :f1_He1, :f1_He2, :lnZH_id, :lnZHe_id, :lnZHep_id, :dμ,
)
const _EqkOut{S} = NamedTuple{_EQK_FIELDS, Tuple{
    S, S, S, S, S, S, S,
    S, S, S, S,
    S, S, S,
    S, S, S, S,
    S, S, S, S, S, S, NTuple{7, S},
}}
const _EqkKey{S} = Tuple{S, NTuple{7, S}, Bool, Bool, Bool, HSPar}

mutable struct _EqkTypedSlot{S}
    valid::Bool
    key::_EqkKey{S}
    out::_EqkOut{S}
    _EqkTypedSlot{S}() where {S} = new{S}(false)
end

mutable struct _EqkMemo
    f64_in::Union{Nothing, _EqkKey{Float64}}
    f64_out::Union{Nothing, _EqkOut{Float64}}
    slots::Dict{DataType, Any}
end
_EqkMemo() = _EqkMemo(nothing, nothing, Dict{DataType, Any}())

const _SLOT_EQK_MEMO = [_EqkMemo() for _ in 1:TITAN_MAX_SLOTS]

@inline function _get_eqk_memo()
    s = titan_slot()
    s > 0 && return @inbounds _SLOT_EQK_MEMO[s]
    tls = task_local_storage()
    m = get(tls, :titan_eqk_memo, nothing)
    if m === nothing
        m = _EqkMemo()
        tls[:titan_eqk_memo] = m
    end
    return m::_EqkMemo
end

@inline _eqk_allfin(x::Float64) = isfinite(x)
@inline _eqk_allfin(x::ForwardDiff.Dual) = _eqk_allfin(ForwardDiff.value(x)) && all(_eqk_allfin, ForwardDiff.partials(x).values)
@inline _eqk_anynz(x::Float64) = x != 0.0
@inline _eqk_anynz(x::ForwardDiff.Dual) = _eqk_anynz(ForwardDiff.value(x)) || any(_eqk_anynz, ForwardDiff.partials(x).values)
@inline _eqk_oconst(x::ForwardDiff.Dual) =
    _eqk_allfin(ForwardDiff.value(x)) && !any(p -> _eqk_anynz(p) || !_eqk_allfin(p), ForwardDiff.partials(x).values)

@inline _eqk_vconst(::Any) = false
@inline function _eqk_vconst(x::ForwardDiff.Dual{Tag,V,C}) where {Tag,V<:ForwardDiff.Dual,C}
    _eqk_oconst(ForwardDiff.value(x)) || return false
    ps = ForwardDiff.partials(x).values
    @inbounds for c in 1:C
        _eqk_oconst(ps[c]) || return false
    end
    return true
end
@inline function _eqk_strip_v(x::ForwardDiff.Dual{Tag,V,C}) where {Tag,V<:ForwardDiff.Dual,C}
    V0 = ForwardDiff.valtype(V)
    ps = ForwardDiff.partials(x).values
    return ForwardDiff.Dual{Tag,V0,C}(ForwardDiff.value(ForwardDiff.value(x)),
                                      ForwardDiff.Partials{C,V0}(ntuple(c -> @inbounds(ForwardDiff.value(ps[c])), Val(C))))
end
@inline function _eqk_embed_v(::Type{ForwardDiff.Dual{Tag,V,C}},
                              y::ForwardDiff.Dual{Tag,V0,C}) where {Tag,V<:ForwardDiff.Dual,C,V0}
    py = ForwardDiff.partials(y).values
    return ForwardDiff.Dual{Tag,V,C}(_eqk_lift0(V, ForwardDiff.value(y)),
                                     ForwardDiff.Partials{C,V}(ntuple(c -> _eqk_lift0(V, @inbounds(py[c])), Val(C))))
end
@inline _eqk_embed_nt(::Type{S}, eq) where {S<:ForwardDiff.Dual} =
    (; lnK_H2 = _eqk_embed_v(S, eq.lnK_H2), lnK_H = _eqk_embed_v(S, eq.lnK_H),
       lnK_He1 = _eqk_embed_v(S, eq.lnK_He1), lnK_He2 = _eqk_embed_v(S, eq.lnK_He2),
       lnK_Hm = _eqk_embed_v(S, eq.lnK_Hm), lnK_H2p = _eqk_embed_v(S, eq.lnK_H2p),
       lnK_Li = _eqk_embed_v(S, eq.lnK_Li),
       lnK_H2_noexp = _eqk_embed_v(S, eq.lnK_H2_noexp), lnK_H_noexp = _eqk_embed_v(S, eq.lnK_H_noexp),
       lnK_He1_noexp = _eqk_embed_v(S, eq.lnK_He1_noexp), lnK_He2_noexp = _eqk_embed_v(S, eq.lnK_He2_noexp),
       lnK_H1_noexp = _eqk_embed_v(S, eq.lnK_H1_noexp), lnK_He1_1_noexp = _eqk_embed_v(S, eq.lnK_He1_1_noexp),
       lnK_He2_1_noexp = _eqk_embed_v(S, eq.lnK_He2_1_noexp),
       lnK_Hm_noexp = _eqk_embed_v(S, eq.lnK_Hm_noexp), lnK_Hm1_noexp = _eqk_embed_v(S, eq.lnK_Hm1_noexp),
       lnK_H2p_noexp = _eqk_embed_v(S, eq.lnK_H2p_noexp), lnK_Li_noexp = _eqk_embed_v(S, eq.lnK_Li_noexp),
       f1_H = _eqk_embed_v(S, eq.f1_H), f1_He1 = _eqk_embed_v(S, eq.f1_He1), f1_He2 = _eqk_embed_v(S, eq.f1_He2),
       lnZH_id = _eqk_embed_v(S, eq.lnZH_id), lnZHe_id = _eqk_embed_v(S, eq.lnZHe_id), lnZHep_id = _eqk_embed_v(S, eq.lnZHep_id),
       dμ = map(z -> _eqk_embed_v(S, z), eq.dμ))

@inline function _eqk_lift0(::Type{ForwardDiff.Dual{Tag,V,C}}, x::V) where {Tag,V,C}
    zp = ForwardDiff.Partials{C,V}(ntuple(_ -> zero(V), Val(C)))
    return ForwardDiff.Dual{Tag,V,C}(x, zp)
end
@inline _eqk_lift_nt(::Type{S}, eq) where {S<:ForwardDiff.Dual} =
    (; lnK_H2 = _eqk_lift0(S, eq.lnK_H2), lnK_H = _eqk_lift0(S, eq.lnK_H),
       lnK_He1 = _eqk_lift0(S, eq.lnK_He1), lnK_He2 = _eqk_lift0(S, eq.lnK_He2),
       lnK_Hm = _eqk_lift0(S, eq.lnK_Hm), lnK_H2p = _eqk_lift0(S, eq.lnK_H2p),
       lnK_Li = _eqk_lift0(S, eq.lnK_Li),
       lnK_H2_noexp = _eqk_lift0(S, eq.lnK_H2_noexp), lnK_H_noexp = _eqk_lift0(S, eq.lnK_H_noexp),
       lnK_He1_noexp = _eqk_lift0(S, eq.lnK_He1_noexp), lnK_He2_noexp = _eqk_lift0(S, eq.lnK_He2_noexp),
       lnK_H1_noexp = _eqk_lift0(S, eq.lnK_H1_noexp), lnK_He1_1_noexp = _eqk_lift0(S, eq.lnK_He1_1_noexp),
       lnK_He2_1_noexp = _eqk_lift0(S, eq.lnK_He2_1_noexp),
       lnK_Hm_noexp = _eqk_lift0(S, eq.lnK_Hm_noexp), lnK_Hm1_noexp = _eqk_lift0(S, eq.lnK_Hm1_noexp),
       lnK_H2p_noexp = _eqk_lift0(S, eq.lnK_H2p_noexp), lnK_Li_noexp = _eqk_lift0(S, eq.lnK_Li_noexp),
       f1_H = _eqk_lift0(S, eq.f1_H), f1_He1 = _eqk_lift0(S, eq.f1_He1), f1_He2 = _eqk_lift0(S, eq.f1_He2),
       lnZH_id = _eqk_lift0(S, eq.lnZH_id), lnZHe_id = _eqk_lift0(S, eq.lnZHe_id), lnZHep_id = _eqk_lift0(S, eq.lnZHep_id),
       dμ = map(z -> _eqk_lift0(S, z), eq.dμ))

"""
    helmholtz_constants(T, d, ne, nH2p; log_partition=..., pairs=true, coulomb=true, hs=true)

Thermal equilibrium constants from the same free energy as `f_total` for
primordial H/He/D. Supply the actual free electron and neutral densities,
including H⁻ and H₂⁺ in the inventory. All densities are in cm⁻³. The
default H₂⁺ partition includes both the spin and rotor terms in that EOS.
When using a different internal spectrum the caller must also include
its energy and free-energy corrections. No trace dissolution terms are
added to this path. The advancing solver still uses `equilibrium_constants`.
"""
function helmholtz_constants(T, d, ne, nH2p;
                               log_partition=log(2 * max(T/42.7,one(T))),
                               pairs::Bool=true, coulomb::Bool=true, hs::Bool=true,
                               par::HSPar=DEFAULT_HSPAR)
    values = promote(float(T), d.nH2, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp, ne,
                     d.nD, d.nDp, d.nHD, nH2p, log_partition, 0.0)
    t,m,h,p,he,i,j,e,D,dp,hd,mp,z,_ = values
    isfinite(t) && t>0 && isfinite(z) && all(v->isfinite(v) && v>=0,(m,h,p,he,i,j,e,D,dp,hd,mp)) ||
        throw(ArgumentError("Invalid primordial mixture, temperature or H₂⁺ partition"))
    mixture = (;D,dp,hd,mp,z)
    # The seven-density memo key omits both molecular ions and D.
    _equilibrium_constants_core(t,m,h,p,he,i,j,e,pairs,coulomb,hs,par,mixture)
end

function _equilibrium_constants_core(T::S, nH2::S, nH::S, nHp::S, nHe::S, nHep::S, nHepp::S, ne::S,
                                     pairs::Bool, coulomb::Bool, hs::Bool, par::HSPar,
                                     mixture=nothing) where {S}
    kT    = K_BOLTZ * T
    lH    = _lam3(M_H, T)
    lH2   = _lam3(2.0 * M_H, T)
    lp    = _lam3(M_P, T)
    le    = _lam3(M_E, T)
    lHe   = _lam3(M_HE, T)
    lHep  = _lam3(M_HE - M_E, T)
    lHepp = _lam3(M_HE - 2.0 * M_E, T)

    z0 = zero(T)
    lnZH_id   = _lnZ_ideal(HI_DATA, T)
    lnZH2_id  = lnZ_H2(T, z0; par)
    lnZHe_id  = _lnZ_ideal(HEI_DATA, T)
    lnZHep_id = _lnZ_ideal(HEII_DATA, T)

    if mixture === nothing
        dμ = delta_mu_ex_7(T, nH2, nH, nHp, nHe, nHep, nHepp, ne; pairs, coulomb, hs, par)
    else
        dμ, μmp = _mixture_shifts(T, nH2 + mixture.hd, nH + mixture.D, nHp + mixture.dp,
            nHe, nHep, nHepp, ne, mixture.mp, empty_heavy_ions(S), pairs, coulomb, hs, par)
    end
    dμ_H2, dμ_H, dμ_Hp, dμ_He, dμ_Hep, dμ_Hepp, dμ_e = dμ

    lnK_H2_noexp  = log(lH2 / (lH * lH)) + 2.0 * lnZH_id - lnZH2_id + (dμ_H2 - 2.0 * dμ_H)
    lnK_H_noexp   = log(4.0 * lH / (lp * le)) - lnZH_id + (dμ_H - dμ_Hp - dμ_e)
    lnK_He1_noexp = log(2.0 * lHe / (lHep * le)) + lnZHep_id - lnZHe_id + (dμ_He - dμ_Hep - dμ_e)
    lnK_He2_noexp = log(2.0 * lHep / (lHepp * le)) - lnZHep_id + (dμ_Hep - dμ_Hepp - dμ_e)

    ln_g1_H   = log(HI_DATA[1][2])
    ln_g1_He1 = log(HEI_DATA[1][2])
    ln_g1_He2 = log(HEII_DATA[1][2])
    f1_H   = exp(ln_g1_H   - lnZH_id)
    f1_He1 = exp(ln_g1_He1 - lnZHe_id)
    f1_He2 = exp(ln_g1_He2 - lnZHep_id)
    lnK_H1_noexp    = log(4.0 * lH / (lp * le)) - ln_g1_H + (dμ_H - dμ_Hp - dμ_e)
    lnK_He1_1_noexp = log(2.0 * lHe / (lHep * le)) + ln_g1_He2 - ln_g1_He1 + (dμ_He - dμ_Hep - dμ_e)
    lnK_He2_1_noexp = log(2.0 * lHep / (lHepp * le)) - ln_g1_He2 + (dμ_Hep - dμ_Hepp - dμ_e)

    lnK_H2  = lnK_H2_noexp  - D0_H2_ERG   / kT
    lnK_H   = lnK_H_noexp   - CHI_H_ERG   / kT
    lnK_He1 = lnK_He1_noexp - CHI_HE1_ERG / kT
    lnK_He2 = lnK_He2_noexp - CHI_HE2_ERG / kT

    if mixture === nothing
        # Trace approximation. The binding-energy-scaled volumes suppress
        # dissolved ions at high density. These penalties are absent from
        # f_total. Detailed balance of the rate pairs alone does not imply
        # agreement with its composition derivatives.
        ne_pos   = pval(ne) > 0.0 ? ne : z0
        nc_ub    = ne_pos + nH + nH2 + nHe + nHep
        lnZ_H_ub = lnZ_atom(HI_DATA, T, nc_ub, par.α_ub_H^3)
        g_Hm     = nc_ub * (par.α_ub_H^3 * ((CHI_H_ERG / CHI_HM_ERG)^1.5) * HI_DATA[1][3])
        g_H2     = nc_ub * (par.α_ub_H2^3 * V_H2_UNIT)
        g_H2p    = nc_ub * (par.α_ub_H2^3 * ((D0_H2_ERG / D0_H2P_ERG)^1.5) * V_H2_UNIT)

        lnK_Hm_noexp  = -log(le) + lnZ_H_ub + g_Hm + dμ_Hp - dμ_e
        lnK_H2p_noexp = log(2.0 * lH2 / (lH * lp)) + lnZH_id - log(Zint_H2p(T)) + (g_H2p - g_H2) + (dμ_H2 - dμ_H)
    else
        # In f_total H⁻ has no direct excess term. Its spin cancels
        # that of the free electron. Keep the actual translational
        # masses for both molecular ions, including the bound electron.
        lm = _lam3(M_H + M_E, T)
        lmp = _lam3(2.0 * M_H - M_E, T)
        lnK_Hm_noexp = log(lm / (lH * le)) + lnZH_id - dμ_H - dμ_e
        lnK_H2p_noexp = log(2.0 * lmp / (lH * lp)) + lnZH_id - mixture.z +
                         μmp - dμ_H - dμ_Hp
    end
    lnK_Hm1_noexp = lnK_Hm_noexp + ln_g1_H - lnZH_id
    lnK_Hm        = lnK_Hm_noexp - CHI_HM_ERG / kT
    lnK_H2p       = lnK_H2p_noexp - D0_H2P_ERG / kT
    lnK_Li_noexp  = log(2.0 / (le * Z_Li_el(T))) - dμ_e
    lnK_Li        = lnK_Li_noexp - CHI_LI_ERG / kT

    return (; lnK_H2, lnK_H, lnK_He1, lnK_He2, lnK_Hm, lnK_H2p, lnK_Li,
              lnK_H2_noexp, lnK_H_noexp, lnK_He1_noexp, lnK_He2_noexp,
              lnK_H1_noexp, lnK_He1_1_noexp, lnK_He2_1_noexp,
              lnK_Hm_noexp, lnK_Hm1_noexp, lnK_H2p_noexp, lnK_Li_noexp,
              f1_H, f1_He1, f1_He2, lnZH_id, lnZHe_id, lnZHep_id, dμ)
end

function equilibrium_constants(T, nH2, nH, nHp, nHe, nHep, nHepp, ne;
                               pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                               par::HSPar = DEFAULT_HSPAR)
    S = promote_type(typeof(T), typeof(nH2), typeof(nH), typeof(nHp),
                     typeof(nHe), typeof(nHep), typeof(nHepp), typeof(ne), Float64)
    TS = convert(S, T)
    aS = (convert(S, nH2), convert(S, nH), convert(S, nHp), convert(S, nHe),
          convert(S, nHep), convert(S, nHepp), convert(S, ne))
    if S <: ForwardDiff.Dual && _eqk_oconst(TS) && all(_eqk_oconst, aS)
        V = ForwardDiff.valtype(S)
        eqV = equilibrium_constants(ForwardDiff.value(TS), map(ForwardDiff.value, aS)...;
                                    pairs, coulomb, hs, par)
        return _eqk_lift_nt(S, eqV)::_EqkOut{S}
    end
    if S <: ForwardDiff.Dual && (ForwardDiff.valtype(S) <: ForwardDiff.Dual) && _eqk_vconst(TS) && all(_eqk_vconst, aS)
        eq1 = equilibrium_constants(_eqk_strip_v(TS), map(_eqk_strip_v, aS)...;
                                    pairs, coulomb, hs, par)
        return _eqk_embed_nt(S, eq1)::_EqkOut{S}
    end
    memo = _get_eqk_memo()
    key = (TS, aS, pairs, coulomb, hs, par)::_EqkKey{S}
    if S === Float64
        if memo.f64_out !== nothing && memo.f64_in === key
            return memo.f64_out::_EqkOut{Float64}
        end
        out = _equilibrium_constants_core(TS, aS..., pairs, coulomb, hs, par)::_EqkOut{Float64}
        memo.f64_in = key; memo.f64_out = out
        return out
    elseif S <: ForwardDiff.Dual
        sl = get(memo.slots, S, nothing)
        if sl === nothing
            sl = _EqkTypedSlot{S}()
            memo.slots[S] = sl
        end
        slt = sl::_EqkTypedSlot{S}
        if slt.valid && slt.key === key
            return slt.out
        end
        out = _equilibrium_constants_core(TS, aS..., pairs, coulomb, hs, par)::_EqkOut{S}
        slt.key = key; slt.out = out; slt.valid = true
        return out
    end
    return _equilibrium_constants_core(TS, aS..., pairs, coulomb, hs, par)::_EqkOut{S}
end

# ==============================================================================
# 2. Composite Per-Group Photoionization Quadrature (Zero Grey/Edge Aliasing!)
# ==============================================================================
const _GL8_X = (
    0.019855071751231884, 0.10166676129318663, 0.23723379504183551, 0.40828267875217510,
    0.59171732124782490,  0.76276620495816449, 0.89833323870681337, 0.98014492824876812,
)
const _GL8_W = (
    0.05061426814518813,  0.11119051722668724, 0.15685332293894364, 0.18134189168918099,
    0.18134189168918099,  0.15685332293894364, 0.11119051722668724, 0.05061426814518813,
)

# Physical threshold breakpoints [eV] used to split composite GL sub-intervals inside any group
const _PHOTO_SPLITS_EV = (
    0.05, 0.755099, 0.8, 1.511, 3.3996, 10.204, 11.2, 13.5984345, 24.587388, 54.417763,
    200.0, 1000.0, 5000.0, 25000.0, 1.25e5, 6.25e5, 3.0e6
)

"""
Precomputed composite Gauss-Legendre frequency quadrature per group for an arbitrary
`ng`-group partition `edges_ev` (immutable, zero mutable global state).
Splitting each group at physical photoionization thresholds eliminates grey/wide-group aliasing.
"""
struct GroupPhotoTable
    ng::Int
    edges_ev::Vector{Float64}
    lo_ev::Vector{Float64}         # ng [eV] lower group edge (0.0 for g = 1)
    hi_ev::Vector{Float64}         # ng [eV] upper group edge (Inf for g = ng)
    g_start::Vector{Int}           # ng+1 CSR offsets into flat node arrays
    ν_nodes::Vector{Float64}       # [Hz]
    w_dν::Vector{Float64}          # [Hz]
    σ_hm::Vector{Float64}          # [cm²]
    σ_h1::Vector{Float64}          # [cm²]
    σ_he1::Vector{Float64}         # [cm²]
    σ_he2::Vector{Float64}         # [cm²]
    E_mid_erg::Vector{Float64}     # ng [erg]
    g_ir::Int
    g_opt::Int
    g_lw::Int
    g_hi::Int                      # group containing H I Lyman continuum (13.6–24.6 eV)
    g_he1::Int                     # group containing He I continuum (24.6–54.4 eV)
    g_he2::Int                     # group containing He II continuum (> 54.4 eV)
end

function build_photo_table(ng::Int, edges_ev::Vector{Float64})
    lo_ev   = Vector{Float64}(undef, ng)
    hi_ev   = Vector{Float64}(undef, ng)
    g_start = Vector{Int}(undef, ng + 1)
    ν_nodes = Float64[]; w_dν = Float64[]
    σ_hm = Float64[]; σ_h1 = Float64[]; σ_he1 = Float64[]; σ_he2 = Float64[]
    E_mid = Vector{Float64}(undef, ng)

    E_min_ev = 1.0e-3
    E_max_ev = 1.5e7

    for g in 1:ng
        g_start[g] = length(ν_nodes) + 1
        elo_true = g == 1  ? 0.0 : edges_ev[g - 1]
        ehi_true = g == ng ? Inf : edges_ev[g]
        lo_ev[g] = elo_true
        hi_ev[g] = ehi_true
        elo = g == 1  ? E_min_ev : edges_ev[g - 1]
        ehi = g == ng ? max(E_max_ev, 5.0 * elo) : edges_ev[g]
        E_mid[g] = sqrt(elo * ehi) * EV_ERG

        # Collect strictly interior physical breakpoints inside (elo, ehi)
        pts = Float64[elo]
        for sp in _PHOTO_SPLITS_EV
            if sp > elo * (1.0 + 1e-9) && sp < ehi * (1.0 - 1e-9)
                push!(pts, sp)
            end
        end
        push!(pts, ehi)

        for isub in 1:(length(pts) - 1)
            ln_lo = log(pts[isub])
            ln_hi = log(pts[isub + 1])
            dln   = ln_hi - ln_lo
            for q in 1:8
                E_ev = exp(ln_lo + _GL8_X[q] * dln)
                ν    = (E_ev * EV_ERG) / H_PLANCK
                push!(ν_nodes, ν)
                push!(w_dν,    _GL8_W[q] * dln * ν)
                push!(σ_hm,    sigma_hm_bf(ν))
                push!(σ_h1,    sigma_hyd_bf(1, 1, ν))
                push!(σ_he1,   sigma_he1_bf(ν))
                push!(σ_he2,   sigma_hyd_bf(2, 1, ν))
            end
        end
    end
    g_start[ng + 1] = length(ν_nodes) + 1

    # Identify characteristic groups cleanly for any ng
    _find_g(E_target) = ng == 1 ? 1 : clamp(searchsortedlast(edges_ev, E_target) + 1, 1, ng)
    g_ir  = 1
    g_opt = _find_g(2.0)
    g_hi  = _find_g(15.0)
    g_he1 = _find_g(30.0)
    g_he2 = _find_g(60.0)
    g_lw  = 0
    if ng >= 3
        for g in 1:ng
            if lo_ev[g] <= 12.4 && hi_ev[g] >= 12.4
                g_lw = g
                break
            end
        end
    end
    return GroupPhotoTable(ng, copy(edges_ev), lo_ev, hi_ev, g_start,
                           ν_nodes, w_dν, σ_hm, σ_h1, σ_he1, σ_he2,
                           E_mid, g_ir, g_opt, g_lw, g_hi, g_he1, g_he2)
end

const _DEFAULT_MG6_VEC   = collect(DEFAULT_MG6_EDGES_EV)
const DEFAULT_PHOTO_MG6  = build_photo_table(6, _DEFAULT_MG6_VEC)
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
Group-averaged `(⟨σ / hν⟩_g)` [cm² erg⁻¹] for H⁻, H I, He I, He II at temperature `T_s`
inside group `g` using `exp(+hν_ref / kT_s)` shifted weights (zero underflow at all `T_s > 0`).
"""
function group_sigma_over_hnu(pt::GroupPhotoTable, g::Int, T_s)
    S = promote_type(typeof(T_s), Float64)
    den = zero(S)
    n_hm = zero(S); n_h1 = zero(S); n_he1 = zero(S); n_he2 = zero(S)
    i1 = pt.g_start[g]
    i2 = pt.g_start[g + 1] - 1
    ν_ref = pt.ν_nodes[i1]
    @inbounds for q in i1:i2
        ν  = pt.ν_nodes[q]
        dw = pt.w_dν[q]
        ih = 1.0 / (H_PLANCK * ν)
        w  = _planck_norm_w_shifted(ν, ν_ref, T_s) * dw
        den   += w
        n_hm  += w * pt.σ_hm[q]  * ih
        n_h1  += w * pt.σ_h1[q]  * ih
        n_he1 += w * pt.σ_he1[q] * ih
        n_he2 += w * pt.σ_he2[q] * ih
    end
    id = one(S) / den
    return (n_hm * id, n_h1 * id, n_he1 * id, n_he2 * id)
end

"""
Exact Milne ground-state radiative recombination coefficient `α_1(T)` [cm³ s⁻¹] computed
directly from the same composite quadrature cross sections as `Γ_1` with analytical
cancellation of `exp(±χ/kT)`:
`α_1 = exp(-lnK_noexp) * (8π / c²) ∫_{ν_th}^∞ ν² σ(ν) exp(-(hν - χ)/kT) / (1 - exp(-hν/kT)) dν`.
Never overflows or underflows at ANY `T > 0`, and in LTE satisfies `α_1 * K_eq === Γ_1,eq`!
"""
function _milne_alpha_from_table(pt::GroupPhotoTable, T, σ_vec::Vector{Float64},
                                 χ_erg::Float64, lnK_noexp)
    acc = _milne_acc_from_table(pt, T, σ_vec, χ_erg)
    return acc * exp(-lnK_noexp)
end

"""Milne integral `∫ (8π ν²/c²) σ(ν) e^{-(hν-χ)/kT} / (1 - e^{-hν/kT}) dν` (the rate coefficient without the
Saha factor `exp(-lnK_noexp)`, which is applied by the caller to the density product via `_scx`)."""
function _milne_acc_from_table(pt::GroupPhotoTable, T, σ_vec::Vector{Float64}, χ_erg::Float64)
    S   = promote_type(typeof(T), Float64)
    kT  = K_BOLTZ * T
    acc = zero(S)
    c2  = 8.0 * π / (C_LIGHT * C_LIGHT)
    @inbounds for q in eachindex(pt.ν_nodes)
        σ = σ_vec[q]
        σ > 0.0 || continue
        ν = pt.ν_nodes[q]
        hν = H_PLANCK * ν
        du = (hν - χ_erg) / kT
        pval(du) > 700.0 && continue
        u  = hν / kT
        inv_om = pval(u) > 35.0 ? one(S) : one(S) / (-expm1(-u))
        acc += (c2 * ν * ν * σ * pt.w_dν[q]) * exp(-du) * inv_om
    end
    return acc
end

"""
    radiation_spectral_T(T_gas, E_g, b_g, pt) -> T_spec [K]

Intra-group Planckian weighting temperature for multigroup photoionization and opacity
averages. Returns `T_gas` directly (standard multigroup Planckian-in-group approximation,
parameter- and clamp-free; converges to exact monochromatic spectra under group refinement
and satisfies exact Kirchhoff/Milne detailed balance when `E_g = a_rad T_gas⁴ b_g(T_gas)`).
"""
@inline function radiation_spectral_T(T_gas, E_g::AbstractVector, b_g::AbstractVector, pt::GroupPhotoTable)
    S = promote_type(typeof(T_gas), eltype(E_g), Float64)
    return convert(S, T_gas)
end

# ==============================================================================
# 3. Validated Titan v1 Literature Rate Coefficients (With Citations & Ranges)
# ==============================================================================
@inline function _lnpoly(lT, c::Tuple)
    s = zero(lT)
    for (i, a) in enumerate(c)
        s += a * lT^(i - 1)
    end
    return s
end

"""H + e⁻ → H⁺ + 2 e⁻ [cm³ s⁻¹] (Voronov 1997, ADNDT 65, 1; `10³–10⁸ K`)."""
@inline k_coll_ion_H(T)   = voronov_ion(T, CHI_H_ERG, VORONOV97_H)
"""He + e⁻ → He⁺ + 2 e⁻ [cm³ s⁻¹] (Voronov 1997, ADNDT 65, 1; `10³–10⁸ K`)."""
@inline k_coll_ion_He1(T) = voronov_ion(T, CHI_HE1_ERG, VORONOV97_HE1)
"""He⁺ + e⁻ → He²⁺ + 2 e⁻ [cm³ s⁻¹] (Voronov 1997, ADNDT 65, 1; `10³–10⁸ K`)."""
@inline k_coll_ion_He2(T) = voronov_ion(T, CHI_HE2_ERG, VORONOV97_HE2)

const _AAZN_K1_C = (-32.71396786, 13.536556, -5.73932875, 1.56315498, -0.2877056,
                     3.48255977e-2, -2.63197617e-3, 1.11954395e-4, -2.03914985e-6)
"""
H + e⁻ → H⁺ + 2 e⁻ [cm³ s⁻¹] (Abel et al. 1997, New Astron. 2, 181, k1; Janev et al. 1987).
- Validity range: `10³ K ≤ T ≤ 10⁸ K` (`0` below `1000 K`).
"""
@inline function k1_aazn(T)
    pval(T) < 1000.0 && return zero(T)
    return exp(_lnpoly(log(T / _KEV_AAZN), _AAZN_K1_C))
end

const _AAZN_K14_C = (-18.01849334, 2.3608522, -0.28274430, 1.62331664e-2, -3.36501203e-2,
                      1.17832978e-2, -1.65619470e-3, 1.06827520e-4, -2.63128581e-6)
@inline _ln_k14_fit(T) = _lnpoly(log(min(T, 1.0e8) / _KEV_AAZN), _AAZN_K14_C)

# v1 ChemRates and ChemNet.reverse_k anchor the exothermic direction
# at 3000 and 6000 K. For dilute ground-state H, K_Hm ∝ T^(3/2) exp(-χ/kT).
# A power law for the inverse is therefore equivalent to one for k14 exp(χ/kT).
# Continue this latter quantity, keeping the actual v2 EOS in the inverse.
const _K14_JOIN = 3000.0
_ln_k14_anchor(T) = _ln_k14_fit(T) + CHI_HM_ERG / (K_BOLTZ * T)
const _K14_LOG = _ln_k14_anchor(_K14_JOIN)
const _K14_POWER = (_ln_k14_anchor(2 * _K14_JOIN) - _K14_LOG) / log(2.0)
@inline _ln_k14_scaled(T) = _K14_LOG + _K14_POWER * log(T / _K14_JOIN)
@inline _k14_cold(T, scaled) = exp(scaled - CHI_HM_ERG / (K_BOLTZ * T))

"""
H⁻ + e⁻ → H + 2 e⁻ [cm³ s⁻¹] (Abel et al. 1997, New Astron. 2, 181, k14; Janev et al. 1987).
Below 3000 K use the v1 two-point extrapolation with the detachment threshold restored.
"""
@inline function k_hm_edetach(T)
    pval(T) >= _K14_JOIN && return exp(_ln_k14_fit(T))
    return _k14_cold(T, _ln_k14_scaled(T))
end

@inline function _hm_electron_pair(T, eqk, nH, ne)
    if pval(T) >= _K14_JOIN
        k = k_hm_edetach(T)
        return k, k * _scx(-eqk.lnK_Hm, nH, ne, ne)
    end
    # Cancel the threshold analytically even when the forward rate
    # underflows. The reverse source still has a finite derivative.
    scaled = _ln_k14_scaled(T)
    return _k14_cold(T, scaled), _scx(scaled - eqk.lnK_Hm_noexp, nH, ne, ne)
end

"""
Associative detachment `H⁻ + H → H₂ + e⁻` [cm³ s⁻¹]
(Kreckel et al. 2010, Science 329, 69; exact v1 formula).
- Validity range: `1 K ≤ T ≤ 10⁵ K`.
"""
@inline function k_hm_assoc(T)
    Tc = clamp(T, 1.0, 1.0e5)
    return 1.35e-9 * (Tc^0.098493 + 0.32852 * Tc^0.5561 + 2.771e-7 * Tc^2.1826) /
           (1.0 + 6.191e-3 * Tc^1.0461 + 8.9712e-11 * Tc^3.0424 + 3.2576e-14 * Tc^3.7741)
end

"""
Mutual neutralization `H⁻ + H⁺ → 2 H` [cm³ s⁻¹]
(Croft, Dickinson & Gadea 1999; Glover & Abel 2008 k5).
- Validity range: `10 K ≤ T ≤ 10⁵ K`.
"""
@inline function k_hm_mutneut(T)
    return 2.4e-6 / sqrt(T) * (1.0 + T / 20000.0)
end

"""
Associative ionization `H⁻ + H⁺ → H₂⁺ + e⁻` [cm³ s⁻¹]
(Poulaert et al. 1978; Glover & Abel 2008 k16).
- Validity range: `10 K ≤ T ≤ 10⁵ K`.
"""
@inline function k_hm_hp_h2p(T)
    return pval(T) <= 8000.0 ? (6.9e-9 * T^(-0.35)) : (9.6e-7 * T^(-0.90))
end

"""
Radiative association `H + H⁺ → H₂⁺ + γ` [cm³ s⁻¹]
(Ramaker & Peek 1976; Stancil, Babb & Dalgarno 1993; Glover & Abel 2008 k3).
- Validity range: `1 K ≤ T ≤ 32000 K`.
"""
@inline function k_h2p_radassoc(T)
    l = log10(clamp(T, 1.0, 32000.0))
    return exp10(-19.38 - 1.523 * l + 1.118 * l * l - 0.1269 * l * l * l)
end

"""
Dissociative recombination `H₂⁺ + e⁻ → 2 H` [cm³ s⁻¹]
(Schneider et al. 1994; Abel et al. 1997 k18; Glover & Abel 2008 k6).
- Validity range: `10 K ≤ T ≤ 10⁵ K`.
"""
@inline function k_h2p_dr(T)
    return pval(T) < 617.0 ? (1.0e-8 + zero(T)) : (1.32e-6 * T^(-0.76))
end

"""
Three-body H₂ formation `3 H → H₂ + H` [cm⁶ s⁻¹]
(Palla, Salpeter & Stahler 1983, ApJ 271, 632, k4; used in Titan v1 `ChemRates.modern`).
- Validity range: `100 K ≤ T ≤ 10⁴ K` (`H₂` collider `k6 = k4 / 8`).
"""
@inline k4_pss(T) = 5.5e-29 / T

"""
Three-body H₂ formation with He `2 H + He → H₂ + He` [cm⁶ s⁻¹]
(Walkauskas & Kaufman 1975; Glover & Abel 2008 Table A1 k32).
- Validity range: `100 K ≤ T ≤ 10⁴ K`.
"""
@inline k32_ga08(T) = 6.9e-32 * T^(-0.4)

# Deuterium and HD rates inherited from v1 (PopIIIMaterial.jl:2054–2068).
# Savin (2002), Tables 1 and 2, gives separate fits for ground-state
# charge transfer. Their ratio can cross unity even where the tabulated
# forward rate is smaller. See docs/verification/graded-start/exchange/charge.md.
"""`H⁺ + D → H + D⁺` [cm³ s⁻¹]. Savin fit at 2.7–200,000 K, v1 continuation above."""
@inline hd_k50(T) = pval(T) <= 2.0e5 ? max(zero(T), 2.0e-10 * T^0.402 * exp(-37.1 / T) - 3.31e-17 * T^1.48) :
                                       2.5e-8 * (T / 2.0e5)^0.402
"""`H + D⁺ → H⁺ + D` [cm³ s⁻¹]. Savin fit at 2.7–200,000 K."""
@inline hd_k51(T) = 2.06e-10 * T^0.396 * exp(-33.0 / T) + 2.03e-9 * T^(-0.332)
"""`H₂ + D⁺ → HD + H⁺` [cm³ s⁻¹]. Galli & Palla (2002), Table 1. Titan holds the fit constant above 10,000 K."""
@inline hd_k52(T) = pval(T) <= 1.0e4 ? (l = log10(T); max(zero(T), 1.0e-9 * (0.417 + 0.846 * l - 0.137 * l * l))) :
                                       (1.609e-9 + zero(T))
"""`HD + H⁺ → H₂ + D⁺` [cm³ s⁻¹]. Galli & Palla (2002), reaction 4. Extrapolated outside 30–600 K."""
@inline hd_k53(T) = 1.1e-9 * exp(-488.0 / T)
# The two fits in Glover & Abel (2008), Table A1, reaction 37, differ
# by 6% at 2000 K. Use their last intersection in the measured overlap
# (Michael et al. 2004, 1166–2112 K). This minimizes the interval changed
# while retaining both coefficients and a continuous rate with a slope change.
const HD_K54_JOIN_K = 1862.606660650243

"""`H₂ + D → HD + H` [cm³ s⁻¹]. The Arrhenius fit is extrapolated above 2112 K."""
@inline function hd_k54(T)
    if pval(T) <= HD_K54_JOIN_K
        l = log10(max(T, 10.0))
        return exp10(-56.4737 + l * (5.88886 + l * (7.19692 + l * (2.25069 + l * (-2.16903 + l * 0.317887)))))
    end
    return 3.17e-10 * exp(-5207.0 / T)
end
"""`HD + H → H₂ + D` [cm³ s⁻¹] (Shavitt 1959; Clark et al. 2011; matched Arrhenius tail < 200 K)."""
@inline function hd_k55(T)
    if pval(T) <= 200.0
        return exp(log(5.25e-11) - 4430.0 / 200.0 + 173900.0 / 4.0e4 -
                   (4430.0 - 2.0 * 173900.0 / 200.0) * (1.0 / T - 1.0 / 200.0))
    end
    return 5.25e-11 * exp(-4430.0 / T + 173900.0 / (T * T))
end
"""`D + H⁻ → HD + e⁻` [cm³ s⁻¹] (Kreckel et al. 2010, Science 329, 69; `1–10⁵ K`)."""
@inline hd_k56(T) = k_hm_assoc(T)

"""HD LTE cooling per molecule [erg s⁻¹] (Coppola et al. 2011, MNRAS 415, 487; `10–30000 K`)."""
@inline function hd_lte(T)
    t = clamp(T, 10.0, 3.0e4)
    l = log10(t)
    return exp10(min(-55.5725 + l * (56.649 + l * (-37.9102 + l * (12.698 + l * (-2.02424 + l * 0.122393)))), 0.0))
end

"""HD–H low-density cooling coefficient [erg cm³ s⁻¹] (Wrathmall, Gusdorf & Flower 2007; `10–6000 K`)."""
@inline function hd_low(T)
    t = clamp(T, 10.0, 6.0e3)
    l = log10(t * 1.0e-3)
    return exp10(-23.175780 + l * (1.5035261 + l * (0.40871403 + l * (0.17849311 + l * (-0.077291388 + l * 0.10031326)))))
end

# ==============================================================================
# 4. Unpack Coupled Species (Positive-by-Construction Simplex)
# ==============================================================================
"""C² strictly positive, reciprocal-symmetric, zero-overflow bijection ℝ → (0, ∞)."""
@inline function _posmap(δ)
    if pval(δ) >= 0.0
        r = δ / (one(δ) + δ)
        return one(δ) + δ + 0.5 * r * r
    end
    u = -δ
    r = u / (one(δ) + u)
    return one(δ) / (one(δ) + u + 0.5 * r * r)
end

# The stored coordinates a and b have unit total with their implicit
# complement. Re-adding all three rounded fractions can move an unchanged
# composition by an ulp. Sum the changes about one instead. If the total
# would shrink by more than half, use the positive sum to avoid cancellation
# near zero. Also retain the positive sum when any trace guard is active.
@inline function _simplex_pair(a, b, da, db)
    floor = 1e-300
    neutral = 1.0 - a - b
    w0 = max(neutral, floor)
    wa = max(a, floor) * _posmap(da)
    wb = max(b, floor) * _posmap(db)
    change = (wa - a) + (wb - b)
    total = if min(a,b,neutral) >= floor && pval(change) >= -0.5
        one(change) + change
    else
        w0 + wa + wb
    end
    scale = one(total) / total
    return w0 * scale, wa * scale, wb * scale
end

"""
Decode the positive H, He and optional D fractions from the coupled Newton
coordinates. For an interior base state a zero correction is the identity.
The neutral component is implicit in the state. All three weights in each
element share a normalization, with the usual floating point roundoff.
"""
@inline function unpack_species_softmax(x0::AbstractVector{Float64}, δx,
                                        include_D::Bool)
    xH,xHp,xH2 = _simplex_pair(x0[I_HP],x0[I_H2],δx[I_HP],δx[I_H2])
    xHe,xHep,xHepp = _simplex_pair(x0[I_HEP],x0[I_HEPP],δx[I_HEP],δx[I_HEPP])
    if include_D && length(x0) >= 6
        xD,xDp,xHD = _simplex_pair(x0[I_DP],x0[I_HD],δx[I_DP],δx[I_HD])
    else
        xD = xDp = xHD = zero(xH)
    end
    return (; xH, xHp, xH2, xHe, xHep, xHepp, xD, xDp, xHD)
end

"""Convert coupled fractional state `x` at `(ρ, X, Y)` to physical number densities [cm⁻³]."""
# Neutral-fraction complement `max(1 - Σx, 0)`.  With `straight_through = true` the VALUE is the same but the
# partials are those of the unclamped complement.  A fully ionized zone stores x_H+ = 1 - O(1e-30) as exactly 1.0
# (the representable neutral fraction is 0 or k·1.1e-16), so the clamp drops the derivative d n_H0/d x_H+ = -n_H,tot
# that the kinetic response Jacobian needs (the stiff ionization/recombination rate ~1e13 s⁻¹ would read as 0.03 s⁻¹ and
# the ω → 0 response picks up a spurious slow mode, giving c_P < 0).  Used by the linear-response map only; the Newton
# residual keeps the discrete (clamped) function so that its AD Jacobian is that of what it evaluates.
@inline _compl_nn(c, straight_through::Bool) = (straight_through && pval(c) <= 0.0) ? c - pval(c) : max(c, zero(c))

@inline function species_densities(ρ, X, Y,
                                   xHp, xH2, xHep, xHepp;
                                   xDp = zero(xHp), xHD = zero(xHp),
                                   include_D::Bool = false,
                                   d_over_h = D_OVER_H,
                                   straight_through::Bool = false)
    nH_tot  = ρ * X / M_H
    nHe_tot = ρ * Y / M_HE
    xH  = include_D ? _compl_nn(one(xHp) - xHp - xH2 - d_over_h * xHD, straight_through) :
                      _compl_nn(one(xHp) - xHp - xH2, straight_through)
    xHe = _compl_nn(one(xHep) - xHep - xHepp, straight_through)
    nH    = nH_tot * xH
    nHp   = nH_tot * xHp
    nH2   = 0.5 * nH_tot * xH2
    nHe   = nHe_tot * xHe
    nHep  = nHe_tot * xHep
    nHepp = nHe_tot * xHepp
    if include_D
        nD_tot = d_over_h * nH_tot
        xD  = _compl_nn(one(xDp) - xDp - xHD, straight_through)
        nD  = nD_tot * xD
        nDp = nD_tot * xDp
        nHD = nD_tot * xHD
    else
        z = zero(nH)
        nD_tot = z; xD = z; nD = z; nDp = z; nHD = z
    end
    ne = nHp + nHep + 2.0 * nHepp + nDp
    return (; nH_tot, nHe_tot, nD_tot, nH, nHp, nH2, nHe, nHep, nHepp, nD, nDp, nHD, xD, xH, ne)
end

# Safe exponential helper that only skips genuine Float64 underflow (< -700)
@inline _exp_safe(x) = pval(x) < -700.0 ? zero(x) : exp(x)

# Overflow-safe `a·b·exp(lnc)` and `a·b·c·exp(lnc)`: the equilibrium-constant factor is distributed over the
# density factors, `Π (f_i exp(lnc/n))`, so a detailed-balance reverse rate `k_fwd exp(lnK)` multiplying a
# product of (possibly 1e-200) densities never forms the intermediate `exp(lnc)` (which overflows for
# |lnc| > 709, e.g. lnK_H ≈ +529 and lnK_Hm ≈ -402 at T = 1e8 K, ρ = 300 g/cm³).  Algebraically identical;
# overflows only if the product itself does.
# A factor that is exactly zero (e.g. the neutral-H density when x_H+ rounds to 1: the equilibrium neutral
# fraction is e^{-O(10²-10³)} there, below the double range) makes the term exactly 0·exp(lnc) = 0; the
# guard only acts when exp(lnc/n) itself would overflow (|lnc/n| > 700), where the unguarded product is 0·Inf = NaN.
@inline function _ldexp_scale(x, px::Float64)
    e = clamp(exponent(px), -1020, 1020)
    return x * ldexp(1.0, -e), Float64(e) * log(2.0)
end

@inline function _scx(lnc, a, b)
    pa = Float64(pval(a)); pb = Float64(pval(b)); pl = Float64(pval(lnc))
    (!isfinite(pa) || !isfinite(pb) || !isfinite(pl)) && return a * b * exp(lnc)
    if pa > 0.0 && pb > 0.0
        hl = 0.5 * pl
        if abs(hl + log(pa)) < 680.0 && abs(hl + log(pb)) < 680.0 && abs(pl) < 1360.0
            h = exp(0.5 * lnc)
            return (a * h) * (b * h)
        end
        as, la = _ldexp_scale(a, pa)
        bs, lb = _ldexp_scale(b, pb)
        s = lnc + (la + lb)
        return pval(s) < -745.0 ? zero(a * b * lnc) : (as * bs) * exp(s)
    elseif pa == 0.0 && pb > 0.0
        bs, lb = _ldexp_scale(b, pb)
        sb = pl + lb
        return (sb < -745.0 || sb > 700.0) ? zero(a * b * lnc) : (a * bs) * exp(lnc + lb)
    elseif pb == 0.0 && pa > 0.0
        as, la = _ldexp_scale(a, pa)
        sa = pl + la
        return (sa < -745.0 || sa > 700.0) ? zero(a * b * lnc) : (b * as) * exp(lnc + la)
    end
    return zero(a * b * lnc)
end
@inline function _scx(lnc, a, b, c)
    pa = Float64(pval(a)); pb = Float64(pval(b)); pc = Float64(pval(c)); pl = Float64(pval(lnc))
    (!isfinite(pa) || !isfinite(pb) || !isfinite(pc) || !isfinite(pl)) && return a * b * c * exp(lnc)
    if pa > 0.0 && pb > 0.0 && pc > 0.0
        tl = pl / 3.0
        if abs(tl + log(pa)) < 680.0 && abs(tl + log(pb)) < 680.0 && abs(tl + log(pc)) < 680.0 && abs(pl) < 2040.0
            h = exp(lnc / 3)
            return (a * h) * (b * h) * (c * h)
        end
        as, la = _ldexp_scale(a, pa)
        bs, lb = _ldexp_scale(b, pb)
        cs, lc = _ldexp_scale(c, pc)
        s = lnc + (la + lb + lc)
        return pval(s) < -745.0 ? zero(a * b * c * lnc) : (as * bs * cs) * exp(s)
    elseif pa == 0.0 && pb > 0.0 && pc > 0.0
        bs, lb = _ldexp_scale(b, pb); cs, lc = _ldexp_scale(c, pc)
        sbc = pl + lb + lc
        return (sbc < -745.0 || sbc > 700.0) ? zero(a * b * c * lnc) : (a * bs * cs) * exp(lnc + (lb + lc))
    elseif pb == 0.0 && pa > 0.0 && pc > 0.0
        as, la = _ldexp_scale(a, pa); cs, lc = _ldexp_scale(c, pc)
        sac = pl + la + lc
        return (sac < -745.0 || sac > 700.0) ? zero(a * b * c * lnc) : (b * as * cs) * exp(lnc + (la + lc))
    elseif pc == 0.0 && pa > 0.0 && pb > 0.0
        as, la = _ldexp_scale(a, pa); bs, lb = _ldexp_scale(b, pb)
        sab = pl + la + lb
        return (sab < -745.0 || sab > 700.0) ? zero(a * b * c * lnc) : (c * as * bs) * exp(lnc + (la + lb))
    end
    return zero(a * b * c * lnc)
end
# Smooth C∞ overflow/underflow-free L³² soft-minimum `(a⁻³² + b⁻³²)^(-1/32)` for strictly positive `a, b > 0`:
# rescales `(a, b)` by an exact power of two `ldexp(1.0, -exponent(max(a, b)))` before forming the ratio so
# `ForwardDiff.Dual` quotient denominators lie in `[0.5, 1.0)` across the entire IEEE-754 range `(10⁻³⁰⁸, 10³⁰⁸)`.
# Equals `min(a, b)` across all 53 mantissa bits whenever `min(a, b) / max(a, b) ≤ 0.25` (`(1 + 2⁻⁶⁴)^(-1/32) === 1.0`),
# with `16⁻³¹ ≈ 4.7×10⁻³⁸ ≪ eps(Float64)` derivative continuity at the `0.0625` early-return guard.
@inline function _smooth_min32(a::S, b::S)::S where {S}
    pa = Float64(pval(a)); pb = Float64(pval(b))
    (pa > 0.0 && pb > 0.0 && !isnan(pa) && !isnan(pb)) || return zero(S)
    isfinite(pb) || return a
    isfinite(pa) || return b
    if pa <= pb
        pa < 0.0625 * pb && return a
        sc = ldexp(1.0, -exponent(pb))
        r = (a * sc) / (b * sc)
        r2 = r * r; r4 = r2 * r2; r8 = r4 * r4; r16 = r8 * r8; r32 = r16 * r16
        return a / sqrt(sqrt(sqrt(sqrt(sqrt(one(S) + r32)))))
    else
        pb < 0.0625 * pa && return b
        sc = ldexp(1.0, -exponent(pa))
        q = (b * sc) / (a * sc)
        q2 = q * q; q4 = q2 * q2; q8 = q4 * q4; q16 = q8 * q8; q32 = q16 * q16
        return b / sqrt(sqrt(sqrt(sqrt(sqrt(one(S) + q32)))))
    end
end

# Smooth C² Potekhin unbounding shift `_he1_ion_ub_shift(u2)` for the He⁺(1s) product ion in `He⁰(1s²) ⇌ He⁺(1s) + e⁻`
# (`u2 = n_c α_He³ v_ub(He⁺ 1s)`): bit-identical (`=== u2`) for all `u2 <= 1` (`ρ ≲ 8 g cm⁻³`), matching value `1`,
# 1st derivative `1`, and 2nd derivative `0` at `u2 = 1`, and smoothly asymptoting to `0.5 n_c α_He³ v_ub(He⁰ 1s²)`
# for `u2 >> 1` so `He⁰` always experiences physical net pressure ionization (`v_eff(He⁰) > v_eff(He⁺)`) in dense
# stellar cores (`ρ ~ 10²–10¹⁰ g cm⁻³`), preventing unphysical high-density He⁰ stimulated-emission gain and overflow.
const _HE1_UB_ASYMP = 0.5 * HEI_DATA[1][3] / HEII_DATA[1][3]

@inline function _he1_ion_ub_shift(u2::S)::S where {S}
    Float64(pval(u2)) <= 1.0 && return u2
    s  = u2 - one(S)
    s2 = s * s
    return u2 - (1.0 - _HE1_UB_ASYMP) * (s2 * s) / (one(S) + s2)
end

@inline function _ratio_to_frac(r::S)::S where {S}
    pr = Float64(pval(r))
    pr <= 0.0 && return zero(S)
    pr <= 1.0e100 && return r / (one(S) + r)
    isfinite(pr) || return one(S)
    inv_r = one(S) / r
    return one(S) / (one(S) + inv_r)
end

# `x·exp(lnc)` for x > 0 evaluated linearly in `x` via exact power-of-two `ldexp` rescaling (never calls `log(x)`,
# so 2nd-order nested ForwardDiff at `x ~ 1e-250` has exact zero `∂²x/∂x²` without `1/x²` underflow/overflow).
@inline function _xexp(lnc, x)
    px = Float64(pval(x)); pl = Float64(pval(lnc))
    (!isfinite(px) || !isfinite(pl)) && return x * exp(lnc)
    if abs(pl) < 680.0
        return px > 0.0 ? x * exp(lnc) : zero(x) * one(lnc)
    end
    if px > 0.0
        xs, lsh = _ldexp_scale(x, px)
        s = lnc + lsh
        return pval(s) < -745.0 ? zero(s) * zero(xs) : xs * exp(s)
    end
    return zero(x) * one(lnc)
end

# ==============================================================================
# 5. Master Kinetic Right-Hand Side `primordial_rhs` (Exact Detailed Balance!)
# ==============================================================================
# Fast molecular intermediates conditional on the available atomic H
# and free electrons. The caller supplies both densities explicitly.
# By default set the time derivatives to zero. For a local implicit
# stage with derivative (z - z_old)/dt, eliminate z = (H⁻, H₂⁺)
# from the same two linear equations. The stage caller must also
# carry the H₂⁺ increment in the total positive hydrogen ion balance.
@inline function _molecular_intermediates(T, d, nH, ne, eqk, E_g, b_g, pt,
                                         include_D, ::Type{S}, stage=nothing) where {S}
    nHp, nH2 = d.nHp, d.nH2
    ng = (pt === nothing || isempty(E_g)) ? 0 : pt.ng
    kT = K_BOLTZ * T

    # 2. Multigroup H⁻ photodetachment rate & exact Milne radiative attachment
    Btot   = A_RAD * T^4
    T_spec = ng > 0 ? radiation_spectral_T(T, E_g, b_g, pt) : T

    Γ_hm    = zero(S)
    Γ_he1_E = zero(S)
    Γ_he1_B = zero(S)
    if ng > 0
        @inbounds for g in 1:ng
            shm_s, _, she1_s, _ = group_sigma_over_hnu(pt, g, T_spec)
            cg = C_LIGHT * E_g[g]
            Γ_hm    += cg * shm_s
            Γ_he1_E += cg * she1_s
            bg_val   = g <= length(b_g) ? b_g[g] :
                       planck_frac_scaled(pt.lo_ev[g] * EV_ERG / kT,
                                          isfinite(pt.hi_ev[g]) ? (pt.hi_ev[g] * EV_ERG / kT) : Inf)
            Γ_he1_B += (C_LIGHT * Btot * bg_val) * she1_s
        end
    end

    t6_sq      = (T * 1.0e-6)^2
    mol_t_gate = pval(t6_sq) > 30.0 ? zero(S) : exp(-25.0 * t6_sq)
    nH_saha    = _scx(-eqk.lnK_H, nHp, ne)
    nH_mol_lim = 8.0 * nH_saha + 1.0e3 * d.nH_tot * mol_t_gate
    nH_mol     = _smooth_min32(nH, nH_mol_lim)
    nD_mol     = zero(S)
    if include_D
        nD_tot_0 = d.nD_tot
        if pval(nD_tot_0) > 1.0e-80
            nD_saha    = _scx(-eqk.lnK_H, d.nDp, ne)
            nD_mol_lim = 8.0 * nD_saha + 1.0e3 * nD_tot_0 * mol_t_gate
            nD_mol     = _smooth_min32(d.nD, nD_mol_lim)
        else
            nD_mol     = _smooth_min32(d.nD, 8.0 * _scx(-eqk.lnK_H, d.nDp, ne) + 1.0e3 * nD_tot_0 * mol_t_gate)
        end
    end

    # Helper: group radiation ratio E_g / E_eq,g (exact 1 in LTE; safe scaled Planck at low T)
    @inline function _group_rad_scaled_inv(g::Int)
        ng <= 0 && return (zero(S), zero(S))
        elo = pt.lo_ev[g]
        ehi = pt.hi_ev[g]
        xlo = elo * EV_ERG / kT
        xhi = isfinite(ehi) ? ehi * EV_ERG / kT : Inf
        bs  = planck_frac_scaled(xlo, xhi)
        return (E_g[g] / (Btot * bs), xlo)
    end

    # 3. Algebraic steady-state trace intermediates: H⁻ and H₂⁺
    # 3a. H⁻ channel: ground-state H(1s) + e⁻ ⇌ H⁻ + γ (John 1988 σ_hm_bf via exact Milne relation)
    # One rate for all `ng` (a thermal average of σ_hm_bf: independent of the radiation field), so the grey
    # table supplies the quadrature nodes when no radiation groups exist.
    pt_hm      = pt === nothing ? DEFAULT_PHOTO_GREY : pt
    acc_att    = _milne_acc_from_table(pt_hm, T, pt_hm.σ_hm, CHI_HM_ERG)   # k_att = acc_att exp(-lnK_Hm1_noexp)
    Γ_hm_eff   = Γ_hm
    k_ad   = k_hm_assoc(T)
    k_mn   = k_hm_mutneut(T)
    k_ed, R_edr = _hm_electron_pair(T, eqk, nH_mol, ne)
    k_h2p  = k_hm_hp_h2p(T)
    # reverse rates k_rev = k_fwd exp(Δ lnK) are applied to density products through `_scx` (see there)
    k_h2p_rev = k_h2p * _exp_safe(eqk.lnK_H2p - eqk.lnK_Hm)

    # Optional D + H⁻ ⇌ HD + e⁻ coupling into H⁻ steady state (exact H & D conservation!)
    lnK_HD_noexp = eqk.lnK_H2_noexp
    lnK_HD       = lnK_HD_noexp - D0_HD_ERG / kT
    k56          = include_D ? hd_k56(T) : zero(S)
    k56_revden   = include_D ? _scx(lnK_HD - eqk.lnK_Hm, d.nHD, ne) : zero(S)   # k56_rev nHD ne / k56

    # 3b. H₂⁺ channel:
    k_ra = k_h2p_radassoc(T)
    k_ct = convert(S, 6.4e-10) # Karpas et al. (1979) / AAZN97 k10
    k_dr = k_h2p_dr(T)         # Schneider et al. (1994) / AAZN97 k18
    if ng > 0
        r_opt_sc, xlo_opt = _group_rad_scaled_inv(pt.g_opt)
        Γ_h2p_eff = k_ra * r_opt_sc * _exp_safe(eqk.lnK_H2p_noexp + xlo_opt - D0_H2P_ERG / kT)
    else
        Γ_h2p_eff = zero(S)
    end
    R_ctr = k_ct * _scx(eqk.lnK_H2 - eqk.lnK_H2p, nH2, nHp)               # k_ct_rev nH2 nHp
    R_drr = k_dr * _scx(eqk.lnK_H - eqk.lnK_H2p, nH_mol, nH_mol)          # k_dr_rev nH²

    # Solve 2×2 algebraic steady state for (nHm, nH2p)
    nH1_eff = eqk.f1_H * nH_mol   # the Milne attachment is from H(1s)
    a11 = Γ_hm_eff + k_ad * nH_mol + k_mn * nHp + k_ed * ne + k_h2p * nHp + (include_D ? k56 * nD_mol : zero(S))
    a12 = -k_h2p_rev * ne
    R_da   = k_ad * _scx(eqk.lnK_H2 - eqk.lnK_Hm, nH2, ne)                 # k_da nH2 ne
    R_mnr  = k_mn * _scx(eqk.lnK_H - eqk.lnK_Hm, nH_mol, nH_mol)           # k_mn_rev nH²
    R_att  = _scx(-eqk.lnK_Hm1_noexp, acc_att * nH1_eff, ne)               # k_att nH1 ne
    b1  = R_att + R_edr + R_da + R_mnr + (include_D ? k56 * k56_revden : zero(S))
    a21 = -k_h2p * nHp
    a22 = Γ_h2p_eff + k_ct * nH_mol + k_dr * ne + k_h2p_rev * ne
    b2  = k_ra * nH_mol * nHp + R_ctr + R_drr
    if stage !== nothing
        rate = inv(stage.dt)
        isfinite(rate) && rate > 0 || throw(ArgumentError("Invalid molecular stage duration"))
        a11 += rate
        a22 += rate
        b1 += rate * stage.nHm
        b2 += rate * stage.nH2p
    end
    # Cramer's rule on the row-equilibrated system (row scales s1, s2): identical solution, but det2 = a11 a22 - a12 a21
    # of the unscaled matrix is a product of two small rates (cold molecular gas: 1e-190 each) that underflows to
    # a denormal whose reciprocal overflows (1/4e-316 = Inf -> NaN in n_H-, n_H2+, dx_H2).
    s1 = max(abs(a11), abs(a12))
    s2 = max(abs(a21), abs(a22))
    nHm  = zero(S)
    nH2p = zero(S)
    if pval(s1) > 0.0 && pval(s2) > 0.0
        A11 = a11 / s1; A12 = a12 / s1; B1 = b1 / s1
        A21 = a21 / s2; A22 = a22 / s2; B2 = b2 / s2
        det2 = A11 * A22 - A12 * A21
        if pval(det2) > 0.0
            invd = one(S) / det2
            nHm  = (A22 * B1 - A12 * B2) * invd
            nH2p = (-A21 * B1 + A11 * B2) * invd
        end
    end

    R_H2_Hm  = k_ad * nHm * nH_mol - R_da
    R_H2_H2p = k_ct * nH2p * nH_mol - R_ctr

    (; nHm, nH2p, Γ_hm_eff, Γ_he1_E, Γ_he1_B, R_H2_Hm, R_H2_H2p,
       Btot, lnK_HD_noexp, lnK_HD, k56, k56_revden, R_da, R_ctr)
end

# H₂ formation and destruction channels independent of the atomic CR solve.
@inline function _neutral_h2(T, d, nH, ne, eqk, E_g, pt, N_H2_col, Btot, ::Type{S}) where {S}
    (; nHp, nH2, nHe, nH_tot) = d
    ng = (pt === nothing || isempty(E_g)) ? 0 : pt.ng
    kT = K_BOLTZ * T
    # 4. Three-body H₂ formation ⇌ collisional dissociation (exact DB!)
    # Smooth C∞ guard against IEEE-754 Float64 `1 - x_Hp` mantissa-floor (≳ 5e-16) amplification by exp(-lnK_H2)
    # in ultra-hot, ultra-dense fully ionized stellar interiors (T ≫ 10⁶ K, ρ ≳ 30 g cm⁻³ where x_H,Saha ≪ 10⁻¹⁶).
    # At exact LTE (nH == nH_saha) and for all T ≲ 3×10⁵ K, nH / nH_mol_lim ≤ 10⁻⁶ so nH_mol === nH bit-identically.
    t6_sq      = (T * 1.0e-6)^2
    mol_t_gate = pval(t6_sq) > 30.0 ? zero(S) : exp(-25.0 * t6_sq)
    nH_saha    = _scx(-eqk.lnK_H, nHp, ne)
    nH_mol_lim = 8.0 * nH_saha + 1.0e3 * nH_tot * mol_t_gate
    nH_mol     = _smooth_min32(nH, nH_mol_lim)

    k4 = k4_pss(T)
    R_3b_neu = k4 * nH + (0.125 * k4) * nH2 + k32_ga08(T) * nHe
    R_H2_3b_neu = R_3b_neu * ((nH_mol * nH_mol) - _xexp(eqk.lnK_H2, nH2))
    _, _, _, ke_d = h2_kdiss_analytic(T, nH, nH2, nHe, ne)
    # electron-impact formation by detailed balance: ke_form nH² = ke_d exp(-lnK_H2) nH²
    R_H2_e  = pval(ke_d) > 0.0 ? ne * ke_d * (_scx(-eqk.lnK_H2, nH_mol, nH_mol) - nH2) : -ne * ke_d * nH2
    R_H2_3b = R_H2_3b_neu + R_H2_e

    # 5. Lyman–Werner H₂ photodissociation (WHB11 eq. 1; f_sh applied ONCE here!)
    R_H2_lw = zero(S)
    c_lw_eff = zero(S)
    if ng > 0 && pt.g_lw > 0 && isfinite(pt.hi_ev[pt.g_lw])
        f_sh = h2_lw_shield(N_H2_col, T)
        Δν_lw = (pt.hi_ev[pt.g_lw] - pt.lo_ev[pt.g_lw]) * EV_ERG / H_PLANCK
        c_lw_eff = f_sh * (1.38e-12 * C_LIGHT / (4.0 * π * 1.0e-21 * Δν_lw))
        E_lw = E_g[pt.g_lw]
        xlo_lw = pt.lo_ev[pt.g_lw] * EV_ERG / kT
        xhi_lw = pt.hi_ev[pt.g_lw] * EV_ERG / kT
        bs_lw  = planck_frac_scaled(xlo_lw, xhi_lw)
        R_H2_lw  = c_lw_eff * ((Btot * bs_lw) * _scx(-eqk.lnK_H2_noexp - (pt.lo_ev[pt.g_lw] * EV_ERG - D0_H2_ERG) / kT, nH_mol, nH_mol) - E_lw * nH2)
    end

    (; mol_t_gate, nH_mol, R_3b_neu, R_H2_3b_neu, R_H2_e, R_H2_3b, R_H2_lw, c_lw_eff, ke_d)
end

@inline function _hd_exchange(T, nD, nDp, nHD, nH, nHp, nH2)
    R_fr = hd_k52(T) * nDp * nH2 - hd_k53(T) * nHD * nHp
    R_nx = hd_k54(T) * nD * nH2 - hd_k55(T) * nHD * nH
    R_fr, R_nx
end

# Each term is linear in the D-bearing densities at fixed collision
# partners and radiation. Evaluate in densities or per D nucleus. In
# the latter case form the reverse HD product directly in fractions,
# so it does not underflow before division by the D abundance.
@inline function _deuterium_rates(T, nD, nDp, nHD, nD_tot, k56_revden, nH, nHp, nH2, ne,
                                 eqk, ions, neutral, S_eff_H, α_eff_ne_H, E_g, pt, ::Type{S}) where {S}
    (; nHm, k56, lnK_HD, lnK_HD_noexp, Btot) = ions
    (; mol_t_gate, R_3b_neu, nH_mol, c_lw_eff) = neutral
    ng = (pt === nothing || isempty(E_g)) ? 0 : pt.ng
    kT = K_BOLTZ * T
    nD_saha    = _scx(-eqk.lnK_H, nDp, ne)
    nD_mol_lim = 8.0 * nD_saha + 1.0e3 * nD_tot * mol_t_gate
    nD_mol     = _smooth_min32(nD, nD_mol_lim)
    R_cx = hd_k50(T) * nD * nHp - hd_k51(T) * nDp * nH
    R_fr, R_nx = _hd_exchange(T, nD_mol, nDp, nHD, nH_mol, nHp, nH2)
    R_hd_hm = k56 * (nD_mol * nHm - k56_revden)
    R_D_ion = S_eff_H * nD - α_eff_ne_H * nDp
    R_HD_3b = R_3b_neu * (nH_mol * nD_mol - _xexp(lnK_HD, nHD))
    R_HD_lw = zero(S)
    if ng > 0 && pt.g_lw > 0 && isfinite(pt.hi_ev[pt.g_lw])
        xlo_lw = pt.lo_ev[pt.g_lw] * EV_ERG / kT
        xhi_lw = pt.hi_ev[pt.g_lw] * EV_ERG / kT
        bs_lw  = planck_frac_scaled(xlo_lw, xhi_lw)
        R_HD_lw = c_lw_eff * ((Btot * bs_lw) * _scx(-lnK_HD_noexp - (pt.lo_ev[pt.g_lw] * EV_ERG - D0_HD_ERG) / kT, nH_mol, nD_mol) - E_g[pt.g_lw] * nHD)
    end
    (; R_cx, R_fr, R_nx, dp=R_cx-R_fr+R_D_ion, hd=R_fr+R_nx+R_hd_hm+R_HD_3b+R_HD_lw,
       d=-(R_cx+R_D_ion+R_nx+R_hd_hm+R_HD_3b+R_HD_lw))
end

"""
    primordial_rhs(ρ, T, xHp, xH2, xHep, xHepp, E_g, b_g, pt;
                   X=0.75, Y=0.25, xDp=0, xHD=0, include_D=false, N_H2_col=0, ...)

Compute exact coupled chemical rates `(dx_Hp/dt, dx_H2/dt, dx_Hep/dt, dx_Hepp/dt, [dx_Dp/dt, dx_HD/dt])`
[s⁻¹] AND algebraic steady-state trace intermediate densities `(nHm, nH2p, nLip)` [cm⁻³].

The optional write-only h2_sources receives the signed net production of
H₂ molecules in each reaction channel [cm⁻³ s⁻¹]. Positive values form H₂.
These local rates exclude bulk motion and turbulent mixing.
"""
function primordial_rhs(ρ, T, xHp, xH2, xHep, xHepp,
                        E_g::AbstractVector, b_g::AbstractVector,
                        pt::Union{Nothing,GroupPhotoTable} = nothing;
                        X = 0.75, Y = 0.25,
                        d_over_h = D_OVER_H,
                        hi::HeavyIons = empty_heavy_ions(Float64),
                        xDp = zero(xHp), xHD = zero(xHp), include_D::Bool = false,
                        include_Li::Bool = false,
                        N_H2_col = zero(ρ),
                        pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                        par::HSPar = DEFAULT_HSPAR,
                        cr_trip = nothing, dr = zero(ρ),
                        N_col_H = nothing, N_col_He1 = nothing, N_col_He2 = nothing,
                        straight_through::Bool = false, h2_sources = nothing)
    S = promote_type(typeof(ρ), typeof(T), typeof(X), typeof(Y), typeof(d_over_h),
                     typeof(xHp), eltype(E_g), typeof(hi.n_I), Float64)
    d = species_densities(ρ, X, Y, xHp, xH2, xHep, xHepp; xDp, xHD, include_D, d_over_h, straight_through)
    nH_tot  = d.nH_tot
    nHe_tot = d.nHe_tot
    nH, nHp, nH2 = d.nH, d.nHp, d.nH2
    nHe, nHep, nHepp = d.nHe, d.nHep, d.nHepp
    ng = (pt === nothing || isempty(E_g)) ? 0 : pt.ng

    # Optional trace Li⁺ contribution to ne via exact closed-form positive quadratic root
    # (off by default so ne matches FreeEnergyEOS.equilibrate to machine precision in LTE!)
    ne_base = hi.active ? (d.ne + hi.ne_I) : d.ne
    if include_Li
        kT = K_BOLTZ * T
        nLi_tot   = LI_OVER_H * nH_tot
        lnK_Li_id = log(2.0 / (_lam3(M_E, T) * Z_Li_el(T))) - CHI_LI_ERG / kT
        K_Li_id   = _exp_safe(lnK_Li_id)
        ne = if pval(K_Li_id) > 0.0 && pval(nLi_tot) > 0.0
            b_q = ne_base - K_Li_id
            0.5 * (b_q + sqrt(b_q * b_q + 4.0 * K_Li_id * (ne_base + nLi_tot)))
        else
            ne_base
        end
        nLip = (pval(K_Li_id) > 0.0 && pval(K_Li_id + ne) > 0.0) ? (nLi_tot * K_Li_id / (K_Li_id + ne)) : zero(S)
    else
        ne   = ne_base
        nLip = zero(S)
    end

    # 1. Exact FreeEnergyEOS equilibrium constants (non-nested SDual7!)
    eqk = equilibrium_constants(T, nH2, nH, nHp, nHe, nHep, nHepp, ne; pairs, coulomb, hs, par)

    ions = _molecular_intermediates(T, d, nH, ne, eqk, E_g, b_g, pt, include_D, S)
    (; nHm, nH2p, Γ_hm_eff, R_H2_Hm, R_H2_H2p) = ions
    neutral = _neutral_h2(T, d, nH, ne, eqk, E_g, pt, N_H2_col, ions.Btot, S)
    (; R_H2_3b_neu, R_H2_e, R_H2_3b, R_H2_lw) = neutral

    # 6 & 7. H I, He I, He II ionization/recombination via the ONE Unified Multilevel CR Atom
    #        (runs identically for multigroup ng ≥ 1 AND zero-group ng == 0 — zero fallback!)
    ne_pos_cr = pval(ne) > 0.0 ? ne : zero(ne)
    nc_cr = hi.active ? (ne_pos_cr + nH + nH2 + nHe + nHep + hi.n_I) : (ne_pos_cr + nH + nH2 + nHe + nHep)
    dlnZ_H_ub = lnZ_atom(HI_DATA, T, nc_cr, par.α_ub_H^3) - eqk.lnZH_id
    cr_used = cr_trip
    if cr_used === nothing
        α3_H  = par.α_ub_H^3
        α3_He = par.α_ub_He^3
        dμ_all = hi.active ? delta_mu_ex_7(T, nH2, nH, nHp, nHe, nHep, nHepp, ne; hi, pairs, coulomb, hs, par) : eqk.dμ
        _, dμ_H, dμ_Hp, dμ_He, dμ_Hep, dμ_Hepp, dμ_e = dμ_all
        dlnZ_H   = dlnZ_H_ub
        dlnZ_He  = lnZ_atom(HEI_DATA,  T, nc_cr, α3_He) - eqk.lnZHe_id
        dlnZ_Hep = lnZ_atom(HEII_DATA, T, nc_cr, α3_He) - eqk.lnZHep_id
        dmu_H   = (dμ_H   + dlnZ_H)   - dμ_Hp   - dμ_e
        dmu_He2 = (dμ_Hep + dlnZ_Hep) - dμ_Hepp - dμ_e
        dmu_He1 = (dμ_He  + dlnZ_He)  - (dμ_Hep + dlnZ_Hep) - dμ_e - _he1_ion_ub_shift(nc_cr * α3_He * HEII_DATA[1][3])
        edges_cr = ng > 0 ? pt.edges_ev : Float64[]
        cr_used = solve_cr_triplet(T, ne, nH, nHp, nHe, nHep, nHepp,
                                   E_g, ng, edges_cr;
                                   dr = dr, N_col_H = N_col_H, N_col_He1 = N_col_He1, N_col_He2 = N_col_He2,
                                   nc = nc_cr, α3_H = α3_H, α3_He = α3_He,
                                   dmu_H = dmu_H, dmu_He1 = dmu_He1, dmu_He2 = dmu_He2)
    end
    if cr_used isa CRTripletThermo
        R_Hp_tot   = cr_used.net_ion_H
        R_He1      = cr_used.net_ion_He1
        R_He2      = cr_used.net_ion_He2
        S_eff_H    = cr_used.S_eff_H
        α_eff_ne_H = cr_used.α_eff_ne_H
        Γ_h1 = zero(S); Γ_he1 = zero(S); Γ_he2 = zero(S)
        α_1_H = zero(S); α_1_He1 = zero(S); α_1_He2 = zero(S)
    else
        R_Hp_tot   = cr_used.H.net_ion
        R_He1      = cr_used.He1.net_ion
        R_He2      = cr_used.He2.net_ion
        S_eff_H    = cr_used.H.S_eff
        α_eff_ne_H = cr_used.H.α_eff_ne
        Γ_h1       = cr_used.H.Γ_1
        Γ_he1      = cr_used.He1.Γ_1
        Γ_he2      = cr_used.He2.Γ_1
        α_1_H      = cr_used.H.α_tot
        α_1_He1    = cr_used.He1.α_tot
        α_1_He2    = cr_used.He2.α_tot
    end

    # Smooth C∞ sub-ULP simplex filter on He⁰ ⇌ He⁺ when BOTH `xHe = 1 - xHep - xHepp` AND the true
    # QSS neutral fraction `xHe_eq` lie inside the IEEE-754 Float64 mantissa-depletion wall
    # (`≲ 5e-15 = 10 * SIMPLEX_COMP_MIN`): eliminates single-ULP (`1.11e-16`) quantization staircases
    # on `xHep` at the `1 - xHep - xHepp >= SIMPLEX_COMP_MIN` boundary while keeping physical trace
    # neutral He⁰ ionization (`xHe ~ 10⁻¹⁴–10⁻¹⁰` in EUV He III cavities) completely unattenuated
    # (`w_He1 === 1.0` bit-identically for all `max(xHe, xHe_eq) ≥ 10⁻⁸`, `w_He1 > 0.9999` at `5×10⁻¹⁴`).
    u2_he_cr   = nc_cr * (par.α_ub_He^3 * HEII_DATA[1][3])
    lnK_He1_cr = eqk.lnK_He1 + (u2_he_cr - _he1_ion_ub_shift(u2_he_cr))
    xHe_saha   = if pval(ne_pos_cr) > 0.0 && pval(xHep) > 0.0
        s_he1_f = -Float64(pval(lnK_He1_cr)) + log(Float64(pval(ne_pos_cr))) + log(Float64(pval(xHep)))
        if s_he1_f <= 500.0
            _ratio_to_frac(_scx(-lnK_He1_cr, ne_pos_cr, xHep))
        elseif s_he1_f <= 745.0
            r_sc = _scx(-lnK_He1_cr - 500.0, ne_pos_cr, xHep)
            r_sc / (exp(-500.0) + r_sc)
        else
            one(S)
        end
    else
        zero(S)
    end
    xHe_eq_hi  = if ng > 0
        α_he1_sp = 2.0e-10 / sqrt(max(T, one(S))) + 2.0e-13
        r_he1_r  = (α_he1_sp * ne_pos_cr * xHep + ions.Γ_he1_B * xHe_saha) / (ions.Γ_he1_E + 1.0e-30)
        xHe_rad  = _ratio_to_frac(r_he1_r)
        _smooth_min32(xHe_saha, xHe_rad)
    else
        xHe_saha
    end
    xHe_c     = one(S) - xHep - xHepp
    xHe_pos   = pval(xHe_c) > 0.0 ? xHe_c : zero(S)
    xHe_a2    = xHe_pos * xHe_pos + xHe_eq_hi * xHe_eq_hi
    w_He1     = if pval(xHe_a2) >= 1.0e-16
        one(S)
    else
        xHe_a4 = xHe_a2 * xHe_a2
        xHe_a4 / (xHe_a4 + 6.25e-58)
    end
    R_He1_eff = w_He1 * R_He1

    dx_Hep  = pval(nHe_tot) > 1.0e-260 ? (R_He1_eff - R_He2) / nHe_tot : zero(S)
    dx_Hepp = pval(nHe_tot) > 1.0e-260 ? R_He2 / nHe_tot : zero(S)
    dx_He   = pval(nHe_tot) > 1.0e-260 ? (-R_He1_eff / nHe_tot) : zero(S)

    # 8. Optional Deuterium (D⁺, HD) with exact reciprocal H⁺/H₂/H nucleon conservation
    R_cx  = zero(S)
    R_fr  = zero(S)
    R_nx  = zero(S)
    dx_Dp = zero(S)
    dx_HD = zero(S)
    dx_D  = zero(S)
    if include_D
        nD_tot = d.nD_tot
        if pval(nD_tot) > 1.0e-80
            rates = _deuterium_rates(T, d.nD, d.nDp, d.nHD, nD_tot, ions.k56_revden,
                nH, nHp, nH2, ne, eqk, ions, neutral, S_eff_H, α_eff_ne_H, E_g, pt, S)
            (; R_cx, R_fr, R_nx) = rates
            dx_Dp = rates.dp / nD_tot
            dx_HD = rates.hd / nD_tot
            dx_D  = rates.d  / nD_tot
        else
            reverse = _scx(ions.lnK_HD - eqk.lnK_Hm, xHD, ne)
            rates = _deuterium_rates(T, d.xD, xDp, xHD, one(nD_tot), reverse,
                nH, nHp, nH2, ne, eqk, ions, neutral, S_eff_H, α_eff_ne_H, E_g, pt, S)
            R_cx = nD_tot * rates.R_cx
            R_fr = nD_tot * rates.R_fr
            R_nx = nD_tot * rates.R_nx
            dx_Dp = rates.dp
            dx_HD = rates.hd
            dx_D  = rates.d
        end
    end

    # Assemble H⁺, H₂, and cancellation-free neutral H rates including exact reciprocal D/HD exchange terms
    dx_Hp = pval(nH_tot) > 1.0e-100 ? (R_Hp_tot - R_cx + R_fr) / nH_tot : (S_eff_H * d.xH - α_eff_ne_H * xHp)
    dx_H2 = pval(nH_tot) > 1.0e-100 ? (2.0 / nH_tot) * (R_H2_Hm + R_H2_H2p + R_H2_3b + R_H2_lw - R_fr - R_nx) : zero(S)
    dx_H  = pval(nH_tot) > 1.0e-100 ? -(R_Hp_tot - R_cx - R_fr + 2.0 * (R_H2_Hm + R_H2_H2p + R_H2_3b + R_H2_lw - R_nx)) / nH_tot :
                                      -(S_eff_H * d.xH - α_eff_ne_H * xHp)

    if h2_sources !== nothing
        h2_sources[] = (;hm=R_H2_Hm,ion=R_H2_H2p,neutral=R_H2_3b_neu,
                        electron=R_H2_e,lw=R_H2_lw,hd=-R_fr-R_nx)
    end
    return (; dx_Hp, dx_H2, dx_H, dx_Hep, dx_Hepp, dx_He, dx_Dp, dx_HD, dx_D,
              nHm, nH2p, nLip,
              Γ_h1, Γ_he1, Γ_he2, Γ_hm = Γ_hm_eff,
              α_1_H, α_1_He1, α_1_He2,
              lnK_Hm1 = eqk.lnK_Hm1_noexp - dlnZ_H_ub - nc_cr * par.α_ub_H^3 * HI_DATA[1][3],
              cr_trip = cr_used)
end

"""
    hd_cooling(T, nH, nH2, nHD, E_ir, b_ir) -> Λ_HD [erg cm⁻³ s⁻¹]

HD ro-vibrational cooling rate (Coppola et al. 2011 `hd_lte` + Wrathmall,
Gusdorf & Flower 2007 `hd_low` for HD–H collisions) with LTE radiation balance
`(1 - E_ir / (a_rad T⁴ b_ir))`.
- Validity range: `10 K ≤ T ≤ 3×10⁴ K`.
"""
function hd_cooling(T, nH, nH2, nHD, E_ir, b_ir)
    S = promote_type(typeof(T), typeof(nHD), typeof(E_ir), Float64)
    return hd_emission(T, nH, nHD) * ir_balance(S, E_ir, A_RAD * T^4 * b_ir)
end

function hd_emission(T, nH, nHD)
    S = promote_type(typeof(T), typeof(nHD), Float64)
    pval(nHD) <= 0.0 && return zero(S)
    l  = hd_lte(T)
    lo = nH * hd_low(T)
    denom = l + lo
    pval(denom) <= 0.0 && return zero(S)
    w_hd = (l * lo) / denom
    return nHD * w_hd
end

"""
Initialize `x_chem[:, k]` of a `SimState` to exact `FreeEnergyEOS.equilibrate` LTE
abundances at `(ρ[k], T[k])` (clean warm-start or exact LTE IC).
"""
function init_x_chem_lte!(x_chem::Matrix{Float64}, rho::Vector{Float64}, T::Vector{Float64},
                          X::Float64, Y::Float64; include_D::Bool = false)
    nz = length(rho)
    ns = size(x_chem, 1)
    # Softmax unknowns require strictly positive fractions; preserve true LTE abundances down to 1e-200 without
    # artificially truncating trace species at 1e-20.  A species that is the whole element (a fully ionized zone:
    # equilibrium neutral fraction < 1e-16, below what the complement 1 - Σx can represent) is stored as exactly 1;
    # capping it at 1 - 1e-15 would put a spurious neutral fraction 1e-15 ≫ the equilibrium value into the state
    # (ionization 1e13 s⁻¹ × n_H0 against a recombination rate that is zero there).
    _pos_open(v) = v > 0.0 ? min(v, 1.0) : 1e-200
    @inbounds for k in 1:nz
        eq = equilibrate(rho[k], T[k]; X, Y, Z = 0.0)
        nH_tot  = rho[k] * X / M_H
        nHe_tot = rho[k] * Y / M_HE
        xHp  = nH_tot  > 0.0 ? _pos_open(eq.nHp / nH_tot)       : 1e-200
        xH2  = nH_tot  > 0.0 ? _pos_open(2.0 * eq.nH2 / nH_tot) : 1e-200
        sH   = xHp + xH2
        if sH > 1.0
            fac = 1.0 / sH
            xHp *= fac; xH2 *= fac
        end
        xHep  = nHe_tot > 0.0 ? _pos_open(eq.nHep / nHe_tot)  : 1e-200
        xHepp = nHe_tot > 0.0 ? _pos_open(eq.nHepp / nHe_tot) : 1e-200
        sHe   = xHep + xHepp
        if sHe > 1.0
            fac = 1.0 / sHe
            xHep *= fac; xHepp *= fac
        end
        x_chem[I_HP, k]   = xHp
        x_chem[I_H2, k]   = xH2
        x_chem[I_HEP, k]  = xHep
        x_chem[I_HEPP, k] = xHepp
        if include_D && ns >= 6
            # Stationary (D, D⁺, HD) from Savin/Gerlich fractionation ratios
            xH_k = max(1.0 - xHp - xH2, 1e-300)
            r_cx = (hd_k50(T[k]) / hd_k51(T[k])) * (xHp / xH_k)
            r_hd = (hd_k54(T[k]) / hd_k55(T[k])) * (0.5 * xH2 / xH_k)
            denom = 1.0 + r_cx + r_hd
            xDp = _pos_open(r_cx / denom)
            xHD = _pos_open(r_hd / denom)
            sD  = xDp + xHD
            if sD > 1.0
                fac = 1.0 / sD
                xDp *= fac; xHD *= fac
            end
            x_chem[I_DP, k] = xDp
            x_chem[I_HD, k] = xHD
        end
    end
    return x_chem
end

export D_OVER_H, LI_OVER_H, CHI_LI_ERG, I_HP, I_H2, I_HEP, I_HEPP, I_DP, I_HD,
       GroupPhotoTable, DEFAULT_PHOTO_MG6, DEFAULT_PHOTO_GREY,
       build_photo_table, get_photo_table,
       Zint_H2p, Z_Li_el, equilibrium_constants, group_sigma_over_hnu, radiation_spectral_T,
       k_coll_ion_H, k_coll_ion_He1, k_coll_ion_He2,
       k1_aazn, k_hm_edetach,
       k_hm_assoc, k_hm_mutneut, k_hm_hp_h2p, k_h2p_radassoc, k_h2p_dr,
       k4_pss, k32_ga08,
       hd_k50, hd_k51, hd_k52, hd_k53, hd_k54, hd_k55, hd_k56, hd_lte, hd_low,
       unpack_species_softmax, species_densities, primordial_rhs, hd_cooling,
       init_x_chem_lte!, _he1_ion_ub_shift

end # module PrimordialNet
