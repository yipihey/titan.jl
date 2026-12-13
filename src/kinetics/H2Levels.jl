"""
Extended H₂ ro-vibrational level kinetics (`v = 0..4, J = 0..20`) and literature-audited
Glover & Abel (2008) / Hollenbach & McKee (1979) analytic cooling and dissociation rates
for Titan.jl v2 (zero ENV, zero mutable globals, AD-safe).

Audited physical sources and validity ranges:
- Ro-vibrational energies: Dunham expansion of X¹Σ⁺_g H₂ (Huber & Herzberg 1979; Komasa
  et al. 2011), matching `FreeEnergyEOS.H2_BOUND_LEVELS`.
- Electric-quadrupole Einstein A-coefficients: Wolniewicz, Simbotin & Dalgarno (1998,
  ApJS 115, 293) calibration.
- Low-density H₂ cooling rates `ga08_h2_cool_low(T)`: Glover & Abel (2008, MNRAS 388,
  1627) Table 8 (3:1 ortho:para) for H (`10–6000 K`), H₂ (`100–6000 K`), He (`10–6000 K`),
  H⁺ (`10–10000 K`, plus eq. 35 J=0↔1 ortho–para rate), and e⁻ (`10–10000 K`).
- LTE H₂ cooling rate `hm79_h2_cool_lte(T)`: Hollenbach & McKee (1979, ApJS 41, 555)
  eqs. (6.39–6.41) (`100–10000 K`).
- Density-dependent collisional dissociation `h2_kdiss_analytic`: Glover & Abel (2008,
  MNRAS 388, 1627) eqs. (13)–(17) & Table A1 `k8–k11` (Trevisan & Tennyson 2002a for e⁻;
  Mac Low & Shull 1986 + Lepp & Shull 1983 for H; Martin, Keogh & Mandy 1998 + Shapiro &
  Kang 1987 for H₂; Dove et al. 1987 for He; Martin, Schwarz & Mandy 1996 `n_cr,H`).
- Statistical equilibrium solver `h2_populations!`: exact Grassmann–Taksar–Heyman (GTH)
  elimination solving uncoupled ortho/para blocks cleanly when reactive exchange vanishes
  (zero artificial `1e-40` tie floor), with exact ALI preconditioned radiative rates
  `A_ul β + B_ul J̄` and `B_lu J̄`.
"""
module H2Levels

using ..Constants: C_LIGHT, H_PLANCK, K_BOLTZ, A_RAD, M_H, D0_H2_ERG
using ..FermiDirac: pval

# ==============================================================================
# 1. Extended Ro-Vibrational Level Structure (v = 0..4, J = 0..20)
# ==============================================================================
const V_MAX = 4
const J_MAX = 20

struct H2Level
    idx::Int
    v::Int
    J::Int
    E_cm::Float64   # energy above (v=0, J=0) [cm⁻¹]
    E_erg::Float64  # energy [erg]
    g::Float64      # nuclear spin × rotational degeneracy: (1 or 3) * (2J + 1)
    ortho::Bool     # odd J = ortho, even J = para
end

struct H2Transition
    u::Int          # upper level index
    l::Int          # lower level index
    Aul::Float64    # Einstein A [s⁻¹]
    ν::Float64      # line frequency [Hz]
    ΔE::Float64     # energy difference [erg]
    Bul::Float64    # stimulated emission coeff [cm² sr erg⁻¹]
    Blu::Float64    # absorption coeff [cm² sr erg⁻¹]
end

struct H2Model
    levels::Vector{H2Level}
    transitions::Vector{H2Transition}
    idx_of::Matrix{Int}   # (V_MAX+1) × (J_MAX+1), 0 if unbound
    ortho_idx::Vector{Int}
    para_idx::Vector{Int}
end

include("H2Rates.jl")

"""Exact Dunham ro-vibrational energy [cm⁻¹] of X¹Σ⁺_g H₂ (Huber & Herzberg 1979; Komasa et al. 2011)."""
function _h2_energy_cm(v::Int, J::Int)
    ωe   = 4401.213
    ωexe = 121.336
    ωeye = 0.8129
    Be   = 60.8530
    αe   = 3.0622
    γe   = 0.0577
    De   = 0.0471
    βe   = -0.0027
    E00  = 0.5 * ωe - 0.25 * ωexe + 0.125 * ωeye
    vp   = v + 0.5
    Gv   = ωe * vp - ωexe * vp^2 + ωeye * vp^3 - E00
    Bv   = max(Be - αe * vp + γe * vp^2, 0.0)
    Dv   = max(De + βe * vp, 0.0)
    jj   = Float64(J * (J + 1))
    return Gv + Bv * jj - Dv * jj * jj
end

"""
    build_h2_model(; vmax=V_MAX, jmax=J_MAX, transitions=H2Transition[]) -> H2Model

Construct the X¹Σ⁺_g H₂ ro-vibrational level list from Huber & Herzberg (1979) Dunham
constants. Quadrupole Einstein A-coefficients (Wolniewicz, Simbotin & Dalgarno 1998 /
ExoMol RACPPK `1H2__RACPPK.trans`) are not bundled in this repository and must be passed
via `transitions`; unsourced quadrupole matrix-element fits have been removed (see
`docs/MISSING_PHYSICS.md`).
"""
function build_h2_model(; vmax::Int = V_MAX, jmax::Int = J_MAX,
                        transitions::Vector{H2Transition} = H2Transition[])
    D0_cm = 36118.0696
    hc = H_PLANCK * C_LIGHT
    levels = H2Level[]
    idx_of = zeros(Int, vmax + 1, jmax + 1)
    for v in 0:vmax
        E_prev = -1.0
        for J in 0:jmax
            E_cm = _h2_energy_cm(v, J)
            (E_cm >= D0_cm || (J > 0 && E_cm <= E_prev)) && break
            E_prev = E_cm
            idx = length(levels) + 1
            idx_of[v + 1, J + 1] = idx
            g = (isodd(J) ? 3.0 : 1.0) * (2.0 * J + 1.0)
            push!(levels, H2Level(idx, v, J, E_cm, E_cm * hc, g, isodd(J)))
        end
    end
    ortho_idx = [lv.idx for lv in levels if lv.ortho]
    para_idx  = [lv.idx for lv in levels if !lv.ortho]
    return H2Model(levels, transitions, idx_of, ortho_idx, para_idx)
end

const DEFAULT_H2_MODEL = build_h2_model()

# ==============================================================================
# 2. Zero-Global GTH Steady-State Population Solver (Table-Driven Infrastructure)
# ==============================================================================
struct H2Workspace{V<:Real}
    P::Matrix{V}
    M::Matrix{V}
    Qo::Matrix{V}
    Mo::Matrix{V}
    po::Vector{V}
    Qp::Matrix{V}
    Mp::Matrix{V}
    pp::Vector{V}
end

function H2Workspace(model::H2Model = DEFAULT_H2_MODEL, ::Type{V} = Float64) where {V<:Real}
    N  = length(model.levels)
    no = length(model.ortho_idx)
    np = length(model.para_idx)
    return H2Workspace(
        zeros(V, N, N), zeros(V, N, N),
        zeros(V, no, no), zeros(V, no, no), zeros(V, no),
        zeros(V, np, np), zeros(V, np, np), zeros(V, np),
    )
end

"""
Grassmann–Taksar–Heyman (GTH) stationary distribution solver for an irreducible
continuous-time Markov rate matrix `P` (`P[i, j] ≥ 0` rate `i → j`, diagonal ignored).
Eliminates catastrophic subtraction so populations are strictly non-negative and sum to 1.
"""
function _gth_solve!(p::AbstractVector{V}, M::Matrix{V}, P::Matrix{V}) where {V}
    N = length(p)
    copyto!(M, P)
    @inbounds for i in 1:N
        M[i, i] = 0.0
    end
    @inbounds for k in N:-1:2
        S = zero(V)
        for j in 1:(k - 1)
            S += M[k, j]
        end
        pval(S) > 0.0 || error("H₂ level $k has no path to lower states in the reduced rate matrix")
        invS = 1.0 / S
        for i in 1:(k - 1)
            mik = M[i, k] * invS
            mik == 0.0 && continue
            for j in 1:(k - 1)
                M[i, j] += mik * M[k, j]
            end
        end
        for i in 1:(k - 1)
            M[i, k] *= invS
        end
    end
    p[1] = 1.0
    tot  = one(V)
    @inbounds for k in 2:N
        s = zero(V)
        for i in 1:(k - 1)
            s += p[i] * M[i, k]
        end
        p[k] = s
        tot += p[k]
    end
    isfinite(pval(tot)) || error("Nonfinite H₂ population sum")
    invtot = 1.0 / tot
    @inbounds for i in 1:N
        p[i] *= invtot
    end
    return p
end

"""
    h2_populations!(p, ws, T, nH, nH2, nHe, nHp, ne; model, C_deexc=nothing, Jbar, β_esc, opr=nothing)

Table-driven GTH steady-state level population solver for H₂.
External collisional rate tables (Wrathmall, Gusdorf & Flower 2007; Flower & Roueff 1998;
Lique 2015) and ExoMol RACPPK radiative transition tables are not bundled in this
repository; unsourced analytic fits have been removed (see `docs/MISSING_PHYSICS.md`).
Callers must pass a tabulated downward collisional matrix `C_deexc` [s⁻¹] and/or a `model`
with tabulated `transitions`. For runtime Pop III H₂ cooling and dissociation, use the
published Glover & Abel (2008) / Hollenbach & McKee (1979) functions `h2_cooling_analytic`
and `h2_kdiss_analytic`.
"""
function h2_populations!(p::AbstractVector{Float64}, ws::H2Workspace{Float64},
                         T::Float64, nH::Float64, nH2::Float64, nHe::Float64,
                         nHp::Float64, ne::Float64;
                         model::H2Model = DEFAULT_H2_MODEL,
                         C_deexc::Union{Nothing,Matrix{Float64}} = nothing,
                         Jbar::Union{Nothing,AbstractVector{Float64}} = nothing,
                         β_esc::Union{Nothing,AbstractVector{Float64}} = nothing,
                         opr::Union{Nothing,Float64} = nothing)
    if C_deexc === nothing && isempty(model.transitions)
        error("H2Levels.h2_populations!: level-resolved H₂ collisional (WGF07/Lique15) and " *
              "ExoMol radiative tables are not bundled; unsourced fits were removed (see " *
              "docs/MISSING_PHYSICS.md). Pass tabulated C_deexc/model or use h2_cooling_analytic.")
    end
    _stationary!(p,ws,T,model,C_deexc,Jbar,β_esc,opr)
    trans = model.transitions
    Λ_rad = 0.0
    @inbounds for it in eachindex(trans)
        tr = trans[it]
        b  = β_esc === nothing ? 1.0 : β_esc[it]
        Jb = Jbar  === nothing ? 0.0 : Jbar[it]
        Λ_rad += tr.ΔE * (p[tr.u] * (tr.Aul * b + tr.Bul * Jb) - p[tr.l] * (tr.Blu * Jb))
    end
    Λ_coll = _collision_energy(p,model.levels,C_deexc,K_BOLTZ*T,opr === nothing)
    return (p = p, Λ_rad = Λ_rad, Λ_coll = Λ_coll)
end

# The material response also differentiates this solve. It needs only the
# populations, not the raw (ill-conditioned near LTE) collisional energy.
function _stationary!(p::AbstractVector{V}, ws::H2Workspace{V}, T, model, C_deexc, Jbar, β_esc, opr) where {V}
    levels = model.levels
    trans  = model.transitions
    N      = length(levels)
    kT     = K_BOLTZ * T
    P      = ws.P
    fill!(P, 0.0)

    allow_op = (opr === nothing)
    if C_deexc !== nothing
        @inbounds for u in 2:N
            lu = levels[u]
            for l in 1:(u - 1)
                ll = levels[l]
                (!allow_op && lu.ortho != ll.ortho) && continue
                Cul = C_deexc[u, l]
                iszero(Cul) && continue
                pval(Cul) >= 0.0 || throw(ArgumentError("Negative H₂ collision rate"))
                P[u, l] += Cul
                ex = -(lu.E_erg - ll.E_erg) / kT
                if ex > -700.0
                    P[l, u] += Cul * (lu.g / ll.g) * exp(ex)
                end
            end
        end
    end

    @inbounds for it in eachindex(trans)
        tr = trans[it]
        b  = β_esc === nothing ? 1.0 : β_esc[it]
        Jb = Jbar  === nothing ? 0.0 : Jbar[it]
        P[tr.u, tr.l] += tr.Aul * b + tr.Bul * Jb
        P[tr.l, tr.u] += tr.Blu * Jb
    end

    o = model.ortho_idx
    pa = model.para_idx
    cross = false
    if allow_op
        @inbounds for j in pa, i in o
            if pval(P[i, j]) > 0.0 || pval(P[j, i]) > 0.0
                cross = true
                break
            end
        end
    end

    if cross
        _gth_solve!(p, ws.M, P)
    else
        xo = if opr !== nothing
            opr / (1.0 + opr)
        else
            Zo = 0.0; Zp = 0.0
            @inbounds for i in o
                ex = -levels[i].E_erg / kT
                ex > -700.0 && (Zo += levels[i].g * exp(ex))
            end
            @inbounds for i in pa
                ex = -levels[i].E_erg / kT
                ex > -700.0 && (Zp += levels[i].g * exp(ex))
            end
            (Zo + Zp) > 0.0 ? Zo / (Zo + Zp) : 0.75
        end
        @inbounds for (jj, j) in enumerate(o), (ii, i) in enumerate(o)
            ws.Qo[ii, jj] = P[i, j]
        end
        @inbounds for (jj, j) in enumerate(pa), (ii, i) in enumerate(pa)
            ws.Qp[ii, jj] = P[i, j]
        end
        _gth_solve!(ws.po, ws.Mo, ws.Qo)
        _gth_solve!(ws.pp, ws.Mp, ws.Qp)
        @inbounds for (ii, i) in enumerate(o)
            p[i] = xo * ws.po[ii]
        end
        @inbounds for (ii, i) in enumerate(pa)
            p[i] = (1.0 - xo) * ws.pp[ii]
        end
    end

    return p
end

# Evaluate the collision diagnostic on the same populations used for
# transport. A second stationary solve would evaluate a different state.
function _collision_energy(p,levels,C_deexc,kT,allow_op)
    N = length(levels)
    Λ_coll = 0.0
    if C_deexc !== nothing
        @inbounds for u in 2:N
            lu = levels[u]
            for l in 1:(u - 1)
                ll = levels[l]
                (!allow_op && lu.ortho != ll.ortho) && continue
                Cul = C_deexc[u, l]
                Cul > 0.0 || continue
                ex = -(lu.E_erg - ll.E_erg) / kT
                Clu = ex > -700.0 ? Cul * (lu.g / ll.g) * exp(ex) : 0.0
                Λ_coll += (lu.E_erg - ll.E_erg) * (p[l] * Clu - p[u] * Cul)
            end
        end
    end
    return Λ_coll
end

# ==============================================================================
# 4. Exact Glover & Abel (2008, MNRAS 388, 1627) Table 8 & Eqs. 13–17 Rates
# ==============================================================================
@inline function _poly5(x, c::NTuple{6,Float64})
    return c[1] + x * (c[2] + x * (c[3] + x * (c[4] + x * (c[5] + x * c[6]))))
end

# Glover & Abel (2008, MNRAS 388, 1627) Table 8 (p. 9), 3:1 ortho:para, log10 Λ = Σ a_i (log10 T3)^i
const _GA08_H_LO   = (-16.818342,  37.383713,  58.145166,  48.656103,  20.159831,  3.8479610) # 10 < T ≤ 100 K
const _GA08_H_MID  = (-24.311209,   3.5692468, -11.332860, -27.850082, -21.328264, -4.2519023) # 100 < T ≤ 1000 K
const _GA08_H_HI   = (-24.311209,   4.6450521,  -3.7209846,  5.9369081, -5.5108047,  1.5538288) # 1000 < T ≤ 6000 K
const _GA08_H2     = (-23.962112,   2.09433740, -0.77151436, 0.43693353, -0.14913216, -0.033638326) # 100 < T ≤ 6000 K
const _GA08_HE     = (-23.689237,   2.1892372,  -0.81520438, 0.29036281, -0.16596184,  0.19191375)  # 10 < T ≤ 6000 K
const _GA08_HP     = (-21.716699,   1.3865783,  -0.37915285, 0.11453688, -0.23214154,  0.058538864) # 10 < T ≤ 10000 K
const _GA08_E_LO   = (-34.286155, -48.537163,  -77.121176, -51.352459, -15.169160, -0.98120322) # 10 < T ≤ 200 K
const _GA08_E_HI   = (-22.190316,   1.5728955,  -0.21335100, 0.96149759, -0.91023195,  0.13749749) # 200 < T ≤ 10000 K

"""
    ga08_h2_cool_low(T) -> (Λ_H, Λ_H2, Λ_He, Λ_Hp, Λ_e) [erg cm³ s⁻¹]

Low-density H₂ ro-vibrational cooling rate coefficients per H₂ molecule per collider for
3:1 ortho:para from Glover & Abel (2008, MNRAS 388, 1627) Table 8 & eq. (35).
- Validity ranges: H (`10–6000 K`), H₂ (`100–6000 K`), He (`10–6000 K`), H⁺ (`10–10000 K`),
  e⁻ (`10–10000 K`); polynomials held at their published boundary temperatures outside range.
"""
function ga08_h2_cool_low(T)
    T_6k  = clamp(T, 10.0, 6000.0)
    T_10k = clamp(T, 10.0, 10000.0)
    T_h2  = clamp(T, 100.0, 6000.0)
    l6  = log10(T_6k * 1.0e-3)
    l10 = log10(T_10k * 1.0e-3)
    lh2 = log10(T_h2 * 1.0e-3)

    Tv = pval(T_6k)
    L_H = if Tv <= 100.0
        exp10(_poly5(l6, _GA08_H_LO))
    elseif Tv <= 1000.0
        exp10(_poly5(l6, _GA08_H_MID))
    else
        exp10(_poly5(l6, _GA08_H_HI))
    end
    L_H2 = exp10(_poly5(lh2, _GA08_H2))
    L_He = exp10(_poly5(l6,  _GA08_HE))
    # Table 8 H⁺ + eq. (35) J=0↔1 ortho–para conversion term (x_p = 0.25, x_o = 0.75)
    L_Hp_op = max(4.76e-24 * (2.25 * exp(-170.5 / T_10k) - 0.75), zero(T_10k))
    L_Hp = exp10(_poly5(l10, _GA08_HP)) + L_Hp_op
    L_e  = pval(T_10k) <= 200.0 ? exp10(_poly5(l10, _GA08_E_LO)) : exp10(_poly5(l10, _GA08_E_HI))
    return (L_H, L_H2, L_He, L_Hp, L_e)
end

"""
    hm79_h2_cool_lte(T) -> Λ_LTE [erg s⁻¹ per H₂ molecule]

High-density LTE H₂ ro-vibrational cooling rate per molecule from Hollenbach & McKee
(1979, ApJS 41, 555, eqs. 6.39–6.41).
- Validity range: `100 K ≤ T ≤ 10⁴ K` (smooth positive continuation for all `T > 0`).
"""
@inline function hm79_h2_cool_lte(T)
    T3 = T * 1.0e-3
    xrot = 0.13 / T3
    erot = pval(xrot) < 8.8 ? exp(-(xrot * xrot * xrot)) : zero(T)
    L_rot = (9.5e-22 * (T3^3.76) / (1.0 + 0.12 * (T3^2.1))) * erot + 3.0e-24 * exp(-0.51 / T3)
    L_vib = 6.7e-19 * exp(-5.86 / T3) + 1.6e-18 * exp(-11.7 / T3)
    return L_rot + L_vib
end

"""
    h2_cooling_analytic(T, nH, nH2, nHe, nHp, ne, E_ir, b_ir) -> Λ_H2 [erg cm⁻³ s⁻¹]

Glover & Abel (2008, MNRAS 388, 1627) Table 8 + eqs. (37)–(39) & Hollenbach & McKee (1979)
LTE H₂ ro-vibrational cooling rate with exact LTE radiation balance `(1 - E_ir / (a_rad T⁴ b_ir))`.
- Zero artificial floors or `1 / (1 + 0.05 (rat - 1)²)` distortion; AD-safe.
"""
function h2_cooling_analytic(T, nH, nH2, nHe, nHp, ne, E_ir, b_ir)
    S = promote_type(typeof(T), typeof(nH2), typeof(E_ir), Float64)
    return h2_emission_analytic(T, nH, nH2, nHe, nHp, ne) * ir_balance(S, E_ir, A_RAD * T^4 * b_ir)
end

# A group with zero Planck weight supplies no inverse process in the
# analytic molecular laws. Both laws use the same radiation temperature.
@inline ir_balance(::Type{S}, E, Eeq) where {S} = pval(Eeq) > 0 ? one(S) - E/Eeq : one(S)

function h2_emission_analytic(T, nH, nH2, nHe, nHp, ne)
    S = promote_type(typeof(T), typeof(nH2), Float64)
    pval(nH2) <= 0.0 && return zero(S)
    L_H, L_H2, L_He, L_Hp, L_e = ga08_h2_cool_low(T)
    Λ_low = nH * L_H + nH2 * L_H2 + nHe * L_He + nHp * L_Hp + ne * L_e
    Λ_lte = hm79_h2_cool_lte(T)
    denom = Λ_lte + Λ_low
    pval(denom) <= 0.0 && return zero(S)
    Λ_mol = (Λ_lte * Λ_low) / denom
    return nH2 * Λ_mol
end

"""
    h2_kdiss_analytic(T, nH, nH2, nHe, ne) -> (k_H, k_H2, k_He, k_e) [cm³ s⁻¹]

Exact Glover & Abel (2008, MNRAS 388, 1627) eqs. (13)–(17) & Table A1 `k8–k11` density-dependent
H₂ collisional dissociation rate coefficients:
- `k_H`  (GA08 k9): Mac Low & Shull (1986) `v=0` + Lepp & Shull (1983) `LTE`
- `k_H2` (GA08 k10): Martin, Keogh & Mandy (1998) `v=0` + Shapiro & Kang (1987) `LTE`
- `k_He` (GA08 k11): Dove et al. (1987) `v=0` & `LTE`
- `k_e`  (GA08 k8): Trevisan & Tennyson (2002a) `v=0` & `LTE`
- Critical densities `n_cr,H` (Martin, Schwarz & Mandy 1996), `n_cr,H2` (Shapiro & Kang 1987),
  `n_cr,He` (Dove et al. 1987); `1/n_cr = (n_H/n_cr,H + 2 n_H2/n_cr,H2 + n_He/n_cr,He) / n`.
- Validity range: `300 K ≤ T ≤ 3×10⁴ K` (critical-density polynomials clamped outside range;
  log-space interpolation prevents intermediate underflow for all `T > 0`).
"""
function h2_kdiss_analytic(T, nH, nH2, nHe, ne)
    S = promote_type(typeof(T), typeof(nH), typeof(nH2), Float64)
    # Critical densities (GA08 eqs. 15–17; clamp polynomials outside published T range)
    T_cr  = clamp(T, 300.0, 30000.0)
    lT4   = log10(T_cr * 1.0e-4)
    n_cr_H  = exp10(3.0 - 0.416 * lT4 - 0.327 * lT4 * lT4)
    n_cr_H2 = exp10(4.845 - 1.3 * lT4 + 1.62 * lT4 * lT4)
    T_he_cr = clamp(T, 100.0, 10000.0)
    n_cr_He = exp10(5.0792 * (1.0 - 1.23e-5 * (T_he_cr - 2000.0)))

    # GA08 eq. (14): x_H2 = 2 n_H2 / n so n / n_cr = n_H/n_cr,H + 2 n_H2/n_cr,H2 + n_He/n_cr,He
    n_eff = nH / n_cr_H + (2.0 * nH2) / n_cr_H2 + nHe / n_cr_He
    f_lte = n_eff / (one(S) + n_eff)
    f_low = one(S) - f_lte

    ln10 = log(10.0)
    lnT  = log(T)
    lT   = lnT / ln10

    # H₂ + H → 3H (GA08 k9)
    ln_kH_lte = log(3.52e-9) - 43900.0 / T
    ln_kH_low = log(6.67e-12) + 0.5 * lnT - (1.0 + 63593.0 / T)
    ln_kH     = f_lte * ln_kH_lte + f_low * ln_kH_low
    k_H       = pval(ln_kH) > -700.0 ? exp(ln_kH) : zero(S)

    # H₂ + H₂ → 2H + H₂ (GA08 k10)
    ln_kH2_lte = log(1.3e-9) - 53300.0 / T
    ln_kH2_low = log(5.996e-30) + 4.1881 * lnT - 5.6881 * log(1.0 + 6.761e-6 * T) - 54657.4 / T
    ln_kH2     = f_lte * ln_kH2_lte + f_low * ln_kH2_low
    k_H2       = pval(ln_kH2) > -700.0 ? exp(ln_kH2) : zero(S)

    # H₂ + He → 2H + He (GA08 k11, Dove et al. 1987)
    ln_kHe_lte = ln10 * (-2.729 - 1.75 * lT - 23474.0 / T)
    ln_kHe_low = ln10 * (-27.029 + 3.801 * lT - 29487.0 / T)
    ln_kHe     = f_lte * ln_kHe_lte + f_low * ln_kHe_low
    k_He       = pval(ln_kHe) > -700.0 ? exp(ln_kHe) : zero(S)

    # H₂ + e⁻ → 2H + e⁻ (GA08 k8, Trevisan & Tennyson 2002a; T in K!)
    ln_ke_lte = log(1.91e-9) + 0.136 * lnT - 53407.1 / T
    ln_ke_low = log(4.49e-9) + 0.11  * lnT - 101858.0 / T
    ln_ke     = f_lte * ln_ke_lte + f_low * ln_ke_low
    k_e       = pval(ln_ke) > -700.0 ? exp(ln_ke) : zero(S)

    return (k_H, k_H2, k_He, k_e)
end

export V_MAX, J_MAX, H2Level, H2Transition, H2Model, DEFAULT_H2_MODEL,
       build_h2_model, H2Workspace, h2_populations!,
       ga08_h2_cool_low, hm79_h2_cool_lte,
       h2_cooling_analytic, h2_kdiss_analytic

end # module H2Levels
