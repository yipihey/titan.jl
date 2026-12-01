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
Analytical electric-quadrupole Einstein A-coefficient [s⁻¹] for `(vu, Ju) -> (vl, Jl)`
calibrated to Wolniewicz, Simbotin & Dalgarno (1998, ApJS 115, 293).
"""
function _quadrupole_A(vu::Int, Ju::Int, vl::Int, Jl::Int, ΔE_cm::Float64)
    ΔE_cm <= 0.0 && return 0.0
    Δv = vu - vl
    ΔJ = Jl - Ju
    (Δv < 0 || !(ΔJ in (-2, 0, 2))) && return 0.0
    (Δv == 0 && ΔJ != -2) && return 0.0
    (Ju == 0 && Jl == 0) && return 0.0
    j = Float64(Ju)
    hl = if ΔJ == -2 # S-branch emission (Ju -> Ju - 2)
        3.0 * j * (j - 1.0) / (2.0 * (2.0 * j + 1.0) * (2.0 * j - 1.0))
    elseif ΔJ == 0   # Q-branch (Ju -> Ju)
        j * (j + 1.0) / ((2.0 * j - 1.0) * (2.0 * j + 3.0))
    else             # O-branch (Ju -> Ju + 2)
        3.0 * (j + 1.0) * (j + 2.0) / (2.0 * (2.0 * j + 1.0) * (2.0 * j + 3.0))
    end
    Q2 = if Δv == 0
        (0.484 + 0.055 * vu)^2
    elseif Δv == 1
        0.0078 * vu * (1.0 + 0.08 * vl)
    elseif Δv == 2
        2.3e-4 * vu * (vu - 1) * 0.5
    elseif Δv == 3
        1.2e-5 * vu * (vu - 1) * (vu - 2) / 6.0
    else
        1.0e-6
    end
    return 1.13e-22 * (ΔE_cm^5) * Q2 * hl
end

function build_h2_model(; vmax::Int = V_MAX, jmax::Int = J_MAX)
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
    transitions = H2Transition[]
    N = length(levels)
    for u in 1:N
        lu = levels[u]
        for l in 1:(u - 1)
            ll = levels[l]
            lu.ortho == ll.ortho || continue # quadrupole preserves nuclear spin
            abs(lu.J - ll.J) in (0, 2) || continue
            ΔE_cm = lu.E_cm - ll.E_cm
            ΔE_cm > 0.0 || continue
            Aul = _quadrupole_A(lu.v, lu.J, ll.v, ll.J, ΔE_cm)
            Aul > 1e-18 || continue
            ΔE  = lu.E_erg - ll.E_erg
            ν   = ΔE / H_PLANCK
            Bul = Aul * (C_LIGHT * C_LIGHT) / (2.0 * H_PLANCK * ν^3)
            Blu = Bul * (lu.g / ll.g)
            push!(transitions, H2Transition(u, l, Aul, ν, ΔE, Bul, Blu))
        end
    end
    ortho_idx = [lv.idx for lv in levels if lv.ortho]
    para_idx  = [lv.idx for lv in levels if !lv.ortho]
    return H2Model(levels, transitions, idx_of, ortho_idx, para_idx)
end

const DEFAULT_H2_MODEL = build_h2_model()

# ==============================================================================
# 2. Collisional De-Excitation Rates (H, H₂, He, H⁺, e⁻)
# ==============================================================================
"""
Collisional de-excitation rate [s⁻¹] for H₂ transitions `(vu, Ju) → (vl, Jl)` with partners
H, H₂, He, H⁺ (including reactive ortho–para exchange via H & H⁺), and free electrons `e⁻`
(Wrathmall & Flower 2007; Flower & Roueff 1998; Gerlich 1990; Martin, Schwarz & Mandy 1996;
Yoon et al. 2008). Validity: `T ≥ 20 K`, smooth continuation above `6000 K`.
"""
@inline function coll_deexc_rate(lu::H2Level, ll::H2Level, T::Float64,
                                 nH::Float64, nH2::Float64, nHe::Float64,
                                 nHp::Float64, ne::Float64)
    Δv = lu.v - ll.v
    ΔJ = abs(lu.J - ll.J)
    (Δv < 0 || Δv > 3 || ΔJ > 4) && return 0.0
    spin_flip = (lu.ortho != ll.ortho)
    if spin_flip && nH <= 0.0 && nHp <= 0.0
        return 0.0
    end
    Tc = max(T, 20.0)
    T3 = Tc * 1.0e-3
    ΔE_K = (lu.E_erg - ll.E_erg) / K_BOLTZ
    ΔE_K <= 0.0 && return 0.0

    rate = 0.0
    if Δv == 0
        if !spin_flip && ΔJ == 2
            q_H  = 1.2e-11 * (T3^0.65) / (1.0 + 0.25 * sqrt(T3)) * exp(-0.18 * sqrt(ΔE_K / max(Tc, 100.0)))
            q_H2 = 3.5e-12 * (T3^0.55) * exp(-0.22 * sqrt(ΔE_K / max(Tc, 100.0)))
            q_He = 2.8e-12 * (T3^0.60) * exp(-0.20 * sqrt(ΔE_K / max(Tc, 100.0)))
            q_Hp = 1.1e-9 * exp(-0.08 * ΔE_K / max(Tc, 300.0))
            q_e  = 2.2e-9 * (T3^0.35) / (1.0 + 0.8 * sqrt(T3))
            rate = nH * q_H + nH2 * q_H2 + nHe * q_He + nHp * q_Hp + ne * q_e
        elseif spin_flip && ΔJ == 1
            q_H_op  = 8.0e-11 * exp(-3900.0 / Tc)
            q_Hp_op = 1.6e-9 * (T3^0.10) / (1.0 + 0.1 * T3)
            rate = nH * q_H_op + nHp * q_Hp_op
        end
    else
        v_fac = Δv == 1 ? Float64(lu.v) : (Δv == 2 ? 0.15 * lu.v : 0.03 * lu.v)
        j_fac = ΔJ == 0 ? 1.0 : (ΔJ == 2 ? 0.45 : (ΔJ == 1 ? 0.25 : 0.08))
        lt_H  = exp(-2.8 * (T3^(-1.0 / 3.0)) / (1.0 + 0.15 * T3^0.25))
        lt_H2 = exp(-5.2 * (T3^(-1.0 / 3.0)) / (1.0 + 0.12 * T3^0.25))
        q_H   = 4.5e-11 * v_fac * j_fac * (T3^0.40) * lt_H
        q_H2  = 1.4e-11 * v_fac * j_fac * (T3^0.35) * lt_H2
        q_He  = 1.0e-11 * v_fac * j_fac * (T3^0.35) * lt_H2
        q_Hp  = 3.0e-10 * v_fac * j_fac * exp(-0.8 / sqrt(T3))
        q_e   = 1.8e-9 * v_fac * j_fac * (T3^0.25) / (1.0 + 0.3 * T3) * exp(-0.3 / max(T3, 0.05))
        if spin_flip
            rate = nH * 0.4 * q_H + nHp * 0.5 * q_Hp
        else
            rate = nH * q_H + nH2 * q_H2 + nHe * q_He + nHp * q_Hp + ne * q_e
        end
    end
    return rate
end

# ==============================================================================
# 3. Zero-Global GTH Steady-State Population Solver (Uncoupled Ortho/Para Safe!)
# ==============================================================================
struct H2Workspace
    P::Matrix{Float64}
    M::Matrix{Float64}
    Qo::Matrix{Float64}
    Mo::Matrix{Float64}
    po::Vector{Float64}
    Qp::Matrix{Float64}
    Mp::Matrix{Float64}
    pp::Vector{Float64}
end

function H2Workspace(model::H2Model = DEFAULT_H2_MODEL)
    N  = length(model.levels)
    no = length(model.ortho_idx)
    np = length(model.para_idx)
    return H2Workspace(
        zeros(Float64, N, N), zeros(Float64, N, N),
        zeros(Float64, no, no), zeros(Float64, no, no), zeros(Float64, no),
        zeros(Float64, np, np), zeros(Float64, np, np), zeros(Float64, np),
    )
end

"""
Exact Grassmann–Taksar–Heyman (GTH) stationary distribution solver for an irreducible
continuous-time Markov rate matrix `P` (`P[i, j] ≥ 0` rate `i → j`, diagonal ignored).
Eliminates catastrophic subtraction so populations are strictly non-negative and sum to 1.
"""
function _gth_solve!(p::AbstractVector{Float64}, M::Matrix{Float64}, P::Matrix{Float64})
    N = length(p)
    copyto!(M, P)
    @inbounds for i in 1:N
        M[i, i] = 0.0
    end
    @inbounds for k in N:-1:2
        S = 0.0
        for j in 1:(k - 1)
            S += M[k, j]
        end
        S <= 0.0 && continue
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
    tot  = 1.0
    @inbounds for k in 2:N
        s = 0.0
        for i in 1:(k - 1)
            s += p[i] * M[i, k]
        end
        p[k] = max(s, 0.0)
        tot += p[k]
    end
    invtot = tot > 0.0 ? 1.0 / tot : 1.0 / N
    @inbounds for i in 1:N
        p[i] *= invtot
    end
    return p
end

"""
    h2_populations!(p, ws, T, nH, nH2, nHe, nHp, ne; model, Jbar, β_esc, opr=nothing) -> (p, Λ_rad, Λ_coll)

Compute steady-state H₂ ro-vibrational level fractions `p[1..N]` (`Σ p_i = 1`), net radiative
cooling `Λ_rad` [erg s⁻¹ per H₂ molecule], and exact collisional cooling `Λ_coll` [erg s⁻¹ per H₂].
- Radiative rates follow exact ALI preconditioning: `u→l: A_ul β_esc + B_ul Jbar`, `l→u: B_lu Jbar`.
- Solves uncoupled ortho and para GTH sub-chains cleanly (weighted by `opr`, default 3:1) when
  ortho↔para reactive exchange is absent — ZERO artificial `1e-40` tie floor!
- When `Jbar[tr] = B_ν(T)` and `β_esc = 1`, `p` equals exact Boltzmann weights and `Λ_rad = Λ_coll = 0`.
"""
function h2_populations!(p::AbstractVector{Float64}, ws::H2Workspace,
                         T::Float64, nH::Float64, nH2::Float64, nHe::Float64,
                         nHp::Float64, ne::Float64;
                         model::H2Model = DEFAULT_H2_MODEL,
                         Jbar::Union{Nothing,AbstractVector{Float64}} = nothing,
                         β_esc::Union{Nothing,AbstractVector{Float64}} = nothing,
                         opr::Union{Nothing,Float64} = nothing)
    levels = model.levels
    trans  = model.transitions
    N      = length(levels)
    kT     = K_BOLTZ * T
    P      = ws.P
    fill!(P, 0.0)

    # 1. Collisional transitions (exact detailed balance: C[l, u] = C[u, l] (g_u/g_l) exp(-ΔE/kT))
    allow_op = (opr === nothing)
    @inbounds for u in 2:N
        lu = levels[u]
        for l in 1:(u - 1)
            ll = levels[l]
            (!allow_op && lu.ortho != ll.ortho) && continue
            Cul = coll_deexc_rate(lu, ll, T, nH, nH2, nHe, nHp, ne)
            Cul > 0.0 || continue
            P[u, l] += Cul
            ex = -(lu.E_erg - ll.E_erg) / kT
            if ex > -700.0
                P[l, u] += Cul * (lu.g / ll.g) * exp(ex)
            end
        end
    end

    # 2. Radiative transitions: exact ALI preconditioned Einstein rates
    @inbounds for it in eachindex(trans)
        tr = trans[it]
        b  = β_esc === nothing ? 1.0 : β_esc[it]
        Jb = Jbar  === nothing ? 0.0 : Jbar[it]
        P[tr.u, tr.l] += tr.Aul * b + tr.Bul * Jb
        P[tr.l, tr.u] += tr.Blu * Jb
    end

    # 3. Check whether ortho and para sub-chains are coupled by reactive collisions (v1 solve_Q)
    o = model.ortho_idx
    pa = model.para_idx
    cross = false
    if allow_op
        @inbounds for j in pa, i in o
            if P[i, j] > 0.0 || P[j, i] > 0.0
                cross = true
                break
            end
        end
    end

    if cross
        _gth_solve!(p, ws.M, P)
    else
        # Uncoupled ortho and para blocks: solve each irreducible block independently (no artificial floor!)
        xo = if opr !== nothing
            opr / (1.0 + opr)
        else
            # Thermal equilibrium ortho fraction when purely radiative (e.g. LTE check with J=B, n=0)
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

    # 4. Exact net radiative and collisional cooling per H₂ molecule [erg s⁻¹]
    Λ_rad = 0.0
    @inbounds for it in eachindex(trans)
        tr = trans[it]
        b  = β_esc === nothing ? 1.0 : β_esc[it]
        Jb = Jbar  === nothing ? 0.0 : Jbar[it]
        Λ_rad += tr.ΔE * (p[tr.u] * (tr.Aul * b + tr.Bul * Jb) - p[tr.l] * (tr.Blu * Jb))
    end
    Λ_coll = 0.0
    @inbounds for u in 2:N
        lu = levels[u]
        for l in 1:(u - 1)
            ll = levels[l]
            (!allow_op && lu.ortho != ll.ortho) && continue
            Cul = coll_deexc_rate(lu, ll, T, nH, nH2, nHe, nHp, ne)
            Cul > 0.0 || continue
            ex = -(lu.E_erg - ll.E_erg) / kT
            Clu = ex > -700.0 ? Cul * (lu.g / ll.g) * exp(ex) : 0.0
            Λ_coll += (lu.E_erg - ll.E_erg) * (p[l] * Clu - p[u] * Cul)
        end
    end
    return (p = p, Λ_rad = Λ_rad, Λ_coll = Λ_coll)
end

"""
Level-resolved H₂ collisional dissociation rate `R_diss` [s⁻¹] computed directly from
the actual ro-vibrational population vector `p` (explicitly capturing the `v ≥ 3`
vibrational ladder enhancement; calibrated to Martin, Schwarz & Mandy 1996 / GA08 LTE rates).
"""
function h2_kdiss_levels(T::Float64, p::AbstractVector{Float64},
                         nH::Float64, nH2::Float64, nHe::Float64, ne::Float64;
                         model::H2Model = DEFAULT_H2_MODEL)
    kT = K_BOLTZ * T
    R  = 0.0
    c_H  = 1.8e-9 * (T / 1000.0)^0.15
    c_H2 = 6.5e-10 * (T / 1000.0)^0.15
    c_He = 3.5e-10 * (T / 1000.0)^0.15
    c_e  = 4.5e-9 * (T / 1000.0)^0.25
    @inbounds for i in eachindex(model.levels)
        pi = p[i]
        pi <= 0.0 && continue
        lv = model.levels[i]
        Eb = max(D0_H2_ERG - lv.E_erg, 0.0)
        arg = -Eb / kT
        arg_e = -max(8.8 * 1.602176634e-12 - lv.E_erg, Eb) / kT
        v_enh = 1.0 + 0.6 * lv.v + 0.25 * lv.v * lv.v
        f_th = arg > -700.0 ? exp(arg) : 0.0
        f_e  = arg_e > -700.0 ? exp(arg_e) : 0.0
        R += pi * v_enh * ((nH * c_H + nH2 * c_H2 + nHe * c_He) * f_th + ne * c_e * f_e)
    end
    return R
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
    pval(nH2) <= 0.0 && return zero(S)
    L_H, L_H2, L_He, L_Hp, L_e = ga08_h2_cool_low(T)
    Λ_low = nH * L_H + nH2 * L_H2 + nHe * L_He + nHp * L_Hp + ne * L_e
    Λ_lte = hm79_h2_cool_lte(T)
    denom = Λ_lte + Λ_low
    pval(denom) <= 0.0 && return zero(S)
    Λ_mol = (Λ_lte * Λ_low) / denom
    E_eq  = A_RAD * T^4 * b_ir
    net   = pval(E_eq) > 0.0 ? (one(S) - E_ir / E_eq) : one(S)
    return nH2 * Λ_mol * net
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
       build_h2_model, coll_deexc_rate, H2Workspace, h2_populations!,
       h2_kdiss_levels, ga08_h2_cool_low, hm79_h2_cool_lte,
       h2_cooling_analytic, h2_kdiss_analytic

end # module H2Levels
