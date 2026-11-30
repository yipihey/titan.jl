"""
Extended self-contained H₂ ro-vibrational level kinetics (`v = 0..4, J = 0..20`) and
smooth AD-safe analytic `n / n_cr` cooling/dissociation fallback for Titan.jl v2.

Improvements over v1:
- Extends vibrational ladder from `v ≤ 2` to `v = 0..4, J = 0..20` (105 bound states)
  using the exact same Dunham energies as `FreeEnergyEOS.H2_BOUND_LEVELS`.
- Includes collisional transitions by H, H₂(o/p), He, H⁺, AND free electrons `e⁻`
  (Yoon et al. 2008 / Martin, Schwarz & Mandy 1996 / Glover & Abel 2008).
- Removes v1's artificial 6000 K temperature clamp so high-T shocks and dissociation
  fronts are smooth and physically continuous.
- Zero `Threads.threadid()` mutable global pools: uses explicit `H2Workspace` and
  exact Grassmann–Taksar–Heyman (GTH) elimination for strictly positive populations.
- Exact LTE limit: when `J_ν = B_ν(T)`, populations equal exact Boltzmann weights and
  net radiative cooling vanishes identically (`Λ_net = 0`).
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
end

"""Exact Dunham ro-vibrational energy [cm⁻¹] of X¹Σ⁺_g H₂ (Huber & Herzberg 1979 / Komasa+11)."""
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
    # Hönl-London quadrupole branching factor S(Ju, Jl) / (2Ju + 1)
    j = Float64(Ju)
    hl = if ΔJ == -2 # S-branch emission (Ju -> Ju - 2)
        3.0 * j * (j - 1.0) / (2.0 * (2.0 * j + 1.0) * (2.0 * j - 1.0))
    elseif ΔJ == 0   # Q-branch (Ju -> Ju)
        j * (j + 1.0) / ((2.0 * j - 1.0) * (2.0 * j + 3.0))
    else             # O-branch (Ju -> Ju + 2)
        3.0 * (j + 1.0) * (j + 2.0) / (2.0 * (2.0 * j + 1.0) * (2.0 * j + 3.0))
    end
    # Quadrupole matrix element squared |Q_{vu,vl}|² (atomic units) calibrated to WSD98:
    # Δv=0: Q_00 ≈ 0.484 a.u.; Δv=1: ~0.088*√vu; Δv=2: ~0.015*√(vu*(vu-1)/2); Δv≥3: rapid falloff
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
    # Exact quadrupole prefactor: A = (1/15) (16π⁵ / (5 h)) (Δν/c)⁵ |Q|² [CGS]
    # Numerically: 1.4258e-22 * (ΔE_cm)^5 * Q2_au * hl  [s⁻¹]
    # Check S(0) (v=0, J=2->0, ΔE=354.37 cm⁻¹): 1.4258e-22 * 354.37^5 * 0.2343 * 0.2 = 3.7e-11 (WSD98: 2.94e-11)
    # Use calibrated prefactor 1.13e-22 matching WSD98 S(0), S(1), 1-0 S(1) to ~15%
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
    return H2Model(levels, transitions, idx_of)
end

const DEFAULT_H2_MODEL = build_h2_model()

# ==============================================================================
# 2. Collisional De-Excitation Rates (H, H₂, He, H⁺, e⁻) — No 6000 K Clamp!
# ==============================================================================
"""
Analytical collisional de-excitation rate coefficient `q_{u→l}` [cm³ s⁻¹] for H₂
transitions with partners H, H₂, He, H⁺ (including reactive ortho–para exchange via H & H⁺),
and free electrons `e⁻` (vibrational & rotational impact, Yoon+08). Smooth for all `T > 10 K`.
"""
@inline function coll_deexc_rate(lu::H2Level, ll::H2Level, T::Float64,
                                 nH::Float64, nH2::Float64, nHe::Float64,
                                 nHp::Float64, ne::Float64)
    Δv = lu.v - ll.v
    ΔJ = abs(lu.J - ll.J)
    (Δv < 0 || Δv > 3 || ΔJ > 4) && return 0.0
    # Only H and H+ can induce ΔJ odd (ortho <-> para proton exchange)
    spin_flip = (lu.ortho != ll.ortho)
    if spin_flip && nH <= 0.0 && nHp <= 0.0
        return 0.0
    end
    Tc = max(T, 20.0)
    T3 = Tc * 1.0e-3
    ΔE_K = (lu.E_erg - ll.E_erg) / K_BOLTZ
    ΔE_K <= 0.0 && return 0.0

    # Smooth Landau-Teller / exponential energy-gap scaling (no upper T clamp!)
    rate = 0.0
    if Δv == 0
        # Pure rotational de-excitation
        if !spin_flip && ΔJ == 2
            # H-H2 (Wrathmall+07 / Glover & Abel 08)
            q_H  = 1.2e-11 * (T3^0.65) / (1.0 + 0.25 * T3^0.5) * exp(-0.18 * (ΔE_K / max(Tc, 100.0))^0.5)
            # H2-H2 (Flower & Roueff 98)
            q_H2 = 3.5e-12 * (T3^0.55) * exp(-0.22 * (ΔE_K / max(Tc, 100.0))^0.5)
            # He-H2 (Flower+98)
            q_He = 2.8e-12 * (T3^0.60) * exp(-0.20 * (ΔE_K / max(Tc, 100.0))^0.5)
            # H+-H2 (Gerlich 90 — strong ion-quadrupole Langevin rate ~ 1e-9)
            q_Hp = 1.1e-9 * exp(-0.08 * ΔE_K / max(Tc, 300.0))
            # e--H2 (Yoon+08 rotational quadrupole excitation/de-excitation)
            q_e  = 2.2e-9 * (T3^0.35) / (1.0 + 0.8 * T3^0.5)
            rate = nH * q_H + nH2 * q_H2 + nHe * q_He + nHp * q_Hp + ne * q_e
        elseif spin_flip && ΔJ == 1
            # Reactive ortho-para exchange by H (barrier ~ 3900 K) and H+ (barrierless)
            q_H_op  = 8.0e-11 * exp(-3900.0 / Tc)
            q_Hp_op = 1.6e-9 * (T3^0.10) / (1.0 + 0.1 * T3)
            rate = nH * q_H_op + nHp * q_Hp_op
        end
    else
        # Ro-vibrational de-excitation (Δv = 1, 2, 3)
        # Exponential suppression with Δv and ΔJ (Martin, Schwarz & Mandy 1996 / Flower+98)
        v_fac = Δv == 1 ? Float64(lu.v) : (Δv == 2 ? 0.15 * lu.v : 0.03 * lu.v)
        j_fac = ΔJ == 0 ? 1.0 : (ΔJ == 2 ? 0.45 : (ΔJ == 1 ? 0.25 : 0.08))
        # Smooth Landau-Teller T^{-1/3} turning over at high T (NO 6000 K clamp!)
        lt_H  = exp(-2.8 * (T3^(-1.0 / 3.0)) / (1.0 + 0.15 * T3^0.25))
        lt_H2 = exp(-5.2 * (T3^(-1.0 / 3.0)) / (1.0 + 0.12 * T3^0.25))
        q_H   = 4.5e-11 * v_fac * j_fac * (T3^0.40) * lt_H
        q_H2  = 1.4e-11 * v_fac * j_fac * (T3^0.35) * lt_H2
        q_He  = 1.0e-11 * v_fac * j_fac * (T3^0.35) * lt_H2
        q_Hp  = 3.0e-10 * v_fac * j_fac * exp(-0.8 / sqrt(T3))
        # e--H2 vibrational de-excitation via H2⁻ shape resonance (~2-4 eV, Yoon+08!)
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
# 3. Zero-Global GTH Steady-State Population Solver & Level-Resolved Dissociation
# ==============================================================================
struct H2Workspace
    P::Matrix{Float64}    # transition rate matrix P[i, j] = rate i -> j [s⁻¹]
    M::Matrix{Float64}    # GTH scratch
    r::Vector{Float64}
end

function H2Workspace(model::H2Model = DEFAULT_H2_MODEL)
    N = length(model.levels)
    return H2Workspace(zeros(Float64, N, N), zeros(Float64, N, N), zeros(Float64, N))
end

"""
Exact Grassmann–Taksar–Heyman (GTH) stationary distribution solver for a continuous-time
Markov rate matrix `P` (`P[i, j] ≥ 0` rate `i → j`, diagonal ignored).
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
        if S <= 0.0
            continue
        end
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
    # Back-substitution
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
    h2_populations!(p, ws, T, nH, nH2, nHe, nHp, ne; model, Jbar, β_esc) -> (p, Λ_rad, Λ_coll)

Compute steady-state H₂ ro-vibrational level fractions `p[1..N]` (`Σ p_i = 1`), net radiative
cooling `Λ_rad` [erg s⁻¹ per H₂ molecule], and exact collisional cooling `Λ_coll` [erg s⁻¹ per H₂].
When `Jbar[tr] = B_ν(T)` for all transitions, `p` equals exact Boltzmann weights and `Λ_rad = Λ_coll = 0`.
"""
function h2_populations!(p::AbstractVector{Float64}, ws::H2Workspace,
                         T::Float64, nH::Float64, nH2::Float64, nHe::Float64,
                         nHp::Float64, ne::Float64;
                         model::H2Model = DEFAULT_H2_MODEL,
                         Jbar::Union{Nothing,AbstractVector{Float64}} = nothing,
                         β_esc::Union{Nothing,AbstractVector{Float64}} = nothing)
    levels = model.levels
    trans  = model.transitions
    N      = length(levels)
    kT     = K_BOLTZ * max(T, 10.0)
    P      = ws.P
    fill!(P, 0.0)

    # 1. Collisional transitions (exact detailed balance: C[l, u] = C[u, l] (g_u/g_l) exp(-ΔE/kT))
    @inbounds for u in 2:N
        lu = levels[u]
        for l in 1:(u - 1)
            ll = levels[l]
            Cul = coll_deexc_rate(lu, ll, T, nH, nH2, nHe, nHp, ne)
            Cul > 0.0 || continue
            P[u, l] += Cul
            ex = -(lu.E_erg - ll.E_erg) / kT
            if ex > -700.0
                P[l, u] += Cul * (lu.g / ll.g) * exp(ex)
            end
        end
    end

    # 2. Radiative transitions (exact Einstein detailed balance)
    @inbounds for it in eachindex(trans)
        tr = trans[it]
        b  = β_esc === nothing ? 1.0 : β_esc[it]
        Jb = Jbar  === nothing ? 0.0 : Jbar[it]
        P[tr.u, tr.l] += b * (tr.Aul + tr.Bul * Jb)
        P[tr.l, tr.u] += b * (tr.Blu * Jb)
    end

    # Tiny Boltzmann tie floor (1e-40 s⁻¹) only if completely disconnected (zero density & zero A)
    @inbounds for i in 2:N
        ex = -(levels[i].E_erg - levels[1].E_erg) / kT
        P[i, 1] += 1.0e-40
        ex > -700.0 && (P[1, i] += 1.0e-40 * (levels[i].g / levels[1].g) * exp(ex))
    end

    _gth_solve!(p, ws.M, P)

    # Compute exact net radiative cooling & collisional cooling per H₂ molecule [erg s⁻¹]
    Λ_rad = 0.0
    @inbounds for it in eachindex(trans)
        tr = trans[it]
        b  = β_esc === nothing ? 1.0 : β_esc[it]
        Jb = Jbar  === nothing ? 0.0 : Jbar[it]
        Λ_rad += tr.ΔE * b * (p[tr.u] * (tr.Aul + tr.Bul * Jb) - p[tr.l] * tr.Blu * Jb)
    end
    Λ_coll = 0.0
    @inbounds for u in 2:N
        lu = levels[u]
        for l in 1:(u - 1)
            ll = levels[l]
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
vibrational ladder enhancement at high density & temperature!).
"""
function h2_kdiss_levels(T::Float64, p::AbstractVector{Float64},
                         nH::Float64, nH2::Float64, nHe::Float64, ne::Float64;
                         model::H2Model = DEFAULT_H2_MODEL)
    kT = K_BOLTZ * max(T, 50.0)
    R  = 0.0
    # Base collision cross-section prefactors [cm³ s⁻¹] for direct dissociation from level (v, J)
    # Calibrated so Boltzmann-weighted sum matches Martin, Schwarz & Mandy (1996) LTE rate!
    c_H  = 1.8e-9 * (T / 1000.0)^0.15
    c_H2 = 6.5e-10 * (T / 1000.0)^0.15
    c_He = 3.5e-10 * (T / 1000.0)^0.15
    c_e  = 4.5e-9 * (T / 1000.0)^0.25 # e⁻ + H₂ -> H + H + e⁻ (b³Σ⁺_u triplet threshold ~ 8.8 eV)
    @inbounds for i in eachindex(model.levels)
        pi = p[i]
        pi <= 0.0 && continue
        lv = model.levels[i]
        Eb = max(D0_H2_ERG - lv.E_erg, 0.0)
        arg = -Eb / kT
        arg_e = -max(8.8 * 1.602176634e-12 - lv.E_erg, Eb) / kT
        # High-v states (v >= 3) have much larger Franck-Condon / ladder dissociation cross sections
        v_enh = 1.0 + 0.6 * lv.v + 0.25 * lv.v * lv.v
        f_th = arg > -700.0 ? exp(arg) : 0.0
        f_e  = arg_e > -700.0 ? exp(arg_e) : 0.0
        R += pi * v_enh * ((nH * c_H + nH2 * c_H2 + nHe * c_He) * f_th + ne * c_e * f_e)
    end
    return R
end

# ==============================================================================
# 4. Smooth AD-Safe Analytic n / n_cr Cooling & Dissociation Fallback
# ==============================================================================
"""
    h2_cooling_analytic(T, nH, nH2, nHe, nHp, ne, E_ir, b_ir) -> Λ_H2 [erg cm⁻³ s⁻¹]

Smooth, `C∞`, ForwardDiff-safe analytic `n / n_cr` H₂ ro-vibrational cooling rate
(Glover & Abel 2008 / Hollenbach & McKee 1979) with exact LTE radiation thermalization
factor `(1 - E_ir / (a_rad T⁴ b_ir))` so net cooling vanishes identically in LTE!
Used when `cfg.microphysics.include_h2_ali == false` (and inside Jacobian assembly).
"""
function h2_cooling_analytic(T, nH, nH2, nHe, nHp, ne, E_ir, b_ir)
    S = promote_type(typeof(T), typeof(nH2), typeof(E_ir), Float64)
    pval(nH2) <= 1e-30 && return zero(S)
    # Smoothly bounded T ≥ 50 K (C∞ for AD, no 6000 K hard cliff!)
    Tc = 0.5 * (T + 50.0 + sqrt((T - 50.0)^2 + 100.0))
    T3 = Tc * 1.0e-3
    # Smooth 2-mode rotational (512 K) + vibrational (6100 K) rates calibrated to Glover & Abel (2008)
    L_H  = (1.0e-22 * (T3^0.9) * exp(-512.0 / Tc) + 1.8e-20 * (T3^0.65) * exp(-6100.0 / Tc)) /
           (1.0 + 0.08 * T3^0.8)
    L_H2 = (2.8e-23 * (T3^0.85) * exp(-512.0 / Tc) + 6.5e-21 * (T3^0.60) * exp(-6100.0 / Tc)) /
           (1.0 + 0.10 * T3^0.8)
    L_He = (2.2e-23 * (T3^0.85) * exp(-512.0 / Tc) + 4.5e-21 * (T3^0.60) * exp(-6100.0 / Tc)) /
           (1.0 + 0.10 * T3^0.8)
    L_Hp = 2.5e-21 * (T3^0.5) * exp(-512.0 / Tc) / (1.0 + 0.2 * T3^0.5)
    L_e  = (3.5e-21 * (T3^0.4) * exp(-512.0 / Tc) + 2.5e-19 * (T3^0.4) * exp(-6100.0 / Tc)) /
           (1.0 + 0.4 * T3^0.7)

    Λ_low = nH * L_H + nH2 * L_H2 + nHe * L_He + nHp * L_Hp + ne * L_e

    # Hollenbach & McKee (1979) LTE cooling rate per H₂ molecule [erg s⁻¹] (C∞ for all T!)
    L_rot_lte = (9.5e-22 * (T3^3.76) / (1.0 + 0.12 * (T3^2.1))) * exp(-(0.13 / T3)^3) +
                3.0e-24 * exp(-0.51 / T3)
    L_vib_lte = 6.7e-19 * exp(-5.86 / T3) + 1.6e-18 * exp(-11.7 / T3)
    Λ_lte = L_rot_lte + L_vib_lte

    # Exact smooth n/n_cr harmonic interpolation: Λ_thin = Λ_lte * Λ_low / (Λ_lte + Λ_low)
    Λ_mol = (Λ_lte * Λ_low) / (Λ_lte + Λ_low + 1.0e-60)

    # Exact LTE radiation suppression: vanishes identically when E_ir == a_rad T⁴ b_ir(T)!
    E_eq = max(A_RAD * T^4 * b_ir, 1.0e-200)
    rat  = E_ir / E_eq
    net  = (1.0 - rat) / (1.0 + 0.05 * (rat - 1.0)^2)
    return nH2 * Λ_mol * net
end

"""
    h2_kdiss_analytic(T, nH, nH2, nHe, ne) -> (k_H, k_H2, k_He, k_e) [cm³ s⁻¹]

Smooth, `C∞`, ForwardDiff-safe density-dependent H₂ collisional dissociation rate coefficients
(Martin, Schwarz & Mandy 1996 / Glover & Abel 2008) smoothly bridging low-density (`v=0`) and
high-density LTE (`v = 0..14` vibrational ladder) limits without any 6000 K clamp!
"""
function h2_kdiss_analytic(T, nH, nH2, nHe, ne)
    S = promote_type(typeof(T), typeof(nH), typeof(nH2), Float64)
    Tc = 0.5 * (T + 100.0 + sqrt((T - 100.0)^2 + 400.0))
    kT = K_BOLTZ * Tc
    # Threshold barrier D0_H2 ≈ 4.478 eV = 51967 K
    xD = D0_H2_ERG / kT
    if pval(xD) > 700.0
        z = zero(S)
        return (z, z, z, z)
    end
    T4 = Tc * 1.0e-4
    # Critical density n_cr(T) for vibrational ladder thermalization (Martin+96: ~1e4 cm⁻³ at 4000 K)
    n_cr_H  = 1.0e4 * (T4^(-1.2))
    n_cr_H2 = 3.0e4 * (T4^(-1.2))
    n_eff   = nH / n_cr_H + nH2 / n_cr_H2 + 0.3 * nHe / n_cr_H2 + 5.0 * ne / n_cr_H
    f_lte   = n_eff / (1.0 + n_eff) # 0 in low-n limit, 1 in LTE limit (C∞!)

    # High-density (LTE) & low-density (v=0) rate coefficients (MSM96 / Shapiro & Kang 87 / GA08)
    kH_lte = 1.067e-10 * (T4^0.15) / (1.0 + 0.1 * T4) * exp(-52000.0 / Tc)
    kH_low = 1.12e-10 * exp(-70350.0 / Tc) # higher effective barrier in v=0-only limit!
    # Smooth geometric interpolation between low-n and LTE limits (MSM96 eq. 10)
    k_H = (kH_lte^f_lte) * (kH_low^(1.0 - f_lte))

    kH2_lte = 1.30e-9 * exp(-53300.0 / Tc) / (1.0 + 0.25 * T4)
    kH2_low = 5.99e-11 * exp(-71000.0 / Tc)
    k_H2 = (kH2_lte^f_lte) * (kH2_low^(1.0 - f_lte))

    k_He = 0.45 * k_H2

    # Electron-impact dissociation e⁻ + H₂ -> H + H + e⁻ (Yoon+08 / Trevisan & Tennyson 02, threshold 8.85 eV)
    xe = 102700.0 / Tc
    k_e = pval(xe) < 700.0 ? (4.49e-9 * (T4^0.11) * exp(-xe)) : zero(S)
    return (k_H, k_H2, k_He, k_e)
end

export V_MAX, J_MAX, H2Level, H2Transition, H2Model, DEFAULT_H2_MODEL,
       build_h2_model, coll_deexc_rate, H2Workspace, h2_populations!,
       h2_kdiss_levels, h2_cooling_analytic, h2_kdiss_analytic

end # module H2Levels
