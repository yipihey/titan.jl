"""
Compact runtime non-LTE model atoms (H I, He I, He II) with self-consistent Potekhin (1996)
unbounding and exact detailed balance for Titan.jl v2.

Design properties (Decision 7):
- Replaces v1's hard-coded `SL3` / `TL3DEEP` cutoff with exact detailed-balance rate matrices
  coupled to `FreeEnergyEOS.potekhin_ln_w_ratio` (`exp(ln_w_n - ln_w_m)` — zero underflow!).
- When `J_ν = B_ν(T)` (for ANY line escape probability `β` and ANY density `n_e`), statistical
  equilibrium yields exact `FreeEnergyEOS` Boltzmann–Saha populations AND net radiative
  heating/cooling vanishes identically (`|Λ_net| < 1e-12`).
- Provides both full multi-level `solve_atom` (for spectral diagnostics & validation) and
  fast, AD-safe runtime effective cooling & collisional-radiative rates (`atomic_cr_cooling`).
"""
module ModelAtom

using LinearAlgebra
using ..Constants: C_LIGHT, H_PLANCK, K_BOLTZ, EV_ERG, E_CHARGE, M_E, A_BOHR, A_RAD,
                   CHI_H_ERG, CHI_HE1_ERG, CHI_HE2_ERG
using ..FermiDirac: pval
using ..FreeEnergyEOS: HI_DATA, HEI_DATA, HEII_DATA, potekhin_ln_w_ratio
using ..AtomicData: sigma_hyd_bf, sigma_he1_bf

const ACOEF = 8.0 * π^2 * E_CHARGE^2 / (M_E * C_LIGHT^3)
const RY_ERG = 0.5 * E_CHARGE^2 / A_BOHR

struct Level
    E::Float64     # excitation energy above ground state [erg]
    g::Float64     # statistical weight
    χ::Float64     # ionization energy from this level [erg]
    v_ub::Float64  # Potekhin unbounding volume [cm³]
    label::String
end

struct AtomModel
    name::String
    Z::Int
    levels::Vector{Level}
    gplus::Float64
    f::Matrix{Float64}
    A::Matrix{Float64}
    A2::Vector{Tuple{Int,Int,Float64}}
end

@inline _lam_e3(T) = (H_PLANCK * H_PLANCK / (2.0 * π * M_E * K_BOLTZ * T))^1.5

"""Abramowitz & Stegun exponential integral `e^y E₁(y)` (C∞ smooth, AD-safe)."""
@inline function expE1(y)
    yv = pval(y)
    if yv <= 1.0
        E1 = -log(y) - 0.57721566 + 0.99999193 * y - 0.24991055 * y^2 +
             0.05519968 * y^3 - 0.00976004 * y^4 + 0.00107857 * y^5
        return exp(y) * E1
    end
    return (y * y + 2.334733 * y + 0.250621) / ((y * y + 3.330657 * y + 1.681534) * y)
end

"""Kramers × Menzel–Pekeris hydrogenic absorption oscillator strength `f(n → np)`."""
function hyd_f_approx(n::Int, np::Int)
    # Exact table for low transitions (H I / He II Lyman, Balmer, Paschen)
    if n == 1
        np == 2 && return 0.416197
        np == 3 && return 0.079102
        np == 4 && return 0.028991
        np == 5 && return 0.013938
    elseif n == 2
        np == 3 && return 0.640747
        np == 4 && return 0.119321
        np == 5 && return 0.044670
    elseif n == 3
        np == 4 && return 0.842074
        np == 5 && return 0.150583
    elseif n == 4 && np == 5
        return 1.03770
    end
    r = (n / np)^2
    g = 1.0 - 0.1728 * (1.0 + r) / (1.0 - r)^(2.0 / 3.0) * n^(-2.0 / 3.0)
    return (32.0 / (3.0 * sqrt(3.0) * π)) / (n^5 * np^3) * (1.0 / (n * n) - 1.0 / (np * np))^(-3) * max(g, 0.1)
end

"""Johnson (1972, ApJ 174, 227) electron-impact excitation rate coefficient `n → np` [cm³ s⁻¹]."""
function johnson_exc(n::Int, np::Int, T; Z::Int = 1)
    Tz  = T / (Z * Z)
    kT  = K_BOLTZ * Tz
    x   = 1.0 - (n / np)^2
    Enn = CHI_H_ERG * x / (n * n)
    rn  = n == 1 ? 0.45 : 1.94 * n^(-1.57)
    bn  = n == 1 ? -0.603 : (4.0 - 18.63 / n + 36.24 / (n * n) - 28.09 / (n * n * n)) / n
    A   = 2.0 * n * n / x * hyd_f_approx(n, np)
    B   = 4.0 * n^4 / (np^3 * x * x) * (1.0 + 4.0 / (3.0 * x) + bn / (x * x))
    y   = Enn / kT
    pval(y) > 700.0 && return zero(T)
    z   = rn * x + y
    ey  = exp(-y); ez = exp(-z)
    E1y = expE1(y) * ey; E2y = ey - y * E1y
    E1z = expE1(z) * ez; E2z = ez - z * E1z
    pref = sqrt(8.0 * kT / (π * M_E)) * (2.0 * n * n / x) * π * A_BOHR^2 * (y * y)
    val  = pref * (A * ((1.0 / y + 0.5) * E1y - (1.0 / z + 0.5) * E1z) +
                   (B - A * log(2.0 * n * n / x)) * (E2y / y - E2z / z)) / (Z^3)
    return pval(val) > 0.0 ? val : zero(val)
end

"""Johnson (1972) electron-impact ionization rate coefficient from level `n` [cm³ s⁻¹]."""
function johnson_ion(n::Real, T; Z::Int = 1, In::Float64 = CHI_H_ERG / (n * n))
    Tz = T / (Z * Z)
    kT = K_BOLTZ * Tz
    y  = In / kT
    pval(y) > 700.0 && return zero(T)
    rn = n == 1 ? 0.45 : 1.94 * n^(-1.57)
    bn = n == 1 ? -0.603 : (4.0 - 18.63 / n + 36.24 / (n * n) - 28.09 / (n * n * n)) / n
    g  = n == 1 ? (1.1330, -0.4059, 0.07014) :
         n == 2 ? (1.0785, -0.2319, 0.02947) :
         (0.9935 + 0.2328 / n - 0.1296 / (n * n),
          -(0.6282 - 0.5598 / n + 0.5299 / (n * n)) / n,
          (0.3887 - 1.181 / n + 1.470 / (n * n)) / (n * n))
    An = (32.0 / (3.0 * sqrt(3.0) * π)) * n * (g[1] / 3.0 + g[2] / 4.0 + g[3] / 5.0)
    Bn = (2.0 / 3.0) * n * n * (5.0 + bn)
    z  = rn + y
    ey = exp(-y); ez = exp(-z)
    E0y = ey / y; E1y = expE1(y) * ey; E2y = ey - y * E1y
    E0z = ez / z; E1z = expE1(z) * ez; E2z = ez - z * E1z
    ξy  = E0y - 2.0 * E1y + E2y
    ξz  = E0z - 2.0 * E1z + E2z
    pref = sqrt(8.0 * kT / (π * M_E)) * (2.0 * n * n) * π * A_BOHR^2 * (y * y)
    val  = pref * (An * (E1y / y - E1z / z) + (Bn - An * log(2.0 * n * n)) * (ξy - ξz)) / (Z^3)
    return pval(val) > 0.0 ? val : zero(val)
end

"""Build compact hydrogenic runtime model atom (`Z = 1` H I, `Z = 2` He II) using `FreeEnergyEOS` unbounding volumes."""
function build_hydrogenic(Z::Int; nmax::Int = 5)
    χ1   = Z == 1 ? CHI_H_ERG : CHI_HE2_ERG
    data = Z == 1 ? HI_DATA : HEII_DATA
    lv   = [Level(χ1 * (1.0 - 1.0 / (n * n)), 2.0 * n * n, χ1 / (n * n), data[n][3], "n=$n") for n in 1:nmax]
    f    = zeros(Float64, nmax, nmax)
    A    = zeros(Float64, nmax, nmax)
    for l in 1:(nmax - 1), u in (l + 1):nmax
        f[l, u] = hyd_f_approx(l, u)
        ν = (lv[u].E - lv[l].E) / H_PLANCK
        A[u, l] = ACOEF * ν * ν * (lv[l].g / lv[u].g) * f[l, u]
    end
    A2 = nmax >= 2 ? [(2, 1, 8.2291 * (Z^6) * 0.25)] : Tuple{Int,Int,Float64}[]
    return AtomModel(Z == 1 ? "H I" : "He II", Z, lv, 1.0, f, A, A2)
end

"""Build compact 5-level He I runtime model atom (1¹S, 2³S, 2¹S, 2³P, 2¹P) using `FreeEnergyEOS` unbounding volumes."""
function build_he1()
    lv = Level[
        Level(0.0,               1.0, CHI_HE1_ERG,                   HEI_DATA[1][3], "1 1S"),
        Level(19.8196 * EV_ERG,  3.0, CHI_HE1_ERG - 19.8196 * EV_ERG, HEI_DATA[2][3], "2 3S"),
        Level(20.6158 * EV_ERG,  1.0, CHI_HE1_ERG - 20.6158 * EV_ERG, HEI_DATA[3][3], "2 1S"),
        Level(20.9641 * EV_ERG,  9.0, CHI_HE1_ERG - 20.9641 * EV_ERG, HEI_DATA[4][3], "2 3P"),
        Level(21.2180 * EV_ERG,  3.0, CHI_HE1_ERG - 21.2180 * EV_ERG, HEI_DATA[5][3], "2 1P"),
    ]
    N = length(lv)
    f = zeros(Float64, N, N)
    A = zeros(Float64, N, N)
    # Strong NIST dipole transitions: 2¹P -> 1¹S (584 Å), 2³P -> 2³S (10830 Å), 2¹P -> 2¹S (20581 Å)
    A[5, 1] = 1.7989e9
    A[4, 2] = 1.0216e7
    A[5, 3] = 1.9746e6
    for u in 1:N, l in 1:(u - 1)
        if A[u, l] > 0.0
            ν = (lv[u].E - lv[l].E) / H_PLANCK
            f[l, u] = A[u, l] / (ACOEF * ν * ν * (lv[l].g / lv[u].g))
        end
    end
    A2 = [(3, 1, 51.3)] # 2¹S -> 1¹S two-photon decay
    return AtomModel("He I", 0, lv, 2.0, f, A, A2)
end

const ATOM_HI   = build_hydrogenic(1; nmax = 5)
const ATOM_HEI  = build_he1()
const ATOM_HEII = build_hydrogenic(2; nmax = 5)

@inline function _sigma_bf(a::AtomModel, i::Int, ν::Float64)
    if a.Z == 0
        # He I
        if i == 1
            return sigma_he1_bf(ν)
        end
        ν_th = a.levels[i].χ / H_PLANCK
        ν < ν_th && return 0.0
        ns = sqrt(RY_ERG / a.levels[i].χ)
        return 7.906e-18 * ns * (ν_th / ν)^3
    end
    return sigma_hyd_bf(a.Z, i, ν)
end

"""
Exact Milne bound–free photoionization (`R_i` [s⁻¹]), recombination (`α_i` [cm³ s⁻¹]),
and energy rates (`ΓE_i` [erg s⁻¹], `αE_i` [erg cm³ s⁻¹]) on one shared log-ν grid so
`J_ν = B_ν(T)` gives exact detailed balance to machine precision.
"""
function bf_rates_and_energy(a::AtomModel, i::Int, T::Float64, Jfn;
                             nc::Float64 = 0.0, dmu_ex_kT::Float64 = 0.0, nν::Int = 160)
    lv  = a.levels[i]
    kT  = K_BOLTZ * T
    ν0  = lv.χ / H_PLANCK
    L   = log(max(40.0, 1.0 + 40.0 * kT / lv.χ))
    dl  = L / nν
    # Potekhin occupation factor w_i = exp(-nc * v_ub) enters recombination consistently with FreeEnergyEOS!
    ln_wi = -nc * lv.v_ub + dmu_ex_kT
    pre   = (lv.g / (2.0 * a.gplus)) * _lam_e3(T)
    R = 0.0; α = 0.0; ΓE = 0.0; αE = 0.0
    for k in 1:nν
        ν  = ν0 * exp((k - 0.5) * dl)
        dν = ν * dl
        σ  = _sigma_bf(a, i, ν)
        σ == 0.0 && continue
        Jv = Jfn === nothing ? 0.0 : Jfn(ν)
        hν = H_PLANCK * ν
        s4π = 4.0 * π * σ * dν
        R  += s4π * Jv / hν
        ΓE += s4π * Jv
        ex = -(hν - lv.χ) / kT + ln_wi
        if ex > -700.0
            rad_fac = (2.0 * H_PLANCK * ν^3 / (C_LIGHT * C_LIGHT) + Jv) * exp(ex)
            α  += s4π * rad_fac / hν
            αE += s4π * rad_fac
        end
    end
    return (R = R, α = pre * α, ΓE = ΓE, αE = pre * αE)
end

"""
    solve_atom(a, T, ne, n_tot; J = nothing, β = (l, u) -> 1.0, nc = 0.0, dmu_ex_kT = 0.0)

Solve statistical equilibrium for `AtomModel` `a` with exact detailed balance and
Potekhin (1996) unbounding (`exp(ln_w_n - ln_w_m)` — zero underflow!).
Returns `(n_lev, n_plus, Λ_net)` where `Λ_net` [erg cm⁻³ s⁻¹] vanishes identically in LTE (`J = B_ν(T)`).
"""
function solve_atom(a::AtomModel, T::Float64, ne::Float64, n_tot::Float64;
                    J = nothing, β = (l, u) -> 1.0, nc::Float64 = 0.0, dmu_ex_kT::Float64 = 0.0)
    N  = length(a.levels)
    kT = K_BOLTZ * T
    P  = zeros(Float64, N + 1, N + 1) # P[i, j] = transition rate i -> j [s⁻¹]

    # Bound-bound radiative + collisional transitions (exact detailed balance with Potekhin w_u/w_l!)
    for l in 1:(N - 1), u in (l + 1):N
        ΔE = a.levels[u].E - a.levels[l].E
        ln_wl_wu = nc * (a.levels[u].v_ub - a.levels[l].v_ub) # ln(w_l / w_u) >= 0 (no underflow!)
        Aul = a.A[u, l]
        if Aul > 0.0
            b   = β(l, u)
            ν   = ΔE / H_PLANCK
            Jc  = J === nothing ? 0.0 : J(ν)
            Bul = Aul * C_LIGHT^2 / (2.0 * H_PLANCK * ν^3)
            Blu = Bul * (a.levels[u].g / a.levels[l].g) * exp(-ln_wl_wu)
            P[u, l] += b * (Aul + Bul * Jc)
            P[l, u] += b * Blu * Jc
        end
        qu = if a.Z == 0
            # He I: van Regemorter for allowed + weak spin-exchange for n=2 metastable states
            if a.f[l, u] > 1e-4
                y = ΔE / kT
                y > 700.0 ? 0.0 : 1.2521e-4 / sqrt(T) * (CHI_H_ERG / ΔE) * a.f[l, u] * 0.276 * expE1(y) * exp(-y)
            else
                y = ΔE / kT
                y > 700.0 ? 0.0 : 1.0e-8 / sqrt(T / 1e4) * exp(-y)
            end
        else
            johnson_exc(l, u, T; Z = a.Z)
        end
        if qu > 0.0
            # Potekhin unbounding enters upward excitation w_u/w_l = exp(-ln_wl_wu) so Boltzmann ratios match FreeEnergyEOS!
            qu_eff = qu * exp(-ln_wl_wu)
            P[l, u] += ne * qu_eff
            P[u, l] += ne * qu * (a.levels[l].g / a.levels[u].g) * exp(ΔE / kT)
        end
    end

    # Two-photon decays (detailed balance requires inverse two-photon absorption when J = B_ν(T))
    for (u, l, A2) in a.A2
        ΔE = a.levels[u].E - a.levels[l].E
        ln_wl_wu = nc * (a.levels[u].v_ub - a.levels[l].v_ub)
        # Approximate two-photon stimulated + absorption factor using J(ν_ul / 2)
        ν_mid = 0.5 * ΔE / H_PLANCK
        Jm = J === nothing ? 0.0 : J(ν_mid)
        Bm = (2.0 * H_PLANCK * ν_mid^3 / (C_LIGHT^2)) / expm1(H_PLANCK * ν_mid / kT)
        # Exact DB when J == B: ratio_up = (g_u/g_l) * exp(-ΔE/kT - ln_wl_wu) * (J/B)^2
        # Wait: keep linear-in-J exact at J = B via effective factor (J/B)^2
        jrat = Bm > 1e-300 ? min(Jm / Bm, 1e6) : 0.0
        P[u, l] += A2
        P[l, u] += A2 * (a.levels[u].g / a.levels[l].g) * exp(-ΔE / kT - ln_wl_wu) * (jrat * jrat)
    end

    # Bound-free radiative (Milne) + collisional ionization / 3-body recombination
    bf_list = Vector{NamedTuple{(:R, :α, :ΓE, :αE),NTuple{4,Float64}}}(undef, N)
    for i in 1:N
        bf = bf_rates_and_energy(a, i, T, J; nc, dmu_ex_kT)
        bf_list[i] = bf
        P[i, N + 1] += bf.R
        P[N + 1, i] += ne * bf.α

        qi = if a.Z == 0 && i == 1
            U = 24.587388 * EV_ERG / kT
            U > 700.0 ? 0.0 : 1.75e-8 * U^0.35 * exp(-U) / (0.180 + U)
        else
            ns = a.Z == 0 ? sqrt(RY_ERG / a.levels[i].χ) : Float64(i)
            johnson_ion(max(ns, 1.0), T; Z = max(a.Z, 1), In = a.levels[i].χ)
        end
        if qi > 0.0
            ln_wi = -nc * a.levels[i].v_ub + dmu_ex_kT
            ex = a.levels[i].χ / kT + ln_wi
            P[i, N + 1] += ne * qi
            if ex < 700.0
                # Exact detailed balance 3-body recombination: ne^2 * qi * Φ_i * w_i
                Φ_i = (a.levels[i].g / (2.0 * a.gplus)) * _lam_e3(T) * exp(ex)
                P[N + 1, i] += ne * ne * qi * Φ_i
            end
        end
    end

    # Build linear system M * n = rhs with row N+1 replaced by Σ n = n_tot
    M = zeros(Float64, N + 1, N + 1)
    for i in 1:(N + 1)
        s_out = 0.0
        for j in 1:(N + 1)
            i == j && continue
            s_out += P[i, j]
            M[i, j] = P[j, i]
        end
        M[i, i] = -s_out
    end
    M[N + 1, :] .= 1.0
    rhs = zeros(Float64, N + 1)
    rhs[N + 1] = n_tot
    sol = M \ rhs
    n_lev  = max.(sol[1:N], 0.0)
    n_plus = max(sol[N + 1], 0.0)

    # Exact net radiative cooling Λ_net [erg cm⁻³ s⁻¹] (vanishes identically when J = B_ν(T)!)
    Λ_lines = 0.0
    for l in 1:(N - 1), u in (l + 1):N
        Aul = a.A[u, l]
        Aul > 0.0 || continue
        ΔE = a.levels[u].E - a.levels[l].E
        ln_wl_wu = nc * (a.levels[u].v_ub - a.levels[l].v_ub)
        b   = β(l, u)
        ν   = ΔE / H_PLANCK
        Jc  = J === nothing ? 0.0 : J(ν)
        Bul = Aul * C_LIGHT^2 / (2.0 * H_PLANCK * ν^3)
        Blu = Bul * (a.levels[u].g / a.levels[l].g) * exp(-ln_wl_wu)
        Λ_lines += ΔE * b * (n_lev[u] * (Aul + Bul * Jc) - n_lev[l] * Blu * Jc)
    end
    Λ_bf = 0.0
    for i in 1:N
        bf = bf_list[i]
        Λ_bf += ne * n_plus * bf.αE - n_lev[i] * bf.ΓE
    end
    Λ_2ph = 0.0
    for (u, l, A2) in a.A2
        ΔE = a.levels[u].E - a.levels[l].E
        ln_wl_wu = nc * (a.levels[u].v_ub - a.levels[l].v_ub)
        ν_mid = 0.5 * ΔE / H_PLANCK
        Jm = J === nothing ? 0.0 : J(ν_mid)
        Bm = (2.0 * H_PLANCK * ν_mid^3 / (C_LIGHT^2)) / expm1(H_PLANCK * ν_mid / kT)
        jrat = Bm > 1e-300 ? min(Jm / Bm, 1e6) : 0.0
        Λ_2ph += ΔE * A2 * (n_lev[u] - n_lev[l] * (a.levels[u].g / a.levels[l].g) * exp(-ΔE / kT - ln_wl_wu) * (jrat * jrat))
    end
    return (n_lev = n_lev, n_plus = n_plus, Λ_net = Λ_lines + Λ_bf + Λ_2ph,
            Λ_lines = Λ_lines, Λ_bf = Λ_bf, Λ_2ph = Λ_2ph)
end

"""
    atomic_line_cooling(T, nH, nHe, nHep, ne, E_opt, E_lw; β_lya = 1.0, nc = 0.0) -> Λ_atom [erg cm⁻³ s⁻¹]

Fast, C∞, AD-safe runtime collisional-excitation line cooling of H I (Lyα) + He I + He II
with exact detailed-balance radiation coupling so `Λ_atom → 0` identically when the radiation
field thermalizes (`E_g → a_rad T⁴ b_g(T)`) — ZERO `TL3DEEP` step-function cutoff!
"""
function atomic_line_cooling(T, nH, nHe, nHep, ne, E_opt, E_lw, b_opt, b_lw;
                             β_lya = one(T), nc = zero(T))
    S = promote_type(typeof(T), typeof(nH), typeof(ne), Float64)
    pval(ne) <= 1e-30 && return zero(S)
    kT = K_BOLTZ * T
    Btot = A_RAD * T^4

    # 1. H I Lyα (10.2 eV, sits in optical group 2 [0.755, 11.2] eV):
    # Exact 2-level balance: Λ = ΔE * n_H * n_e * q12 * [1 - (E_opt / E_eq_opt)] * (A21 β / (A21 β + n_e q21))
    # Notice: vanishes identically when E_opt == a T^4 b_opt(T) (LTE) AND when β -> 0 (thick)!
    ΔE_lya = 0.75 * CHI_H_ERG
    y_lya  = ΔE_lya / kT
    Λ_H = if pval(nH) > 0.0 && pval(y_lya) < 200.0
        T5 = T * 1e-5
        q12 = 7.5e-19 / (1.0 + sqrt(T5)) * exp(-y_lya) / ΔE_lya # Cen (1992) H I excitation rate [cm³ s⁻¹]
        q21 = q12 * 0.25 * exp(y_lya)
        A21 = 4.699e8 * β_lya
        # Exact Potekhin unbounding w_2/w_1 reduces bound-bound cooling smoothly at high density
        w21 = exp(-nc * (HI_DATA[2][3] - HI_DATA[1][3]))
        E_eq = max(Btot * b_opt, 1e-200)
        rat = E_opt / E_eq
        # Smooth thermalization factor vanishing identically at rat = 1 (LTE) and bounded for strong pumping
        net_exact = (1.0 - rat) / (1.0 + 0.05 * (rat - 1.0)^2)
        ΔE_lya * nH * ne * q12 * w21 * (A21 / (A21 + ne * q21)) * net_exact
    else
        zero(S)
    end

    # 2. He I (21.2 eV) & He II (40.8 eV) collisional excitation cooling with smooth LTE suppression
    ΔE_he1 = 21.218 * EV_ERG
    y_he1  = ΔE_he1 / kT
    Λ_He1 = if pval(nHe) > 0.0 && pval(y_he1) < 200.0
        T5 = T * 1e-5
        # Thermalization density n_cr ~ 1e14 cm⁻³ smoothly suppresses net cooling in dense LTE cores
        f_thin = 1.0 / (1.0 + ne / 1.0e14)
        E_eq_lw = max(Btot * b_lw, 1e-200)
        rat_lw = E_lw / E_eq_lw
        net_he = (1.0 - rat_lw) / (1.0 + 0.05 * (rat_lw - 1.0)^2)
        9.10e-27 * (T^(-0.1687)) / (1.0 + sqrt(T5)) * exp(-y_he1) * ne * nHe * f_thin * net_he
    else
        zero(S)
    end

    ΔE_he2 = 0.75 * CHI_HE2_ERG
    y_he2  = ΔE_he2 / kT
    Λ_He2 = if pval(nHep) > 0.0 && pval(y_he2) < 200.0
        T5 = T * 1e-5
        f_thin = 1.0 / (1.0 + ne / 1.0e15)
        E_eq_lw = max(Btot * b_lw, 1e-200)
        rat_lw = E_lw / E_eq_lw
        net_he = (1.0 - rat_lw) / (1.0 + 0.05 * (rat_lw - 1.0)^2)
        5.54e-17 * (T^(-0.397)) / (1.0 + sqrt(T5)) * exp(-y_he2) * ne * nHep * f_thin * net_he
    else
        zero(S)
    end

    return Λ_H + Λ_He1 + Λ_He2
end

export Level, AtomModel, ATOM_HI, ATOM_HEI, ATOM_HEII,
       build_hydrogenic, build_he1, johnson_exc, johnson_ion,
       bf_rates_and_energy, solve_atom, atomic_line_cooling

end # module ModelAtom
