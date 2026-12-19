# ==============================================================================
# 4. Dense Neutral Fluid: C∞ Density-Softened BMCSL + Soft-Core Repulsion
# ==============================================================================
struct HSPar
    d0_H::Float64;  T_H::Float64;  c1_H::Float64;  c2_H::Float64;  dmin_H::Float64
    d0_H2::Float64; T_H2::Float64; c1_H2::Float64; c2_H2::Float64; dmin_H2::Float64
    d0_He::Float64; T_He::Float64; c1_He::Float64; c2_He::Float64; dmin_He::Float64
    η_star::Float64
    ε_rep_eV::Float64
    dc_H2::Float64; dc_H::Float64; dc_He::Float64
    α_ub_H::Float64; α_ub_He::Float64; α_ub_H2::Float64
    # The equilibrium memo includes these parameters in its key.
    h2_spectrum::Symbol
end

HSPar(values::Vararg{Real,23}) = HSPar(values..., :dunham)
const _neutral_parameters = (
    4.6, 3.25e4, 4.0, 0.5, 0.9,
    5.6, 1.8e4,  1.6, 0.5, 1.3,
    4.5, 4.0e4,  2.2, 0.5, 0.9,
    0.50,
    18.0,
    2.45, 1.85, 1.95,
    1.0, 1.0, 1.0,
)
const DEFAULT_HSPAR = HSPar(_neutral_parameters...)
const _RACPPK_HSPAR = HSPar(_neutral_parameters..., :racppk)

@inline function eos_parameters(m)
    m.h2_spectrum === :dunham && return DEFAULT_HSPAR
    m.h2_spectrum === :racppk && return _RACPPK_HSPAR
    throw(ArgumentError("Unknown H₂ thermodynamic spectrum"))
end

@inline function _d_soft(T, d0, T0, c1, c2, dmin)
    t = T / T0
    d = d0 / (1.0 + log1p(c1 * sqrt(t)) + t / (1.0 + log1p(c2 * t)))
    return A_BOHR * (dmin + 0.5 * (d - dmin) + 0.5 * sqrt((d - dmin)^2 + (0.15 * dmin)^2))
end

@inline d_H(T, p::HSPar = DEFAULT_HSPAR)  = _d_soft(T, p.d0_H,  p.T_H,  p.c1_H,  p.c2_H,  p.dmin_H)
@inline d_H2(T, p::HSPar = DEFAULT_HSPAR) = _d_soft(T, p.d0_H2, p.T_H2, p.c1_H2, p.c2_H2, p.dmin_H2)
@inline d_He(T, p::HSPar = DEFAULT_HSPAR) = _d_soft(T, p.d0_He, p.T_He, p.c1_He, p.c2_He, p.dmin_He)

@inline function _bmcsl_h(x)
    omx = 1.0 - x
    if pval(x) < 1e-3
        num = 1.5 - x * (1.0/3.0 + x * (1.0/12.0 + x * (1.0/30.0 + x * (1.0/60.0 + x * (1.0/105.0 + x / 168.0)))))
        return num / (omx * omx)
    end
    return (x + omx * omx * log1p(-x)) / (x * x * omx * omx)
end

function f_hs_bmcsl(nH2, nH, nHe, nHp, nHep, nHepp, T; par::HSPar = DEFAULT_HSPAR)
    ξ0 = nH2 + nH + nHe
    d2 = d_H2(T, par); d1 = d_H(T, par); dhe = d_He(T, par)
    ξ1_0 = 0.5 * (nH2 * d2 + nH * d1 + nHe * dhe)
    ξ2_0 = π * (nH2 * d2 * d2 + nH * d1 * d1 + nHe * dhe * dhe)
    η0   = (π / 6.0) * (nH2 * d2^3 + nH * d1^3 + nHe * dhe^3)
    q     = η0 / par.η_star
    inv_f = 1.0 / sqrt(1.0 + q * q)
    s     = cbrt(inv_f)
    ξ1    = s * ξ1_0
    ξ2    = s * s * ξ2_0
    η     = inv_f * η0
    Φ     = -ξ0 * log1p(-η) + ξ1 * ξ2 / (1.0 - η) + (ξ2 * ξ2 * ξ2 / (36.0 * π)) * _bmcsl_h(η)
    v2 = (π / 6.0) * (par.dc_H2 * A_BOHR)^3
    v1 = (π / 6.0) * (par.dc_H  * A_BOHR)^3
    vh = (π / 6.0) * (par.dc_He * A_BOHR)^3
    ηc = nH2 * v2 + nH * v1 + nHe * vh + nHp * (0.5 * v2) + (nHep + nHepp) * vh
    f_rep = (par.ε_rep_eV * EV_ERG) * ξ0 * ηc * ηc
    return K_BOLTZ * T * Φ + f_rep
end

# ==============================================================================
# 5. Internal Partition Functions & Self-Consistent Potekhin (1996) Unbounding
# ==============================================================================
const NH_LV  = 50
const NHE_LV = 35

const HI_DATA = [(CHI_H_ERG * (1.0 - 1.0 / n^2), 4.0 * n^2,
                  (4.0 * π / 3.0) * (A_BOHR * n * sqrt((7.0 * n^2 + 5.0) / 4.0))^3) for n in 1:NH_LV]

const _CHIANTI_HE1_ELVLC = normpath(joinpath(@__DIR__, "..", "..", "data", "chianti", "he_1.elvlc"))

const HEI_DATA = let
    v1 = (4.0 * π / 3.0) * (0.78 * A_BOHR)^3
    _v_he1_n(n::Int) = n == 1 ? v1 : (4.0 * π / 3.0) * (A_BOHR * n * sqrt((7.0 * n^2 + 5.0) / 4.0))^3
    lv = Tuple{Float64,Float64,Float64}[]
    if isfile(_CHIANTI_HE1_ELVLC)
        # Group fine-structure levels into LS terms identically to ModelAtom.build_he1
        hc = H_PLANCK * C_LIGHT
        tkeys = Tuple{String,Int,String}[]
        tid   = Dict{Tuple{String,Int,String},Int}()
        gT = Float64[]; ET = Float64[]; nT = Int[]
        for ln in eachline(_CHIANTI_HE1_ELVLC)
            strip(ln) == "-1" && break
            p = split(ln); length(p) < 7 && continue
            idx = parse(Int, p[1])
            conf = String(p[2])
            mult = parse(Int, p[end - 4])
            Lsym = String(p[end - 3])
            Jval = parse(Float64, p[end - 2])
            Eo = parse(Float64, p[end - 1])
            Et = parse(Float64, p[end])
            Ecm = (Eo > 0.0 || idx == 1) ? Eo : Et
            k = (conf, mult, Lsym)
            if !haskey(tid, k)
                push!(tkeys, k)
                tid[k] = length(tkeys)
                push!(gT, 0.0); push!(ET, 0.0)
                m = match(r"(\d+)[spdfghi]\d*$", conf)
                push!(nT, parse(Int, m.captures[1]))
            end
            t = tid[k]
            g = 2.0 * Jval + 1.0
            gT[t] += g
            ET[t] += g * Ecm * hc
        end
        for t in eachindex(tkeys)
            push!(lv, (ET[t] / gT[t], gT[t], _v_he1_n(nT[t])))
        end
        for n in 6:NHE_LV
            push!(lv, (CHI_HE1_ERG - RY_ERG / n^2, 4.0 * n^2, _v_he1_n(n)))
        end
    else
        v2 = _v_he1_n(2)
        append!(lv, Tuple{Float64,Float64,Float64}[
            (0.0, 1.0, v1),
            (19.8196 * EV_ERG, 3.0, v2), (20.6158 * EV_ERG, 1.0, v2),
            (20.9641 * EV_ERG, 9.0, v2), (21.2180 * EV_ERG, 3.0, v2),
        ])
        for n in 3:NHE_LV
            push!(lv, (CHI_HE1_ERG - RY_ERG / n^2, 4.0 * n^2, _v_he1_n(n)))
        end
    end
    lv
end

const HEII_DATA = [(CHI_HE2_ERG * (1.0 - 1.0 / n^2), 2.0 * n^2,
                    (4.0 * π / 3.0) * (0.5 * A_BOHR * n * sqrt((7.0 * n^2 + 5.0) / 4.0))^3) for n in 1:NHE_LV]

# Bound ro-vibrational level list of X¹Σ⁺_g H₂ from Huber & Herzberg (1979) Dunham
# constants. See docs/MISSING_PHYSICS.md and scripts/h2_partition.jl for
# the comparison of these 258 states with the 302 ExoMol RACPPK states.
const H2_BOUND_LEVELS = let
    ωe   = 4401.213
    ωexe = 121.336
    ωeye = 0.8129
    Be   = 60.8530
    αe   = 3.0622
    γe   = 0.0577
    De   = 0.0471
    βe   = -0.0027
    D0_cm = 36118.0696
    E00 = 0.5 * ωe - 0.25 * ωexe + 0.125 * ωeye
    Es = Float64[]
    gs = Float64[]
    hc = H_PLANCK * C_LIGHT
    for v in 0:14
        vp = v + 0.5
        Gv = ωe * vp - ωexe * vp^2 + ωeye * vp^3 - E00
        Gv >= D0_cm && break
        Bv = max(Be - αe * vp + γe * vp^2, 0.0)
        Dv = max(De + βe * vp, 0.0)
        E_prev = Gv - 1.0
        for J in 0:35
            jj = Float64(J * (J + 1))
            Evj = Gv + Bv * jj - Dv * jj * jj
            # Stop past dissociation threshold or centrifugal turnover
            (Evj >= D0_cm || Evj <= E_prev) && break
            E_prev = Evj
            push!(Es, Evj * hc)
            push!(gs, (iseven(J) ? 1.0 : 3.0) * (2.0 * J + 1.0))
        end
    end
    (E = Es, g = gs)
end

# Publish a verified external spectrum once. Never replace the original
# arrays or change which spectrum an existing configuration selects.
mutable struct _BoundStates
    @atomic data::Union{Nothing,typeof(H2_BOUND_LEVELS)}
end
const _racppk = _BoundStates(nothing)

function _register_racppk!(states)
    length(states)==302 || error("Incomplete RACPPK spectrum")
    levels = (E=[H_PLANCK*C_LIGHT*s.E for s in states], g=[s.g for s in states])
    levels.E[1]==0 && all(s.g==(isodd(s.J) ? 3 : 1)*(2*s.J+1) for s in states) ||
        error("Invalid RACPPK energy zero or spin weights")
    old, installed = @atomicreplace _racppk.data nothing => levels
    installed || old==levels || error("Conflicting RACPPK spectra")
    nothing
end

@inline function _h2_levels(par::HSPar)
    par.h2_spectrum === :dunham && return H2_BOUND_LEVELS
    par.h2_spectrum === :racppk || throw(ArgumentError("Unknown H₂ thermodynamic spectrum"))
    levels = @atomic _racppk.data
    isnothing(levels) && error("Load verified H₂ tables before evaluating the RACPPK spectrum")
    levels
end

const V_H2_UNIT = (4.0 * π / 3.0) * (1.48 * A_BOHR)^3

"""
    lnZ_atom(data, T, nc, α3)

Log of Potekhin-unbounded atomic partition function `ln Z_w(T, n_c)`.
Also used directly by `ModelAtom` so level unbounding matches EOS identically.
"""
function lnZ_atom(data::Vector{Tuple{Float64,Float64,Float64}}, T, nc, α3::Float64 = 1.0)
    kT = K_BOLTZ * T
    v1 = data[1][3]
    shift = -nc * α3 * v1
    s = zero(T + nc)
    @inbounds for i in eachindex(data)
        Ei, gi, vi = data[i]
        arg = -Ei / kT - nc * α3 * (vi - v1)
        pval(arg) > -700.0 && (s += gi * exp(arg))
    end
    return shift + log(s)
end

"""Log of Potekhin-unbounded H₂ ro-vibrational partition function `ln Z_w,H2(T, n_c)`."""
function lnZ_H2(T, nc; par::HSPar = DEFAULT_HSPAR)
    α3 = par.α_ub_H2^3
    kT = K_BOLTZ * T
    ub = -nc * α3 * V_H2_UNIT
    s = zero(T)
    Es, gs = _h2_levels(par)
    @inbounds for i in eachindex(Es)
        arg = -Es[i] / kT
        pval(arg) > -700.0 && (s += gs[i] * exp(arg))
    end
    return ub + log(s)
end

"""Potekhin occupation-probability log-ratio `ln(w_n / w_1) = -n_c α³ (v_n - v_1)` (zero underflow!)."""
@inline function potekhin_ln_w_ratio(data::Vector{Tuple{Float64,Float64,Float64}}, n_idx::Int, nc, α3::Float64 = 1.0)
    return -nc * α3 * (data[n_idx][3] - data[1][3])
end

# ==============================================================================
# 6. Master Helmholtz Free Energy Density f_total & f_excess
# ==============================================================================
function f_nontrans_no_e(T, nH2, nH, nHp, nHe, nHep, nHepp;
                         nHm = zero(nH), nH2p = zero(nH), nLi = zero(nH), nLip = zero(nH),
                         nD = zero(nH), nDp = zero(nH), nHD = zero(nH),
                         hi::HeavyIons = empty_heavy_ions(promote_type(typeof(T), typeof(nH), Float64)),
                         coulomb::Bool = true, hs::Bool = true, par::HSPar = DEFAULT_HSPAR)
    kT = K_BOLTZ * T
    n_extra1 = nH2p + nLip + nDp
    ne = nHp + nHep + 2.0 * nHepp + n_extra1 - nHm + hi.ne_I
    nc = max(ne, zero(ne)) + nH + nH2 + nHe + nHep + nD + nHD + (hi.active ? hi.n_I : zero(ne))
    f_int = hi.e_ion_I + (hi.active ? (kT * nc * hi.v_ub_I) : zero(kT)) +
        nH2  * (E0_H2  - kT * lnZ_H2(T, nc; par)) +
        nH   * (E0_H   - kT * lnZ_atom(HI_DATA, T, nc, par.α_ub_H^3)) +
        nHe  * (E0_HE  - kT * lnZ_atom(HEI_DATA, T, nc, par.α_ub_He^3)) +
        nHep * (E0_HEP - kT * lnZ_atom(HEII_DATA, T, nc, par.α_ub_He^3)) +
        nHepp * E0_HEPP +
        nHm  * E0_HM +
        nH2p * (E0_H2P - kT * log(max(T / 42.7, one(T)))) +
        nLi  * E0_LI +
        nLip * E0_LIP +
        nD   * (E0_D - kT * lnZ_atom(HI_DATA, T, nc, par.α_ub_H^3)) +
        nHD  * (E0_HD - kT * lnZ_H2(T, nc; par))
    f_c = coulomb ? f_coulomb(ne, nHp, nHep, nHepp, hi, T; n_extra1) : zero(f_int)
    f_h = hs ? f_hs_bmcsl(nH2 + nHD, nH + nD, nHe, nHp + nDp, nHep, nHepp, T; par) : zero(f_int)
    return f_int + f_c + f_h
end

"""
    f_total(T, nH2, nH, nHp, nHe, nHep, nHepp; ...) -> f [erg cm⁻³]

Total Helmholtz free energy density of primordial and multi-stage metal gas.
"""
function f_total(T, nH2, nH, nHp, nHe, nHep, nHepp;
                 nHm = zero(nH), nH2p = zero(nH), nLi = zero(nH), nLip = zero(nH),
                 nD = zero(nH), nDp = zero(nH), nHD = zero(nH), n_n = zero(nH),
                 hi::HeavyIons = empty_heavy_ions(promote_type(typeof(T), typeof(nH), Float64)),
                 pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                 par::HSPar = DEFAULT_HSPAR)
    kT = K_BOLTZ * T
    f_id = kT * (
        _fid_term(nH2,   2.0 * M_H,       T, 1.0) +
        _fid_term(nH,    M_H,             T, 1.0) +
        _fid_term(nHp,   M_P,             T, 2.0) +
        _fid_term(nHe,   M_HE,            T, 1.0) +
        _fid_term(nHep,  M_HE - M_E,      T, 1.0) +
        _fid_term(nHepp, M_HE - 2.0 * M_E, T, 1.0) +
        # The electron pair is a singlet. Retain the proton spin just
        # as in HI_DATA, the H⁺ term and the v1 chemical partition sums.
        _fid_term(nHm,   M_H + M_E,       T, 2.0) +
        _fid_term(nH2p,  2.0 * M_H - M_E, T, 2.0) +
        _fid_term(nLi,   6.941 * M_AMU,   T, 2.0) +
        _fid_term(nLip,  6.941 * M_AMU,   T, 1.0) +
        _fid_term(nD,    M_D,             T, 1.0) +
        _fid_term(nDp,   M_D - M_E,       T, 3.0) +
        _fid_term(nHD,   M_H + M_D,       T, 1.0) +
        _fid_term(n_n,   M_P,             T, 2.0)
    ) + hi.f_id_I
    n_extra1 = nH2p + nLip + nDp
    ne = nHp + nHep + 2.0 * nHepp + n_extra1 - nHm + hi.ne_I
    f_e = (pval(ne) > 1e-100 || (pairs && pval(T) > 5e7)) ? electron_f(max(ne, zero(ne)), T; pairs)[1] : zero(f_id)
    f_nt = f_nontrans_no_e(T, nH2, nH, nHp, nHe, nHep, nHepp;
                           nHm, nH2p, nLi, nLip, nD, nDp, nHD, hi, coulomb, hs, par)
    return f_id + f_e + f_nt
end

# Ideal unperturbed partition functions (for non-LTE chemical-potential shift reference)
@inline function _lnZ_ideal(data::Vector{Tuple{Float64,Float64,Float64}}, T)
    kT = K_BOLTZ * T
    s = zero(T)
    @inbounds for i in eachindex(data)
        arg = -data[i][1] / kT
        pval(arg) > -700.0 && (s += data[i][2] * exp(arg))
    end
    return log(s)
end

"""
    f_excess_7(T, nH2, nH, nHp, nHe, nHep, nHepp, ne; ...) -> f_ex [erg cm⁻³]

Excess (non-ideal) Helmholtz free energy density with independent `ne` variable, relative
to the ideal Boltzmann unperturbed gas (same `HI_DATA`, `HEI_DATA`, `HEII_DATA`, `H2_BOUND_LEVELS`).
Partial derivatives `∂f_ex/∂n_i / (k_B T)` give exact dimensionless chemical-potential shifts
`Δμ_i^ex / (k_B T)` for `PrimordialNet` detailed balance, guaranteeing exact convergence to
`FreeEnergyEOS.equilibrate` in the LTE limit!
"""
function f_excess_7(T, nH2, nH, nHp, nHe, nHep, nHepp, ne;
                    hi::HeavyIons = empty_heavy_ions(promote_type(typeof(T), typeof(nH), Float64)),
                    pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                    par::HSPar = DEFAULT_HSPAR)
    kT = K_BOLTZ * T
    nc = max(ne, zero(ne)) + nH + nH2 + nHe + nHep
    z0 = zero(nc)
    f_ub_shift =
        nH2  * kT * (lnZ_H2(T, z0; par) - lnZ_H2(T, nc; par)) +
        nH   * kT * (_lnZ_ideal(HI_DATA, T)   - lnZ_atom(HI_DATA,   T, nc, par.α_ub_H^3)) +
        nHe  * kT * (_lnZ_ideal(HEI_DATA, T)  - lnZ_atom(HEI_DATA,  T, nc, par.α_ub_He^3)) +
        nHep * kT * (_lnZ_ideal(HEII_DATA, T) - lnZ_atom(HEII_DATA, T, nc, par.α_ub_He^3))
    f_e_ex = if pval(ne) > 1e-100 || (pairs && pval(T) > 5e7)
        fe_full, _, _, _ = electron_f(max(ne, zero(ne)), T; pairs)
        nQe = 2.0 / _lam3(M_E, T)
        fe_boltz = pval(ne) > 1e-100 ? ne * kT * (log(ne) - log(nQe) - 1.0) : zero(fe_full)
        fe_full - fe_boltz
    else
        zero(f_ub_shift)
    end
    f_c = coulomb ? f_coulomb(ne, nHp, nHep, nHepp, hi, T) : zero(f_ub_shift)
    f_h = hs ? f_hs_bmcsl(nH2, nH, nHe, nHp, nHep, nHepp, T; par) : zero(f_ub_shift)
    return f_ub_shift + f_e_ex + f_c + f_h
end

@inline function _atom_g_gp(data::Vector{Tuple{Float64,Float64,Float64}}, T, nc, α3::Float64 = 1.0)
    kT = K_BOLTZ * T
    v1 = data[1][3]
    z_id = zero(T + nc)
    z_ub = zero(T + nc)
    dv   = zero(T + nc)
    @inbounds for i in eachindex(data)
        Ei, gi, vi = data[i]
        arg0 = -Ei / kT
        if pval(arg0) > -700.0
            t0 = gi * exp(arg0)
            z_id += t0
            arg = arg0 - nc * α3 * (vi - v1)
            if pval(arg) > -700.0
                t = gi * exp(arg)
                z_ub += t
                dv   += t * (vi - v1)
            end
        end
    end
    g  = nc * α3 * v1 + log(z_id) - log(z_ub)
    gp = α3 * (v1 + dv / z_ub)
    return g, gp
end

function _coulomb_dmu_kT(ne, nHp, nHep, nHepp, hi::HeavyIons, T)
    ET = promote_type(typeof(ne), typeof(nHp), typeof(nHep), typeof(nHepp), typeof(T), Float64)
    z0 = zero(ET)
    pval(ne) <= 1.0e-30 && return (z0, z0, z0, z0, z0, z0, z0)
    kT = K_BOLTZ * convert(ET, T)
    ne_s = _sdual_var(Val(1), convert(ET, ne), 1)
    ae_s = cbrt((3.0 / (4.0 * π)) / ne_s)
    rs_s = ae_s / A_BOHR
    Γe_s = (E_CHARGE * E_CHARGE / kT) / ae_s
    pF_s = H_BAR * cbrt((3.0 * π * π) * ne_s)
    xr_s = pF_s / (M_E * C_LIGHT)
    TF_s = (pF_s * pF_s) / (2.0 * M_E * K_BOLTZ)
    t_s  = convert(ET, T) / TF_s

    fee_s = ne_s * f_ee_ksdt(rs_s, t_s, Γe_s)
    d_ne  = fee_s.d[1]

    nZ1 = nHp + nHep
    if pval(nZ1) >= 0.0
        f1_s = f_ii_pc00(Γe_s) + f_ie_pc00(Γe_s, rs_s, xr_s, one(ET))
        c_Z1 = f1_s.v
        d_ne += nZ1 * f1_s.d[1]
    else
        c_Z1 = z0
    end

    if pval(nHepp) >= 0.0
        Γ2_s = Γe_s * (2.0 * cbrt(4.0))
        f2_s = f_ii_pc00(Γ2_s) + f_ie_pc00(Γe_s, rs_s, xr_s, convert(ET, 2.0))
        c_Hepp = f2_s.v
        d_ne += nHepp * f2_s.d[1]
    else
        c_Hepp = z0
    end

    c_nI = z0; c_neI = z0; c_S53 = z0
    if hi.active && pval(hi.n_I_ion) > 1.0e-100
        inv_nI = one(ET) / hi.n_I_ion
        zbar_I = hi.ne_I * inv_nI
        s53_b  = hi.S53_I * inv_nI
        fI_ne  = f_ii_pc00(Γe_s * s53_b) + f_ie_pc00(Γe_s, rs_s, xr_s, zbar_I)
        d_ne  += hi.n_I_ion * fI_ne.d[1]

        ΓI_s  = _sdual_var(Val(1), Γe_s.v * s53_b, 1)
        fii_I = f_ii_pc00(ΓI_s)
        Z_s   = _sdual_var(Val(1), convert(ET, zbar_I), 1)
        fie_I = f_ie_pc00(Γe_s.v, rs_s.v, xr_s.v, Z_s)
        c_nI  = (fii_I.v + fie_I.v) - ΓI_s.v * fii_I.d[1] - zbar_I * fie_I.d[1]
        c_neI = fie_I.d[1]
        c_S53 = Γe_s.v * fii_I.d[1]
    end
    return (c_Z1, c_Z1, c_Hepp, d_ne, c_nI, c_neI, c_S53)
end

function _hs_dmu_kT(nH2, nH, nHe, nHp, nHep, nHepp, T; par::HSPar = DEFAULT_HSPAR)
    ET = promote_type(typeof(nH2), typeof(nH), typeof(nHe), typeof(nHp), typeof(nHep), typeof(nHepp), typeof(T), Float64)
    d2 = convert(ET, d_H2(T, par)); d1 = convert(ET, d_H(T, par)); dhe = convert(ET, d_He(T, par))
    ξ0   = nH2 + nH + nHe
    ξ1_0 = 0.5 * (nH2 * d2 + nH * d1 + nHe * dhe)
    ξ2_0 = π * (nH2 * d2 * d2 + nH * d1 * d1 + nHe * dhe * dhe)
    η0   = (π / 6.0) * (nH2 * d2^3 + nH * d1^3 + nHe * dhe^3)
    η0_s   = _sdual_var(Val(1), convert(ET, η0), 1)
    q_s    = η0_s / par.η_star
    invf_s = 1.0 / sqrt(1.0 + q_s * q_s)
    s_s    = cbrt(invf_s)
    ξ1_s   = s_s * ξ1_0
    ξ2_s   = (s_s * s_s) * ξ2_0
    η_s    = invf_s * η0_s
    h_s    = _bmcsl_h(η_s)
    Φ_s    = -ξ0 * log1p(-η_s) + (ξ1_s * ξ2_s) / (1.0 - η_s) + (ξ2_s * ξ2_s * ξ2_s / (36.0 * π)) * h_s

    omη      = one(ET) - η_s.v
    dΦ_dξ0   = -log1p(-η_s.v)
    dΦ_dξ1_0 = (s_s.v * ξ2_s.v) / omη
    dΦ_dξ2_0 = (s_s.v * s_s.v) * (ξ1_s.v / omη + (ξ2_s.v * ξ2_s.v / (12.0 * π)) * h_s.v)
    dΦ_dη0   = Φ_s.d[1]

    v2 = (π / 6.0) * (par.dc_H2 * A_BOHR)^3
    v1 = (π / 6.0) * (par.dc_H  * A_BOHR)^3
    vh = (π / 6.0) * (par.dc_He * A_BOHR)^3
    ηc = nH2 * v2 + nH * v1 + nHe * vh + nHp * (0.5 * v2) + (nHep + nHepp) * vh
    eps_kT   = (par.ε_rep_eV * EV_ERG) / (K_BOLTZ * convert(ET, T))
    drep_dξ0 = eps_kT * ηc * ηc
    drep_dηc = 2.0 * eps_kT * ξ0 * ηc

    h_H2   = dΦ_dξ0 + (0.5 * d2)  * dΦ_dξ1_0 + (π * d2  * d2)  * dΦ_dξ2_0 + ((π / 6.0) * d2^3)  * dΦ_dη0 + drep_dξ0 + v2 * drep_dηc
    h_H    = dΦ_dξ0 + (0.5 * d1)  * dΦ_dξ1_0 + (π * d1  * d1)  * dΦ_dξ2_0 + ((π / 6.0) * d1^3)  * dΦ_dη0 + drep_dξ0 + v1 * drep_dηc
    h_He   = dΦ_dξ0 + (0.5 * dhe) * dΦ_dξ1_0 + (π * dhe * dhe) * dΦ_dξ2_0 + ((π / 6.0) * dhe^3) * dΦ_dη0 + drep_dξ0 + vh * drep_dηc
    h_Hp   = (0.5 * v2) * drep_dηc
    h_Hep  = vh * drep_dηc
    h_Hepp = vh * drep_dηc
    return (h_H2, h_H, h_Hp, h_He, h_Hep, h_Hepp)
end

"""
    delta_mu_ex_7(T, nH2, nH, nHp, nHe, nHep, nHepp, ne; ...) -> NTuple{7}

Dimensionless non-ideal chemical potential shifts `(Δμ_H2, Δμ_H, Δμ_Hp, Δμ_He, Δμ_Hep, Δμ_Hepp, Δμ_e) / (k_B T)`.
Uses exact analytical unbounding, Fermi–Dirac, Coulomb, and BMCSL hard-sphere derivatives
(`SDual{1}` scalar chain rule — ZERO nested ForwardDiff tags!).
"""
function delta_mu_ex_7(T, nH2, nH, nHp, nHe, nHep, nHepp, ne;
                       hi::HeavyIons = empty_heavy_ions(promote_type(typeof(T), typeof(nH), Float64)),
                       pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                       par::HSPar = DEFAULT_HSPAR)
    shifts, _ = _mixture_shifts(T, nH2, nH, nHp, nHe, nHep, nHepp, ne,
                                zero(nHp), hi, pairs, coulomb, hs, par)
    return shifts
end

# Follow f_nontrans_no_e: HD, D and D⁺ enter with H₂, H and H⁺
# respectively (the caller combines them). H₂⁺ enters the singly
# charged Coulomb sum only. Return its shift separately from H⁺,
# which also contributes to the hard-sphere repulsive energy.
function _mixture_shifts(T, nH2, nH, nHp, nHe, nHep, nHepp, ne,
                         nH2p, hi, pairs, coulomb, hs, par)
    ET = promote_type(typeof(T), typeof(nH2), typeof(nH), typeof(nHp),
                      typeof(nHe), typeof(nHep), typeof(nHepp), typeof(ne), typeof(hi.n_I), typeof(nH2p), Float64)
    kT  = K_BOLTZ * T
    ikT = one(ET) / kT
    ne_pos = pval(ne) > 0.0 ? convert(ET, ne) : zero(ET)
    nc  = ne_pos + nH + nH2 + nHe + nHep
    hi.active && (nc += hi.n_I)      # heavy ions are excitation-volume perturbers, exactly as in `_chem_shifts`

    # 1. Analytical Potekhin unbounding shift derivatives
    gp_H2 = convert(ET, par.α_ub_H2^3 * V_H2_UNIT)
    g_H2  = nc * gp_H2
    g_H,   gp_H   = _atom_g_gp(HI_DATA,   T, nc, par.α_ub_H^3)
    g_He,  gp_He  = _atom_g_gp(HEI_DATA,  T, nc, par.α_ub_He^3)
    g_Hep, gp_Hep = _atom_g_gp(HEII_DATA, T, nc, par.α_ub_He^3)
    S_nc = nH2 * gp_H2 + nH * gp_H + nHe * gp_He + nHep * gp_Hep
    hi.active && (S_nc += hi.v_ub_I)

    d1 = g_H2 + S_nc
    d2 = g_H  + S_nc
    d3 = zero(ET)
    d4 = g_He + S_nc
    d5 = g_Hep + S_nc
    d6 = zero(ET)
    d7 = pval(ne) > 0.0 ? S_nc : zero(ET)

    # 2. Exact analytical Fermi–Dirac / relativistic e± excess electron chemical potential
    if pval(ne) > 1e-100
        _, μe, _, _ = electron_f(ne_pos, T; pairs)
        nQe = 2.0 / _lam3(M_E, T)
        d7 += μe * ikT - log(ne_pos / nQe)
    end

    # 3. Exact analytical SDual{1} Coulomb + BMCSL hard-sphere chemical potential shifts
    cHp = zero(ET)
    if coulomb && pval(ne) > 1e-30
        cHp, cHep, cHepp, cne, _, _, _ = _coulomb_dmu_kT(ne, nHp + nH2p, nHep, nHepp, hi, T)
        d3 += cHp; d5 += cHep; d6 += cHepp; d7 += cne
    end
    if hs
        h1, h2, h3, h4, h5, h6 = _hs_dmu_kT(nH2, nH, nHe, nHp, nHep, nHepp, T; par)
        d1 += h1; d2 += h2; d3 += h3; d4 += h4; d5 += h5; d6 += h6
    end
    return (d1, d2, d3, d4, d5, d6, d7), cHp
end
