# ==============================================================================
# 7. Exact Equilibrium Solver: R(w) = Δμ/(k_B T) = 0 + Exact IFT Derivatives
# ==============================================================================
function _unpack_z_full(z, nH_tot, nHe_tot, ln_ne_I, has_H::Bool, has_He::Bool, has_metals::Bool)
    T0 = promote_type(eltype(z), typeof(nH_tot), typeof(nHe_tot), typeof(ln_ne_I), Float64)
    z0 = zero(T0)
    if has_H
        mH_ = max(zero(z[1]), z[1], z[2])
        a0 = exp(-mH_); a2 = exp(z[1] - mH_); ap = exp(z[2] - mH_)
        sH = a0 + a2 + ap
        nH  = nH_tot * (a0 / sH)
        nH2 = 0.5 * nH_tot * (a2 / sH)
        nHp = nH_tot * (ap / sH)
        ln_nH  = log(nH_tot) - mH_ - log(sH)
        ln_nHp = ln_nH + z[2]
    else
        nH = z0; nH2 = z0; nHp = z0
        ln_nH = convert(T0, -1.0e6); ln_nHp = convert(T0, -1.0e6)
    end

    if has_He
        z34  = z[3] + z[4]
        mHe_ = max(zero(z[3]), z[3], z34)
        b0 = exp(-mHe_); b1 = exp(z[3] - mHe_); b2 = exp(z34 - mHe_)
        sHe = b0 + b1 + b2
        nHe   = nHe_tot * (b0 / sHe)
        nHep  = nHe_tot * (b1 / sHe)
        nHepp = nHe_tot * (b2 / sHe)
        ln_nHe   = log(nHe_tot) - mHe_ - log(sHe)
        ln_nHep  = ln_nHe + z[3]
        ln_nHepp = ln_nHe + z34
    else
        nHe = z0; nHep = z0; nHepp = z0
        ln_nHe = convert(T0, -1.0e6); ln_nHep = convert(T0, -1.0e6); ln_nHepp = convert(T0, -1.0e6)
    end

    ln_ne = convert(T0, -1.0e6)
    has_e = false
    if has_H
        ln_ne = ln_nHp; has_e = true
    end
    if has_He
        ln_he_e = _lse2(ln_nHep, ln_nHepp + log(2.0))
        ln_ne = has_e ? _lse2(ln_ne, ln_he_e) : ln_he_e
        has_e = true
    end
    if has_metals && pval(ln_ne_I) > -9.0e5
        ln_ne = has_e ? _lse2(ln_ne, ln_ne_I) : ln_ne_I
    end
    return (convert(T0, nH2), convert(T0, nH), convert(T0, nHp),
            convert(T0, nHe), convert(T0, nHep), convert(T0, nHepp),
            convert(T0, ln_nH), convert(T0, ln_ne))
end

@inline function _atom_lnZ_gp(data::Vector{Tuple{Float64,Float64,Float64}}, T, nc, α3::Float64 = 1.0)
    kT = K_BOLTZ * T
    v1 = data[1][3]
    z_ub = zero(T + nc)
    dv   = zero(T + nc)
    @inbounds for i in eachindex(data)
        Ei, gi, vi = data[i]
        arg = -Ei / kT - nc * α3 * (vi - v1)
        if pval(arg) > -700.0
            t = gi * exp(arg)
            z_ub += t
            dv   += t * (vi - v1)
        end
    end
    lnZ = -nc * α3 * v1 + log(z_ub)
    gp  = α3 * (v1 + dv / z_ub)
    return lnZ, gp
end

"""
Electron chemical potential `μ_e/(k_B T)` (rest mass excluded) for `ln n_e`, exact Fermi–Dirac / e± at
`ln n_e > -400` (or hot pair plasma), Boltzmann limit below. Shared by the residual and the metal-field start.
"""
@inline function _mue_over_kT(ln_ne, T, pairs::Bool, ::Type{ET}) where {ET}
    if pval(ln_ne) > -400.0 || (pairs && pval(T) > 5.0e7)
        ne_use = pval(ln_ne) > -700.0 ? exp(ln_ne) : zero(ET)
        _, μe, _, _ = electron_f(ne_use, T; pairs)
        return μe * (one(ET) / (K_BOLTZ * convert(ET, T)))
    else
        return ln_ne - log(2.0 / _lam3(M_E, T))
    end
end

"""
Exact single-pass chemical-equilibrium residual `R(w) = 0` for `f_total` using exact
analytical `SDual{1}` scalar chain rule (ZERO nested ForwardDiff!).
- When `!comp.has_metals`: `w` has length 4 (`[z1, z2, z3, z4]`).
- When `comp.has_metals`: `w` has length 9 (`[z1, z2, z3, z4, η_e, g_nI, g_q1, g_53, ln_nc_eff]`),
  solving exact multi-stage NIST ionization for every active heavy element in `comp`.
"""
function _chem_resid_comp(w, T, comp::GasComp{TC};
                          pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                          par::HSPar = DEFAULT_HSPAR) where {TC}
    ET = promote_type(eltype(w), typeof(T), TC, Float64)
    ikT = one(ET) / (K_BOLTZ * convert(ET, T))
    hm = comp.has_metals

    if hm
        nc_eff = exp(w[9])
        hi, ln_ne_I = eval_metal_stages(comp, T, nc_eff, w[5], w[6], w[7], w[8])
    else
        hi = empty_heavy_ions(ET)
        ln_ne_I = convert(ET, -1.0e6)
    end

    nH2, nH, nHp, nHe, nHep, nHepp, ln_nH, ln_ne =
        _unpack_z_full(w, comp.nH_tot, comp.nHe_tot, ln_ne_I, comp.has_H, comp.has_He, hm)

    sh = _chem_shifts(T, nH2, nH, nHp, nHe, nHep, nHepp, nHp + nHep + 2.0 * nHepp, ln_ne, hi, hm,
                      comp.has_H || comp.has_He, pairs, coulomb, hs, par, ET)

    # 4. Assemble H/He Saha-Boltzmann residuals (exact stationary conditions of f_total!)
    lH = _lam3(M_H, T); lH2 = _lam3(2.0 * M_H, T); lp = _lam3(M_P, T)
    lHe = _lam3(M_HE, T); lHep = _lam3(M_HE - M_E, T); lHepp = _lam3(M_HE - 2.0 * M_E, T)

    g_H2_m_2H  = (E0_H2 - 2.0 * E0_H) * ikT - (sh.lnZ_H2 - 2.0 * sh.lnZ_H) - sh.S_nc + (sh.c1 - 2.0 * sh.c2)
    g_Hp_m_H   = (E0_HP - E0_H) * ikT + sh.lnZ_H + (sh.c3 - sh.c2) + sh.c7
    g_Hep_m_He = (E0_HEP - E0_HE) * ikT - (sh.lnZ_Hep - sh.lnZ_He) + sh.S_nc + (sh.c5 - sh.c4) + sh.c7
    g_Hepp_m_1 = (E0_HEPP - E0_HEP) * ikT + sh.lnZ_Hep + (sh.c6 - sh.c5) + sh.c7
    μe_kT = sh.μe_kT

    r1 = comp.has_H  ? ((w[1] - log(2.0) - ln_nH) + log(lH2 / (lH * lH)) + g_H2_m_2H) : w[1]
    r2 = comp.has_H  ? (w[2] - log(2.0) + log(lp / lH) + μe_kT + g_Hp_m_H)            : w[2]
    r3 = comp.has_He ? (w[3] + log(lHep / lHe) + μe_kT + g_Hep_m_He)                  : w[3]
    r4 = comp.has_He ? (w[4] + log(lHepp / lHep) + μe_kT + g_Hepp_m_1)                : w[4]

    if !hm
        return ET[r1, r2, r3, r4]
    end
    # 5. Assemble exact multi-stage metal excess-field consistency residuals
    r5, r6, r7, r8, r9 = _metal_field_resid(w[5], w[6], w[7], w[8], w[9], sh)
    return ET[r1, r2, r3, r4, r5, r6, r7, r8, r9]
end

"""
Shared mean-field shifts of the chemical-equilibrium residual, evaluated at fixed species densities
`(nH2 … nHepp)`, kinetic electron density `ne_k` (H/He electrons), log electron density `ln_ne` (kinetic +
metal) and metal moments `hi`: excitation-volume density `nc`, the Potekhin unbound-state terms, the Coulomb /
hard-sphere chemical-potential shifts `c1…c10` and the electron chemical potential `μ_e/kT`.
Used by BOTH the full LTE residual `_chem_resid_comp` and the fixed-H/He metal block
`_metal_resid_fixed` (coupled non-LTE kinetics), so there is ONE definition of these terms.
"""
function _chem_shifts(T, nH2, nH, nHp, nHe, nHep, nHepp, ne_k, ln_ne, hi::HeavyIons, hm::Bool,
                              has_HHe::Bool, pairs::Bool, coulomb::Bool, hs::Bool, par::HSPar,
                              ::Type{ET}) where {ET}
    ne = ne_k + hi.ne_I
    ne_pos = pval(ne) > 0.0 ? ne : zero(ET)
    nc = ne_pos + nH + nH2 + nHe + nHep + (hm ? hi.n_I : zero(ET))

    # 1. Exact analytical internal + Potekhin unbounding derivatives
    # (`_metal_resid_fixed` calls with `has_HHe = false` and never reads `lnZ_H2..lnZ_Hep`)
    lnZ_H2_v = has_HHe ? lnZ_H2(T, nc; par) : zero(ET)
    gp_H2    = convert(ET, par.α_ub_H2^3 * V_H2_UNIT)
    lnZ_H_v,   gp_H   = _atom_lnZ_gp(HI_DATA,   T, nc, par.α_ub_H^3)
    lnZ_He_v,  gp_He  = _atom_lnZ_gp(HEI_DATA,  T, nc, par.α_ub_He^3)
    lnZ_Hep_v, gp_Hep = _atom_lnZ_gp(HEII_DATA, T, nc, par.α_ub_He^3)
    S_nc = nH2 * gp_H2 + nH * gp_H + nHe * gp_He + nHep * gp_Hep + (hm ? hi.v_ub_I : zero(ET))

    # 2. Exact analytical SDual{1} derivatives of f_coulomb + f_hs_bmcsl (ZERO SDual{10} bloat!)
    c1 = zero(ET); c2 = zero(ET); c3 = zero(ET); c4 = zero(ET); c5 = zero(ET)
    c6 = zero(ET); c7 = zero(ET); c8 = zero(ET); c9 = zero(ET); c10 = zero(ET)
    if coulomb && pval(ne_pos) > 1.0e-30
        cHp, cHep, cHepp, cne, cnI, cneI, cS53 = _coulomb_dmu_kT(ne_pos, nHp, nHep, nHepp, hi, T)
        c3 += cHp; c5 += cHep; c6 += cHepp; c7 += cne; c8 += cnI; c9 += cneI; c10 += cS53
    end
    if hs && has_HHe
        h1, h2, h3, h4, h5, h6 = _hs_dmu_kT(nH2, nH, nHe, nHp, nHep, nHepp, T; par)
        c1 += h1; c2 += h2; c3 += h3; c4 += h4; c5 += h5; c6 += h6
    end

    # 3. Exact Fermi–Dirac / relativistic e± electron chemical potential (log-safe at low T)
    μe_kT = _mue_over_kT(ln_ne, T, pairs, ET)
    return (; nc, lnZ_H2 = lnZ_H2_v, lnZ_H = lnZ_H_v, lnZ_He = lnZ_He_v, lnZ_Hep = lnZ_Hep_v,
              S_nc, c1, c2, c3, c4, c5, c6, c7, c8, c9, c10, μe_kT)
end

"""Metal excess-field consistency residuals `(r5 … r9)` of the fields `m = (η_e, g_nI, g_q1, g_53, ln n_c)`;
`sh` is the output of `_chem_shifts`."""
@inline function _metal_field_resid(m1, m2, m3, m4, m5, sh)
    μe_tot_kT = sh.μe_kT + sh.c7 + sh.S_nc
    return m1 - μe_tot_kT, m2 - sh.c8, m3 - sh.c9, m4 - sh.c10, m5 - log(sh.nc)
end

@inline function _init_lne_diff(lne::Float64, T::Float64, kT::Float64, nQe::Float64,
                                lnKH2::Float64, lnSH::Float64, lnS1::Float64, lnS2::Float64,
                                nH_tot::Float64, nHe_tot::Float64, comp::GasComp{Float64}, pairs::Bool)
    μe_id = if lne > -400.0 || (pairs && T > 5.0e7)
        ne_v = lne > -700.0 ? exp(lne) : 0.0
        electron_f(ne_v, T; pairs)[2] / kT
    else
        lne - log(nQe)
    end
    # Effective ideal log-electron density shifted by degeneracy: lne_eff = μe_id + log(nQe)
    lne_eff = μe_id + log(nQe)
    ln_ne_rhs = -1.0e6
    has_r = false
    if comp.has_H
        r_p = exp(clamp(lnSH - lne_eff, -300.0, 300.0))
        b   = 1.0 + r_p
        invK = exp(clamp(-lnKH2, -300.0, 300.0))
        nH_  = 2.0 * nH_tot / (b + sqrt(b * b + 8.0 * invK * nH_tot))
        ln_nHp_ = log(max(nH_, 1.0e-300)) + (lnSH - lne_eff)
        ln_ne_rhs = ln_nHp_; has_r = true
    end
    if comp.has_He
        r1 = exp(clamp(lnS1 - lne_eff, -300.0, 300.0))
        r2 = exp(clamp(lnS2 - lne_eff, -300.0, 300.0))
        f0 = 1.0 / (1.0 + r1 * (1.0 + r2))
        ln_nHe0 = log(nHe_tot) + log(max(f0, 1.0e-300))
        ln_he = _lse2(ln_nHe0 + (lnS1 - lne_eff), ln_nHe0 + (lnS1 + lnS2 - 2.0 * lne_eff) + log(2.0))
        ln_ne_rhs = has_r ? _lse2(ln_ne_rhs, ln_he) : ln_he
        has_r = true
    end
    if comp.has_metals
        _, ln_ne_I = eval_metal_stages(comp, T, 0.0, μe_id, 0.0, 0.0, 0.0)
        if ln_ne_I > -9.0e5
            ln_ne_rhs = has_r ? _lse2(ln_ne_rhs, ln_ne_I) : ln_ne_I
        end
    end
    return ln_ne_rhs - lne
end

function _init_w(T::Float64, comp::GasComp{Float64}; pairs::Bool = true, coulomb::Bool = true,
                 hs::Bool = true, par::HSPar = DEFAULT_HSPAR)
    nH_tot  = comp.nH_tot
    nHe_tot = comp.nHe_tot
    kT = K_BOLTZ * T
    lH = _lam3(M_H, T); lH2 = _lam3(2.0 * M_H, T); le = _lam3(M_E, T)
    nQe = 2.0 / le
    lnZH  = lnZ_atom(HI_DATA, T, 0.0, 1.0); lnZH2 = lnZ_H2(T, 0.0; par)
    lnZHe = lnZ_atom(HEI_DATA, T, 0.0, 1.0); lnZHep = lnZ_atom(HEII_DATA, T, 0.0, 1.0)
    lnKH2 = log(lH2 / (lH * lH)) + 2.0 * lnZH - lnZH2 - D0_H2_ERG / kT
    lnSH  = log(4.0 / le) - lnZH - CHI_H_ERG / kT
    lnS1  = log(2.0 / le) + lnZHep - lnZHe - CHI_HE1_ERG / kT
    lnS2  = log(2.0 / le) - lnZHep - CHI_HE2_ERG / kT

    ne_metal_max = comp.has_metals ? sum(md.Z * n_s for (md, _, n_s) in comp.metals; init = 0.0) : 0.0
    nemax = max(nH_tot + 2.0 * nHe_tot + ne_metal_max, 1.0e-30)

    # 1D monotone log-space bisection for ideal+FD electron density (works from 10 K to 10¹⁰ K!)
    lo = log(nemax) - 1000.0
    hi_b = log(nemax) + 2.0
    if _init_lne_diff(lo, T, kT, nQe, lnKH2, lnSH, lnS1, lnS2, nH_tot, nHe_tot, comp, pairs) <= 0.0
        lne = lo
    elseif _init_lne_diff(hi_b, T, kT, nQe, lnKH2, lnSH, lnS1, lnS2, nH_tot, nHe_tot, comp, pairs) >= 0.0
        lne = hi_b
    else
        for _ in 1:80
            m = 0.5 * (lo + hi_b)
            _init_lne_diff(m, T, kT, nQe, lnKH2, lnSH, lnS1, lnS2, nH_tot, nHe_tot, comp, pairs) > 0.0 ? (lo = m) : (hi_b = m)
            hi_b - lo < 1.0e-11 && break
        end
        lne = 0.5 * (lo + hi_b)
    end
    μe_0 = if lne > -400.0 || (pairs && T > 5.0e7)
        ne_v = lne > -700.0 ? exp(lne) : 0.0
        electron_f(ne_v, T; pairs)[2] / kT
    else
        lne - log(nQe)
    end
    lne_eff = μe_0 + log(nQe)
    r_p  = exp(clamp(lnSH - lne_eff, -300.0, 300.0))
    b    = 1.0 + r_p
    invK = exp(clamp(-lnKH2, -300.0, 300.0))
    nH_  = comp.has_H ? (2.0 * nH_tot / (b + sqrt(b * b + 8.0 * invK * nH_tot))) : 1.0e-30
    z1 = comp.has_H  ? (log(2.0) - lnKH2 + log(max(nH_, 1.0e-300))) : 0.0
    z2 = comp.has_H  ? (lnSH - lne_eff) : 0.0
    z3 = comp.has_He ? (lnS1 - lne_eff) : 0.0
    z4 = comp.has_He ? (lnS2 - lne_eff) : 0.0
    return Float64[z1, z2, z3, z4]
end

# ------------------------------------------------------------------------------
# Metal block. The excess-field unknowns m = (η_e, g_nI, g_q1, g_53, ln n_c) of `_chem_resid_comp`
# are explicit mean-field quantities of the metal stage distribution. For a given H/He state w4 = (z1..z4)
# they solve the 5 residuals R[5:9] = 0 ("slaved" metal fields, `_solve_metal_fields`). The solver first
# solves the METAL-FREE H/He system (same unknowns, seeds and iterations as Z = 0), then adds the metals
# to every converged H/He state (`_add_metals`): slaved fields as start, then the full 9-unknown Newton.
# A trace metal therefore starts at (and stays on) the metal-free solution, and a poor ideal-Saha start
# for the metal fields can no longer pull the H/He unknowns off the root.
# ------------------------------------------------------------------------------

"""Start for the metal fields at fixed `w4`: 1-D monotone (Illinois regula falsi) root for `η_e = μ_e/kT` (electron
neutrality of H/He + metal stages, ideal stage energies), then Picard relaxation of the Coulomb shifts."""
function _metal_fields_start(w4::AbstractVector{Float64}, T::Float64, comp::GasComp{Float64};
                             pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                             par::HSPar = DEFAULT_HSPAR)
    nH2, nH, nHp, nHe, nHep, nHepp, _, ln_ne_hh =
        _unpack_z_full(w4, comp.nH_tot, comp.nHe_tot, -1.0e6, comp.has_H, comp.has_He, false)
    Rm(m) = _chem_resid_comp(vcat(w4, m), T, comp; pairs, coulomb, hs, par)[5:9]
    return _metal_fields_start_core(Rm, T, comp, ln_ne_hh, nHp + nHep + 2.0 * nHepp, nH, nH2, nHe, nHep, pairs)
end

"""Shared body of `_metal_fields_start` for any 5-vector metal residual `Rm(m)` (`m = (η_e, g_nI, g_q1, g_53,
ln n_c)`): `ln_ne_hh` / `ne_k` are the log and linear H/He electron density, `(nH, nH2, nHe, nHep)` the
neutral/excitation-volume perturbers entering `n_c`."""
function _metal_fields_start_core(Rm, T::Float64, comp::GasComp{Float64}, ln_ne_hh, ne_k, nH, nH2, nHe, nHep,
                                  pairs::Bool)
    function ln_ne_tot(η)
        _, ln_ne_I = eval_metal_stages(comp, T, 0.0, η, 0.0, 0.0, 0.0)
        return ln_ne_I > -9.0e5 ? _lse2(ln_ne_hh, ln_ne_I) : ln_ne_hh
    end
    h(η) = _mue_over_kT(ln_ne_tot(η), T, pairs, Float64) - η     # strictly decreasing in η
    # Illinois regula falsi on [-3000, 3000] (widened geometrically only if extreme degeneracy puts μ_e/kT outside [-3000, 3000]),
    # stopped when the bracket is narrower than 1e-12 max(1, |lo|); h is almost linear (slope -1).
    lo = -3000.0; hi_b = 3000.0
    flo = h(lo); fhi = h(hi_b)
    while fhi > 0.0 && hi_b < 1.0e9
        hi_b *= 4.0
        fhi = h(hi_b)
    end
    while flo < 0.0 && lo > -1.0e9
        lo *= 4.0
        flo = h(lo)
    end
    η0 = lo; side = 0
    for _ in 1:200
        η0 = (lo * fhi - hi_b * flo) / (fhi - flo)
        f0 = h(η0)
        f0 == 0.0 && break
        if f0 > 0.0
            lo = η0; flo = f0
            side == 1 && (fhi *= 0.5)
            side = 1
        else
            hi_b = η0; fhi = f0
            side == -1 && (flo *= 0.5)
            side = -1
        end
        hi_b - lo < 1.0e-12 * max(1.0, abs(lo)) && break
    end
    hi0, _ = eval_metal_stages(comp, T, 0.0, η0, 0.0, 0.0, 0.0)
    ne0  = max(ne_k + hi0.ne_I, 0.0)
    nc0  = max(ne0 + nH + nH2 + nHe + nHep + hi0.n_I, 1.0e-300)
    m = Float64[η0, 0.0, 0.0, 0.0, log(nc0)]
    for _ in 1:4
        R = Rm(m)
        all(isfinite, R) || break
        m[1:4] .-= R[1:4]
    end
    return m
end

"""
Pseudo-transient Newton (switched evolution relaxation) for the metal-field residuals `R[5:9](w4, m) = 0`
from `m0`: steps `-(J + I/Δt)⁻¹ R` with `Δt ← Δt·|R_old|/|R_new|`, i.e. damped Picard relaxation of the
mean-field shifts far from the root and quadratic Newton near it (Δt → ∞). The metal block is a fixed-point
problem whose Jacobian has eigenvalues of both signs far from the root (Coulomb shifts reach 10²–10³ kT in
the pressure-ionized regime), where plain backtracking Newton stalls. Returns `(m, ok)`.
"""
function _metal_fields_newton(w4::AbstractVector{Float64}, T::Float64, comp::GasComp{Float64},
                              m0::Vector{Float64}; pairs::Bool = true, coulomb::Bool = true,
                              hs::Bool = true, par::HSPar = DEFAULT_HSPAR)
    Rm(m) = _chem_resid_comp(vcat(w4, m), T, comp; pairs, coulomb, hs, par)[5:9]
    return _metal_fields_newton(Rm, m0)
end

"""`_metal_fields_newton` for any 5-vector metal residual `Rm(m)`."""
function _metal_fields_newton(Rm, m0::Vector{Float64})
    m = copy(m0)
    cfg = ForwardDiff.JacobianConfig(Rm, m, ForwardDiff.Chunk{5}())
    R = Rm(m)
    all(isfinite, R) || return m, false
    rn = maximum(abs, R)
    Δt = 1.0
    for _ in 1:400
        rn <= 1.0e-12 * max(1.0, maximum(abs, m)) && return m, true
        J = ForwardDiff.jacobian(Rm, m, cfg)
        all(isfinite, J) || return m, false
        δ = try -((J + I / Δt) \ R) catch; return m, false end
        mt = m .+ δ
        Rt = all(isfinite, δ) ? Rm(mt) : fill(NaN, 5)
        if !all(isfinite, Rt)
            Δt *= 0.25
            Δt < 1.0e-12 && return m, false
            continue
        end
        rnt = maximum(abs, Rt)
        Δt = min(Δt * rn / max(rnt, 1.0e-300), 1.0e14)
        m, R, rn = mt, Rt, rnt
    end
    return m, rn <= 1.0e-10 * max(1.0, maximum(abs, m))
end

"""Metal fields slaved to `w4`; warm start `m0` (if any) falls back to a fresh start on failure."""
function _solve_metal_fields(w4::AbstractVector{Float64}, T::Float64, comp::GasComp{Float64},
                             m0::Union{Nothing,Vector{Float64}}; kw...)
    if m0 !== nothing
        m, ok = _metal_fields_newton(w4, T, comp, m0; kw...)
        ok && return m, true
    end
    return _metal_fields_newton(w4, T, comp, _metal_fields_start(w4, T, comp; kw...); kw...)
end

# ------------------------------------------------------------------------------
# Metals at FIXED H/He populations (coupled non-LTE kinetics). In `:primordial_coupled` mode the H/He
# ionization/dissociation state is a kinetic variable, but the metals' ionization stages stay in the SAME
# equilibrium of the SAME `f_total`: the 5 metal-field residuals `R[5:9]` of `_chem_resid_comp` evaluated at the
# kinetic species densities (the Coulomb/excitation-volume shifts see the kinetic n_e plus the metals' own
# electrons, solved self-consistently). `_metal_resid_fixed` shares every term with `_chem_resid_comp`
# through `_chem_shifts`; `_solve_metals_fixed` reuses the start/Newton machinery of `_add_metals`.
# ------------------------------------------------------------------------------

"""Metals-only copy of `comp` (no H, He, neutrons); the abundance type is preserved (Dual-safe)."""
_metals_only(comp::GasComp{S}) where {S} =
    GasComp{S}(zero(S), zero(S), zero(S), false, false, comp.has_metals, comp.metals)

"""Metals-only `GasComp` of a `NucNet` abundance vector (all `Z > 2` species; H/He come from the kinetics)."""
metal_comp_from_nuc(ρ, Y_nuc::AbstractVector, Z_vec::AbstractVector{Float64}, A_vec::AbstractVector{Float64}) =
    _metals_only(_comp_from_nuc(ρ, Y_nuc, Z_vec, A_vec))

"""Metals-only `GasComp` of the solar-scaled C:N:O mix of metal mass fraction `Z` (as `eos_lte(...; Z)`)."""
metal_comp_from_z(ρ, Z::Float64) = _metals_only(_comp_from_xyz(ρ, 0.0, 0.0, Z))

"""Residual `R[5:9](m)` as a stack `NTuple{5,ET}` (zero heap allocations) at FIXED H/He species `sp` and `ne_k`."""
@inline function _metal_resid_tup(m::NTuple{5,TM}, T, mcomp::GasComp{TC}, sp::NTuple{6,TS}, ne_k;
                                  pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                                  par::HSPar = DEFAULT_HSPAR) where {TM,TC,TS}
    nH2, nH, nHp, nHe, nHep, nHepp = sp
    ET = promote_type(TM, typeof(T), TC, TS, typeof(ne_k), Float64)
    hi, ln_ne_I = eval_metal_stages(mcomp, T, exp(m[5]), m[1], m[2], m[3], m[4])
    ln_ne_hh = pval(ne_k) > 0.0 ? convert(ET, log(ne_k)) : convert(ET, -1.0e6)
    ln_ne = pval(ln_ne_I) > -9.0e5 ? (pval(ne_k) > 0.0 ? convert(ET, _lse2(ln_ne_hh, ln_ne_I)) : convert(ET, ln_ne_I)) : ln_ne_hh
    sh = _chem_shifts(T, nH2, nH, nHp, nHe, nHep, nHepp, ne_k, ln_ne, hi, true, false,
                      pairs, coulomb, hs, par, ET)
    r5, r6, r7, r8, r9 = _metal_field_resid(m[1], m[2], m[3], m[4], m[5], sh)
    return (convert(ET, r5), convert(ET, r6), convert(ET, r7), convert(ET, r8), convert(ET, r9))
end

"""Residual `R[5:9](m)` of the metal fields `m = (η_e, g_nI, g_q1, g_53, ln n_c)` at FIXED H/He species `sp =
(nH2, nH, nHp, nHe, nHep, nHepp)` and kinetic electron density `ne_k`; identical terms to `_chem_resid_comp`."""
@noinline function _metal_resid_fixed(m, T, mcomp::GasComp{TC}, sp, ne_k;
                            pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                            par::HSPar = DEFAULT_HSPAR) where {TC}
    sp_t = (sp[1], sp[2], sp[3], sp[4], sp[5], sp[6])
    m_t  = (m[1], m[2], m[3], m[4], m[5])
    r5, r6, r7, r8, r9 = _metal_resid_tup(m_t, T, mcomp, sp_t, ne_k; pairs, coulomb, hs, par)
    ET = typeof(r5)
    return ET[r5, r6, r7, r8, r9]
end

# Innermost ForwardDiff tag (every other tag precedes it) of the 5x5 metal-field Jacobian
struct _MetalFieldTag end
ForwardDiff.:≺(::Type{T}, ::Type{_MetalFieldTag}) where {T} = true
ForwardDiff.:≺(::Type{_MetalFieldTag}, ::Type{T}) where {T} = false
ForwardDiff.:≺(::Type{_MetalFieldTag}, ::Type{_MetalFieldTag}) = false

struct _MetalLin5WS{V}
    A::Matrix{V}
    A_lu::Matrix{V}
    piv::Vector{Int}
    X::Matrix{V}
    _MetalLin5WS{V}() where {V} = new{V}(Matrix{V}(undef, 5, 5), Matrix{V}(undef, 5, 5), Vector{Int}(undef, 5), Matrix{V}(undef, 5, 8))
end

const _SLOT_METAL_LIN5 = [Dict{DataType,Any}() for _ in 1:TITAN_MAX_SLOTS]
@inline function _get_metal_lin5(::Type{V}) where {V}
    s = titan_slot()
    d = s > 0 ? (@inbounds _SLOT_METAL_LIN5[s]) :
        get!(() -> Dict{DataType,Any}(), task_local_storage(), :titan_metal_lin5)::Dict{DataType,Any}
    ws = get(d, V, nothing)
    if ws === nothing
        ws = _MetalLin5WS{V}()
        d[V] = ws
    end
    return ws::_MetalLin5WS{V}
end

@inline function _seed_mf5(m::NTuple{5,V}) where {V}
    z = zero(V); o = one(V)
    D5 = ForwardDiff.Dual{_MetalFieldTag,V,5}
    return (
        D5(m[1], ForwardDiff.Partials{5,V}((o, z, z, z, z))),
        D5(m[2], ForwardDiff.Partials{5,V}((z, o, z, z, z))),
        D5(m[3], ForwardDiff.Partials{5,V}((z, z, o, z, z))),
        D5(m[4], ForwardDiff.Partials{5,V}((z, z, z, o, z))),
        D5(m[5], ForwardDiff.Partials{5,V}((z, z, z, z, o))),
    )
end

@inline function _lu5_factor!(A::Matrix{V}, piv::Vector{Int}) where {V}
    @inbounds for j in 1:5
        ip = j
        amax = abs(Float64(pval(A[j, j])))
        for i in (j + 1):5
            a = abs(Float64(pval(A[i, j])))
            if a > amax
                amax = a; ip = i
            end
        end
        piv[j] = ip
        if ip != j
            for c in 1:5
                A[j, c], A[ip, c] = A[ip, c], A[j, c]
            end
        end
        d = A[j, j]
        pvd = Float64(pval(d))
        (pvd == 0.0 || !isfinite(pvd)) && return false
        inv_d = one(V) / d
        for i in (j + 1):5
            A[i, j] *= inv_d
        end
        for c in (j + 1):5
            ajc = A[j, c]
            for i in (j + 1):5
                A[i, c] -= A[i, j] * ajc
            end
        end
    end
    return true
end

@inline function _lu5_solve_cols!(X::Matrix{V}, A::Matrix{V}, piv::Vector{Int}, ncols::Int) where {V}
    @inbounds for col in 1:ncols
        for j in 1:5
            ip = piv[j]
            if ip != j
                X[j, col], X[ip, col] = X[ip, col], X[j, col]
            end
        end
        for j in 1:5
            xj = X[j, col]
            for i in (j + 1):5
                X[i, col] -= A[i, j] * xj
            end
        end
        for j in 5:-1:1
            s = X[j, col]
            for c in (j + 1):5
                s -= A[j, c] * X[c, col]
            end
            X[j, col] = s / A[j, j]
        end
    end
    return X
end

@inline _tup5_allfinite(t::NTuple{5,Float64}) =
    isfinite(t[1]) && isfinite(t[2]) && isfinite(t[3]) && isfinite(t[4]) && isfinite(t[5])
@inline _tup5_maxabs(t::NTuple{5,Float64}) =
    max(abs(t[1]), abs(t[2]), abs(t[3]), abs(t[4]), abs(t[5]))

function _metal_fields_start_tup(T::Float64, comp::GasComp{Float64}, sp::NTuple{6,Float64}, ne_k::Float64,
                                 pairs::Bool, coulomb::Bool, hs::Bool, par::HSPar)
    nH2, nH, _, nHe, nHep, _ = sp
    ln_ne_hh = ne_k > 0.0 ? log(ne_k) : -1.0e6
    function h(η::Float64)
        _, ln_ne_I = eval_metal_stages(comp, T, 0.0, η, 0.0, 0.0, 0.0)
        lne = ln_ne_I > -9.0e5 ? _lse2(ln_ne_hh, ln_ne_I) : ln_ne_hh
        return _mue_over_kT(lne, T, pairs, Float64) - η
    end
    lo = -3000.0; hi_b = 3000.0
    flo = h(lo); fhi = h(hi_b)
    while fhi > 0.0 && hi_b < 1.0e9
        hi_b *= 4.0; fhi = h(hi_b)
    end
    while flo < 0.0 && lo > -1.0e9
        lo *= 4.0; flo = h(lo)
    end
    η0 = lo; side = 0
    for _ in 1:200
        η0 = (lo * fhi - hi_b * flo) / (fhi - flo)
        f0 = h(η0)
        f0 == 0.0 && break
        if f0 > 0.0
            lo = η0; flo = f0
            side == 1 && (fhi *= 0.5)
            side = 1
        else
            hi_b = η0; fhi = f0
            side == -1 && (flo *= 0.5)
            side = -1
        end
        hi_b - lo < 1.0e-12 * max(1.0, abs(lo)) && break
    end
    hi0, _ = eval_metal_stages(comp, T, 0.0, η0, 0.0, 0.0, 0.0)
    ne0 = max(ne_k + hi0.ne_I, 0.0)
    nc0 = max(ne0 + nH + nH2 + nHe + nHep + hi0.n_I, 1.0e-300)
    m = (η0, 0.0, 0.0, 0.0, log(nc0))
    for _ in 1:4
        R = _metal_resid_tup(m, T, comp, sp, ne_k; pairs, coulomb, hs, par)
        _tup5_allfinite(R) || break
        m = (m[1] - R[1], m[2] - R[2], m[3] - R[3], m[4] - R[4], m[5])
    end
    return m
end

function _metal_fields_newton_tup(T::Float64, comp::GasComp{Float64}, sp::NTuple{6,Float64}, ne_k::Float64,
                                  m0::NTuple{5,Float64}, pairs::Bool, coulomb::Bool, hs::Bool, par::HSPar;
                                  max_iter::Int = 400)
    ws = _get_metal_lin5(Float64)
    A, A_lu, piv, X = ws.A, ws.A_lu, ws.piv, ws.X
    m = m0
    R = _metal_resid_tup(m, T, comp, sp, ne_k; pairs, coulomb, hs, par)
    _tup5_allfinite(R) || return m, false, Inf
    rn = _tup5_maxabs(R)
    rn == 0.0 && return m, true, 0.0
    Δt = rn < 1.0e-2 ? 1.0e14 : 1.0
    for it in 1:max_iter
        m_sc = max(1.0, _tup5_maxabs(m))
        (it > 1 && rn <= 1.0e-15) && return m, true, rn
        RD = _metal_resid_tup(_seed_mf5(m), T, comp, sp, ne_k; pairs, coulomb, hs, par)
        ok_j = true
        @inbounds for i in 1:5
            p = ForwardDiff.partials(RD[i])
            for j in 1:5
                v = p[j]
                isfinite(v) || (ok_j = false)
                A[i, j] = v
            end
        end
        ok_j || return m, false, rn
        while true
            inv_dt = Δt >= 1.0e13 ? 0.0 : (1.0 / Δt)
            @inbounds for j in 1:5, i in 1:5
                A_lu[i, j] = A[i, j] + (i == j ? inv_dt : 0.0)
            end
            if !_lu5_factor!(A_lu, piv)
                Δt = Δt > 1.0 ? 1.0 : (0.25 * Δt)
                Δt < 1.0e-12 && return m, false, rn
                continue
            end
            @inbounds for i in 1:5
                X[i, 1] = -R[i]
            end
            _lu5_solve_cols!(X, A_lu, piv, 1)
            dx_max = @inbounds max(abs(X[1, 1]), abs(X[2, 1]), abs(X[3, 1]), abs(X[4, 1]), abs(X[5, 1]))
            mt = @inbounds (m[1] + X[1, 1], m[2] + X[2, 1], m[3] + X[3, 1], m[4] + X[4, 1], m[5] + X[5, 1])
            Rt = _tup5_allfinite(mt) ? _metal_resid_tup(mt, T, comp, sp, ne_k; pairs, coulomb, hs, par) : (NaN, NaN, NaN, NaN, NaN)
            if !_tup5_allfinite(Rt)
                Δt = Δt > 1.0 ? 1.0 : (0.25 * Δt)
                Δt < 1.0e-12 && return m, false, rn
                continue
            end
            rnt = _tup5_maxabs(Rt)
            if Δt > 1.0 && rnt > max(rn, 1.0e-12 * m_sc)
                Δt = 1.0
                continue
            end
            if rnt <= rn || Δt <= 1.0
                Δt = min(max(Δt, 1.0) * rn / max(rnt, 1.0e-300), 1.0e14)
                m, R, rn = mt, Rt, rnt
            end
            if dx_max <= 1.0e-15 && rn <= 1.0e-12 * m_sc
                return m, true, rn
            end
            break
        end
    end
    return m, (rn <= 1.0e-10 * max(1.0, _tup5_maxabs(m))), rn
end

function _solve_metals_fixed_tup(mcomp::GasComp{Float64}, T::Float64, sp::NTuple{6,Float64}, ne_k::Float64;
                                 pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                                 par::HSPar = DEFAULT_HSPAR,
                                 m_warm::Union{Nothing,NTuple{5,Float64}} = nothing)
    if m_warm !== nothing && _tup5_allfinite(m_warm)
        mw, okw, rnw = _metal_fields_newton_tup(T, mcomp, sp, ne_k, m_warm, pairs, coulomb, hs, par; max_iter = 40)
        okw && return mw, true, rnw
    end
    m_s = _metal_fields_start_tup(T, mcomp, sp, ne_k, pairs, coulomb, hs, par)
    m, ok, rn = _metal_fields_newton_tup(T, mcomp, sp, ne_k, m_s, pairs, coulomb, hs, par)
    ok && return m, true, rn

    nH2, nH, nHp, nHe, nHep, nHepp = sp
    best_m = m; best_ok = false; best_f = Inf
    nHt = nH + 2.0 * nH2 + nHp
    nHet = nHe + nHep + nHepp
    ne_full = 0.0; nm_full = 0.0
    @inbounds for (md, _, n) in mcomp.metals
        ne_full += md.Z * n
        nm_full += n
    end
    ne_full += nHt + 2.0 * nHet
    nc_full = ne_full + nHt + nHet + nm_full
    for frac in (1.0, 0.5)
        base_m = _tup5_allfinite(m) ? m : m_s
        ms = (base_m[1], base_m[2], base_m[3], base_m[4], log(max(frac * nc_full, 1.0e-300)))
        for _ in 1:6
            R = _metal_resid_tup(ms, T, mcomp, sp, ne_k; pairs, coulomb, hs, par)
            _tup5_allfinite(R) || break
            ms = (ms[1] - R[1], ms[2] - R[2], ms[3] - R[3], ms[4] - R[4], ms[5])
        end
        mc, okc, _ = _metal_fields_newton_tup(T, mcomp, sp, ne_k, ms, pairs, coulomb, hs, par)
        if okc && _tup5_allfinite(mc)
            hi = eval_metal_stages(mcomp, T, exp(mc[5]), mc[1], mc[2], mc[3], mc[4])[1]
            f = f_total(T, nH2, nH, nHp, nHe, nHep, nHepp; hi, pairs, coulomb, hs, par)
            if !best_ok || f < best_f
                best_m = mc; best_ok = true; best_f = f
            end
        end
    end
    for (md, mg, n) in mcomp.metals
        cj = GasComp{Float64}(0.0, 0.0, 0.0, false, false, true, _single_metal_list(md, mg, n))
        m1_s = _metal_fields_start_tup(T, cj, sp, ne_k, pairs, coulomb, hs, par)
        m1, ok1, _ = _metal_fields_newton_tup(T, cj, sp, ne_k, m1_s, pairs, coulomb, hs, par)
        ok1 || continue
        mc, okc, _ = _metal_fields_newton_tup(T, mcomp, sp, ne_k, m1, pairs, coulomb, hs, par)
        if okc && _tup5_allfinite(mc)
            hi = eval_metal_stages(mcomp, T, exp(mc[5]), mc[1], mc[2], mc[3], mc[4])[1]
            f = f_total(T, nH2, nH, nHp, nHe, nHep, nHepp; hi, pairs, coulomb, hs, par)
            if !best_ok || f < best_f
                best_m = mc; best_ok = true; best_f = f
            end
        end
    end
    rn_b = _tup5_maxabs(_metal_resid_tup(best_m, T, mcomp, sp, ne_k; pairs, coulomb, hs, par))
    return best_m, best_ok, rn_b
end

"""Fixed-H/He metal fields (Float64): returns `(Vector{Float64}, ok, rnorm)` for legacy callers."""
function _solve_metals_fixed(mcomp::GasComp{Float64}, T::Float64, sp::NTuple{6,Float64}, ne_k::Float64;
                             pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                             par::HSPar = DEFAULT_HSPAR)
    mt, ok, rn = _solve_metals_fixed_tup(mcomp, T, sp, ne_k; pairs, coulomb, hs, par)
    return Float64[mt[1], mt[2], mt[3], mt[4], mt[5]], ok, rn
end

"""
    metal_ions_fixed_hhe(ρ, T, nH2, nH, nHp, nHe, nHep, nHepp, ne_k, mcomp; pairs, coulomb, hs, par) -> HeavyIons

Multi-stage metal moments (`HeavyIons`: `n_I, n_I_ion, ne_I, S53_I, v_ub_I, f_id_I, e_ion_I`) of the metals in
`mcomp` (`metal_comp_from_nuc` / `metal_comp_from_z`) in equilibrium at temperature `T` and the GIVEN H/He
populations `(nH2 … nHepp)` with kinetic electron density `ne_k`; the metals' own electrons and the Coulomb /
excitation-volume shifts are solved self-consistently by the same metal-field residual as the LTE EOS. The
returned moments plug directly into `eos_nonlte_dens(…; hi)`.

`ForwardDiff.Dual`-generic in every argument, at any nesting depth, through the exact Implicit Function Theorem lift
of the 5 metal fields (`_metal_fields_lift`, applied one Dual layer at a time; exact zero-partial fast path). Throws `EOSConvergenceError` when the
metal block does not converge (a step rejection).
"""
# Task-local exact-bit memo for `metal_ions_fixed_hhe` (eliminates redundant Float64 nonlinear solves and
# 1st-order Dual{8} lifts across the 4-5 outer chunks of `lresp_hessian` and color passes of `assemble_band!`).
struct _MetalBatchOuterTag end
struct _MetalBatchInnerTag end
ForwardDiff.:≺(::Type{_MetalBatchOuterTag}, ::Type{_MetalBatchInnerTag}) = true
ForwardDiff.:≺(::Type{_MetalBatchInnerTag}, ::Type{_MetalBatchOuterTag}) = false
ForwardDiff.:≺(::Type{_MetalBatchOuterTag}, ::Type{_MetalBatchOuterTag}) = false
ForwardDiff.:≺(::Type{_MetalBatchInnerTag}, ::Type{_MetalBatchInnerTag}) = false

const _MetalBatchDual1   = ForwardDiff.Dual{_MetalBatchOuterTag,Float64,1}
const _MetalBatchDual8   = ForwardDiff.Dual{_MetalBatchOuterTag,Float64,8}
const _MetalNestedDual14 = ForwardDiff.Dual{_MetalBatchInnerTag,_MetalBatchDual1,4}

mutable struct _MetalTypedSlot{S}
    valid::Bool
    T::S
    sp::NTuple{6,S}
    ne::S
    nm::Int
    n_S::Vector{S}
    flags::Tuple{Bool,Bool,Bool,HSPar}
    m_tup::NTuple{5,S}
    hi::HeavyIons{S}
    lu_valid::Bool
    lu_A::Matrix{S}
    lu_piv::Vector{Int}
end
function _MetalTypedSlot{S}() where {S}
    z = zero(S)
    _MetalTypedSlot{S}(
        false, z, (z, z, z, z, z, z), z, 0,
        Vector{S}(undef, _MAX_COMP_METALS), (true, true, true, DEFAULT_HSPAR),
        (z, z, z, z, z), empty_heavy_ions(S),
        false, Matrix{S}(undef, 5, 5), Vector{Int}(undef, 5)
    )
end

const _METAL_PRIMAL_CACHE_N = 2048  # power of 2: holds 300+ zones with 2-way linear probing without eviction
const _METAL_WARM_BUCKETS   = 64

mutable struct _MetalPrimalSlot
    valid::Bool
    Tf::Float64
    spf::NTuple{6,Float64}
    nekf::Float64
    flags::Tuple{Bool,Bool,Bool,HSPar}
    nm::Int
    z_ids::NTuple{20,UInt8}
    n_vals::NTuple{20,Float64}
    m_tup::NTuple{5,Float64}
    hi_f::HeavyIons{Float64}
    lu_valid::Bool
    lu_A::Matrix{Float64}
    lu_piv::Vector{Int}
    jhi_valid::Bool
    J_hi::Matrix{Float64}
end
_MetalPrimalSlot() = _MetalPrimalSlot(
    false, NaN, (0.0, 0.0, 0.0, 0.0, 0.0, 0.0), NaN,
    (true, true, true, DEFAULT_HSPAR), 0,
    ntuple(_ -> UInt8(0), Val(20)), ntuple(_ -> 0.0, Val(20)),
    (0.0, 0.0, 0.0, 0.0, 0.0), empty_heavy_ions(Float64),
    false, Matrix{Float64}(undef, 5, 5), Vector{Int}(undef, 5),
    false, Matrix{Float64}(undef, 7, 8 + _MAX_COMP_METALS)
)

mutable struct _MetalFixedMemo
    primal_slots::Vector{_MetalPrimalSlot}
    warm_valid::Vector{Bool}
    warm_m::Vector{NTuple{5,Float64}}
    cur_slot::Int
    P7_buf::Matrix{Float64}
    P_out::Matrix{Float64}
    P_in::Matrix{Float64}
    P_mix::Array{Float64,3}
    act_buf1::Vector{Int}
    act_buf2::Vector{Int}
    d1_slots::Dict{DataType,Any}
    do_slots::Dict{DataType,Any}
end
_MetalFixedMemo() = _MetalFixedMemo(
    [_MetalPrimalSlot() for _ in 1:_METAL_PRIMAL_CACHE_N],
    fill(false, _METAL_WARM_BUCKETS),
    fill((0.0, 0.0, 0.0, 0.0, 0.0), _METAL_WARM_BUCKETS),
    1,
    zeros(Float64, 7, 64),
    zeros(Float64, 7, 16),
    zeros(Float64, 7, 32),
    zeros(Float64, 7, 16, 32),
    Vector{Int}(undef, 64),
    Vector{Int}(undef, 64),
    Dict{DataType,Any}(), Dict{DataType,Any}()
)

@inline function _get_metal_slot(d::Dict{DataType,Any}, ::Type{S}) where {S}
    sl = get(d, S, nothing)
    if sl === nothing
        sl = _MetalTypedSlot{S}()
        d[S] = sl
    end
    return sl::_MetalTypedSlot{S}
end

const _SLOT_METAL_MEMO = [_MetalFixedMemo() for _ in 1:TITAN_MAX_SLOTS]

@inline function _get_metal_memo()
    s = titan_slot()
    s > 0 && return @inbounds _SLOT_METAL_MEMO[s]
    tls = task_local_storage()
    m = get(tls, :titan_metal_fixed_memo, nothing)
    if m === nothing
        m = _MetalFixedMemo()
        tls[:titan_metal_fixed_memo] = m
    end
    return m::_MetalFixedMemo
end

@inline function _metal_primal_idx(Tf::Float64, spf::NTuple{6,Float64}, nekf::Float64, n1::Float64)::Int
    h = reinterpret(UInt64, Tf)
    h = (h * 0x9e3779b97f4a7c15) ⊻ reinterpret(UInt64, nekf)
    h = (h * 0x9e3779b97f4a7c15) ⊻ reinterpret(UInt64, spf[2] + spf[3])
    h = (h * 0x9e3779b97f4a7c15) ⊻ reinterpret(UInt64, n1)
    return Int(((h >> 32) ⊻ h) & UInt64(_METAL_PRIMAL_CACHE_N - 1)) + 1
end

@inline function _metal_warm_bucket(Tf::Float64, nekf::Float64, n1::Float64)::Int
    xT = (log10(max(Tf, 1.0)) - 1.5) * 1.2
    xN = (log10(max(nekf + n1, 1.0e-20)) + 15.0) * 0.22
    bT = isfinite(xT) ? floor(Int, clamp(xT, 0.0, 7.0)) : 7
    bN = isfinite(xN) ? floor(Int, clamp(xN, 0.0, 7.0)) : 7
    return bT * 8 + bN + 1
end
