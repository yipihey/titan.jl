"""
Implicit 1D ALE radiation-hydrodynamics residual evaluator for Titan.jl v2.

All physics coupled directly inside the Newton-Krylov rows (zero operator splitting,
zero global state, zero ENV switches, strictly 1-level ForwardDiff):
- Strictly positive unknowns `(ρ, T, E_g, x_chem, Y_nuc)` via exponential / `posmap` /
  element-conserving simplex coordinates (zero floors on `ρ, T, x_chem`; configurable
  IEEE-754 `underflow_guard = 1e-250` on `E_g, Y_nuc` verified bit-invariant across `100×`).
- Unified EOS dispatch (`:ideal`, `:free_energy` LTE via `FreeEnergyEOS.eos_lte_nuc` /
  primordial `Z=0` `LteCache`, and `:primordial_coupled` non-LTE via
  `FreeEnergyEOS.eos_nonlte_dens` + runtime CR atom).
- Implicit nuclear burning (`NucNet.network_rates!`) in Newton rows `idx_Y(L, 1..19)`
  coupled directly to `src_nuc` in the gas energy row `L.it`, plus Itoh+96 neutrinos.
- Implicit Time-Dependent Convection (`TDC`) with `C∞` smoothed Fischer–Burmeister
  complementarity, `LinearResponse` species linear-response thermodynamics in
  `:primordial_coupled` mode (via 1st-order AD + central FD Dual lift), multigroup
  Rosseland-weighted radiative eddy losses, turbulent pressure `P_turb`, convective
  enthalpy flux `F_conv`, telescoping gas–turbulence exchange `Q_gas`, and telescoping
  implicit turbulent mixing fluxes directly in the `x_chem` and `Y_nuc` continuity rows.
- Compatible internal-energy gas row (`ECOMPAT`) + lab-frame radiation energy rows in
  all groups `g = 1 .. ngroups`.
"""
module Residuals

using ForwardDiff
using ForwardDiff: value
using ..Constants: C_LIGHT, K_BOLTZ, M_H, M_HE, A_RAD, SIGMA_SB, N_AVOG
using ..Config: TitanConfig
using ..State: SimState, SimWorkspace, n_coupled_species, n_coupled_nuc
using ..MeshMotion: is_spherical, face_area, zone_volume, vanleer_face, upwind_face
using ..Gravity: grav_accel, ExternalHalo, halo_mass
using ..BezierVEF: bezier_eddfac!
using ..MultigroupRad: planck_group_fracs!, planck_dB_group_fracs!, vefq, interface_chi, flux_tie_weight,
                       electron_conduction_flux, inv_kappa_cond
using ..FermiDirac: pval, electron_pe_derivs
using ..FreeEnergyEOS: eos_nonlte_dens, eos_lte_nuc, EosLteNucPrecomp, precomp_eos_lte_nuc,
                       thermo_from_up, HI_DATA, HEI_DATA, HEII_DATA, lnZ_atom, DEFAULT_HSPAR,
                       metal_comp_from_nuc, metal_comp_from_z, metal_ions_fixed_hhe, delta_mu_ex_7
using ..LteCache: LTETable, get_lte_table, lte_eos
using ..NucNet: NS as NNUC_NS, ZZ as NUC_ZZ, AA as NUC_AA, I_P, I_HE4,
                ye_of, z2y_of, network_rates!, eps_nuc
using ..Neutrinos: eps_nu
using ..HighTOpacity: high_t_kappas, stellar_z0_kappas, kappa_cond_comp, CRHO0, CRHO_TOP, CT0, CT_TOP
using ..ModelAtom: solve_cr_triplet
using ..H2Levels: h2_cooling_analytic
using ..PrimordialNet: I_HP, I_H2, I_HEP, I_HEPP, I_DP, I_HD,
                       get_photo_table, unpack_species_softmax, species_densities,
                       equilibrium_constants, primordial_rhs, hd_cooling
using ..MultigroupOpacity: get_opacity_table, eval_multigroup_opacity!, vef_source
using ..LyaPressure: lya_sigma0_av, lya_escape_prob
using ..TDC: TDCPar, TDCGeom, TDCBack, fb_smooth, blob_sup, tdc_ay, tdc_flux,
             tdc_pturb, tdc_F!, tdc_exchange, tdc_gas_exchange
using ..LinearResponse: lresp, lresp_frozen, lresp_eval_lifted, fe_conv_thermo, LRespCache, LRespEntry, lresp_base!, lresp_lookup, lresp_nlookup, lresp_nstore!
import ..LinearResponse: lresp_aux

"""
    _sqrt_nn(x)

`sqrt(max(x, 0))` with a finite derivative: for `x > 0` the same `sqrt(x)`; for `x <= 0` the exact value 0 with
all-zero partials (the derivative of `max(x, 0)` there is 0; AD of `sqrt(max(x, zero(x)))` instead gives
`0 * Inf = NaN` partials with a finite value, e.g. the sound speed of a zone with Γ₁ < 0).  Value-identical to
`sqrt(max(x, zero(x)))` for every `x`.
"""
@inline _sqrt_nn(x) = pval(x) > 0.0 ? sqrt(x) : zero(x)

"""
    _log_nn(x)

`log(x)` that returns a NaN (value and partials) instead of throwing `DomainError` for `x < 0`; identical to
`log(x)` for `x >= 0`.  A residual evaluated on a Newton trial state with a negative zone pressure then yields a
non-finite value, which the line search of `newton_solve!` rejects (`all(isfinite, R_try)`), the same way
`TDC._sqrtd` marks an unphysical buoyancy argument.  No argument is clamped.
"""
@inline _log_nn(x) = pval(x) >= 0.0 ? log(x) : x * NaN

"""Explicit boundary-condition specification (no global COMMON BC flags)."""
Base.@kwdef struct BoundarySpec
    inner_kind::Symbol   = :wall      # :wall, :piston, :inflow
    outer_kind::Symbol   = :wall      # :wall, :free, :inflow, :constant_p
    u_inner::Float64     = 0.0        # piston / inflow velocity at j = 1 [cm s⁻¹]
    u_outer::Float64     = 0.0        # inflow velocity at j = nz + 1 [cm s⁻¹]
    rho_outer::Float64   = 0.0        # inflow density at outer boundary [g cm⁻³]
    T_outer::Float64     = 0.0        # inflow temperature at outer boundary [K]
    p_outer::Float64     = 0.0        # external pressure for :free / :constant_p
    rad_inner::Symbol    = :reflect   # :reflect (F = 0), :incident, or :flux (F_g = (L_rad_inner/A_1)*b_g(T_rad_inner))
    rad_outer::Symbol    = :cmb       # :cmb (F = c g_out (E - E_cmb)), :reflect (F = 0), :marshak
    T_rad_inner::Float64 = 0.0        # incident/spectral temperature at inner boundary if :incident or :flux
    L_rad_inner::Float64 = 0.0        # total inner radiative luminosity [erg s⁻¹] if rad_inner == :flux
    T_rad_outer::Float64 = -1.0       # if < 0, uses cfg.radiation.t_cmb
    ext_halo::Union{Nothing,ExternalHalo} = nothing # optional static spherical DM halo
end

"""Equation index layout within each block `b ∈ 1 .. nz + 1`."""
struct EqLayout
    neqn::Int
    ng::Int
    ns::Int    # coupled implicit chemical species (0, 4, or 6)
    ny::Int    # coupled implicit nuclear isotopes (0 or 19)
    ir::Int
    im::Int
    iu::Int
    id::Int
    it::Int
    iE0::Int   # group g energy is iE0 + 2g - 1
    iF0::Int   # group g flux   is iF0 + 2g
    ix0::Int   # chemical species s is ix0 + s (s = 1..ns)
    iy0::Int   # nuclear isotope i is iy0 + i (i = 1..ny)
    iw::Int    # TDC turbulent velocity w (0 if convection disabled)
end

function EqLayout(cfg::TitanConfig)
    ng  = cfg.radiation.enabled ? cfg.radiation.ngroups : 0
    ns  = n_coupled_species(cfg)
    ny  = n_coupled_nuc(cfg)
    ix0 = 5 + 2 * ng
    iy0 = ix0 + ns
    n   = iy0 + ny
    iw  = 0
    if cfg.convection.enabled
        n += 1
        iw = n
    end
    return EqLayout(n, ng, ns, ny, 1, 2, 3, 4, 5, 5, 5, ix0, iy0, iw)
end

@inline idx_E(L::EqLayout, g::Int) = L.iE0 + 2 * g - 1
@inline idx_F(L::EqLayout, g::Int) = L.iE0 + 2 * g
@inline idx_x(L::EqLayout, s::Int) = L.ix0 + s
@inline idx_Y(L::EqLayout, i::Int) = L.iy0 + i

"""Dimensionless column scales for the Newton correction vector `δ` (length `neqn * (nz + 1)`)."""
struct NewtonScales
    s_r::Vector{Float64}
    s_m::Vector{Float64}
    s_u::Vector{Float64}
    s_F::Matrix{Float64}
    s_w::Vector{Float64}
end

# --- Unified EOS & Opacity dispatch ---------------------------------------------------------------

"""
    av_stress(h, rk, rp, uk, up, uork, d, cs, Ak, Ap, dV, sph) -> (qf, dudr)

TITAN artificial viscous stress of one zone (tensor form, popiii-proto `julia/TitanResidFast.jl` lines 1585-1598, production
mode AVZONE = 2, AVTENSION = 0; the Fortran `viscous` form of `TitanResid.jl` 202-213 with these two options), all inputs θ-stage values; per unit steradian rows in proto, here with physical `A`, `dV`:

    dudr = (up-uk)/(rp-rk) - (μ/4)(up/rp + uork)            (μ = 2 spherical, 0 planar; uork = u_k/r_k or its centre limit)
    ql   = av_zone (rp-rk)                                   (proto AVZONE = 2)
    div  = (Ap up - Ak uk)/dV ;  qv = (div < 0 && dudr < 0) ? div : 0   (proto AVTENSION = 0; continuous because qf ∝ dudr)
    qm   = ql (cq1 cs - cq2 ql qv)
    qf   = -cqvis ρ qm dudr

Viscous heating = -qf·dudr·(volume factor) = cqvis ρ qm dudr² (…) ≥ 0 by construction: qm ≥ 0 since cq1, cq2, cqvis, cs ≥ 0 and qv ≤ 0.
The energy-row term is qf·(vhi - vlo) with vhi - vlo = 4π r̄² Δr dudr (spherical, exact identity), the compatible form.
Tensor form (Tscharnuter–Winkler) as implemented in TITAN, Gehmeyr & Mihalas 1994, Physica D 77, 320
(1994PhyD...77..320G). The popiii-proto source names the form "Tscharnuter–Winkler" without a year or journal, so none is
quoted here.
"""
@inline function av_stress(h, rk, rp, uk, up, uork, d, cs, Ak, Ap, dV, sph::Bool; frozen::Union{Nothing,Bool} = nothing)
    dudr = sph ? (up - uk) / (rp - rk) - 0.5 * (up / rp + uork) : (up - uk) / (rp - rk)
    ql   = h.av_zone * (rp - rk)
    div  = (Ap * up - Ak * uk) / dV
    active = frozen === nothing ? (value(div) < 0.0 && value(dudr) < 0.0) : frozen
    qv   = active ? div : zero(div)
    qm   = ql * (h.cq1 * cs - h.cq2 * ql * qv)
    return -h.cqvis * d * qm * dudr, dudr, active
end

# TEST-ONLY hooks (no production setter; only test_production_gates sets them).  Honoured for Float64 residual evaluations only
# (the FD ladder of nkcheck), never for the Dual/AD pass:
#   AV_ACTIVE_LOG[]  :: Vector{Vector{Bool}} -> every Float64 residual! appends its per-zone AV active-set indicator (div<0 && dudr<0);
#   AV_FREEZE[]      :: Vector{Bool}          -> the Float64 residual! uses this indicator instead of evaluating it (`frozen` kwarg).
const AV_ACTIVE_LOG = Ref{Union{Nothing,Vector{Vector{Bool}}}}(nothing)
const AV_FREEZE     = Ref{Union{Nothing,Vector{Bool}}}(nothing)

"""Ideal-gas EOS `(p, e_int, cs)` [dyn cm⁻², erg g⁻¹, cm s⁻¹]."""
@inline function ideal_eos(rho, Tgas, cfg::TitanConfig)
    γ = cfg.microphysics.gamma_ideal
    μ = cfg.microphysics.mu_ideal
    Rgas = K_BOLTZ / (μ * M_H)
    p = rho * Rgas * Tgas
    e = Rgas * Tgas / (γ - 1.0)
    cs = sqrt(γ * Rgas * Tgas)
    return (p, e, cs)
end

"""
Metals-only `GasComp` for the coupled non-LTE path, or `nothing` when there are none: all `Z > 2` species of
`Y_nuc` when a `NucNet` vector is supplied, else the solar-scaled C:N:O mix of `Z = 1 - X - Y` (composition
tolerance `1e-12`, the same as config validation of `X + Y = 1`).
"""
@inline function _coupled_metal_comp(rho, cfg::TitanConfig, Y_nuc)
    mc = if Y_nuc !== nothing
        metal_comp_from_nuc(rho, Y_nuc, NUC_ZZ, NUC_AA)
    else
        Zc = 1.0 - cfg.microphysics.x_primordial - cfg.microphysics.y_primordial
        Zc > 1.0e-12 ? metal_comp_from_z(rho, Zc) : nothing
    end
    return (mc === nothing || !mc.has_metals) ? nothing : mc
end

"""
Unified EOS returning `(p [dyn cm⁻²], e_int [erg g⁻¹], cs_est [cm s⁻¹])`.
Dispatches cleanly between:
- `:ideal` ideal gas,
- `:free_energy` + `:primordial_coupled` non-LTE (`FreeEnergyEOS.eos_nonlte_dens` + unified CR atom;
  H/He from the kinetic species, metals in ionization equilibrium of the same `FreeEnergyEOS` at the
  kinetic `n_e` via `metal_ions_fixed_hhe`),
- `:free_energy` LTE: `FreeEnergyEOS.eos_lte_nuc` directly for any nuclear abundance vector
  `Y_nuc` (exact multi-stage NIST/CRC metal ionization inside the ONE free-energy model; zero
  metal gate, zero bare-nuclei shortcut), or primordial `Z = 0` `LteCache.lte_eos` when `Y_nuc === nothing`.
"""
# Diagnostic counters of coupled-zone atom solves issued through `_eval_eos_cr` (Float64 / Dual element type);
# one integer increment per solve (ms each), read by test/test_residual_identity.jl.
const _ATOM_SOLVES_F64  = Ref(0)
const _ATOM_SOLVES_DUAL = Ref(0)

function _eval_eos_cr(rho, Tgas, cfg::TitanConfig;
                      Y_nuc::Union{Nothing,AbstractVector} = nothing,
                      x_chem::Union{Nothing,AbstractVector} = nothing,
                      lte_tab::Union{Nothing,LTETable} = nothing,
                      E_g::Union{Nothing,AbstractVector} = nothing,
                      dr = nothing,
                      N_col_H = nothing, N_col_He1 = nothing, N_col_He2 = nothing,
                      nuc_pre::Union{Nothing,EosLteNucPrecomp} = nothing,
                      nuc_z0::Union{Nothing,Vector{Float64}} = nothing,
                      straight_through::Bool = false)
    if cfg.microphysics.eos == :ideal
        p, u, cs = ideal_eos(rho, Tgas, cfg)
        return (p, u, cs, nothing)
    end
    has_nuc = Y_nuc !== nothing && length(Y_nuc) == NNUC_NS
    # Coupled non-LTE kinetics: H/He populations are kinetic variables; metals (if any) are in ionization
    # equilibrium of the SAME FreeEnergyEOS at the local T and the kinetic n_e (+ their own electrons).
    if cfg.microphysics.kinetics == :primordial_coupled && x_chem !== nothing && length(x_chem) >= 4
        inc_D = cfg.microphysics.include_deuterium && length(x_chem) >= 6
        xDp = inc_D ? x_chem[I_DP] : zero(x_chem[I_HP])
        xHD = inc_D ? x_chem[I_HD] : zero(x_chem[I_HP])
        d = species_densities(rho, cfg.microphysics.x_primordial, cfg.microphysics.y_primordial,
                              x_chem[I_HP], x_chem[I_H2], x_chem[I_HEP], x_chem[I_HEPP];
                              xDp, xHD, include_D = inc_D, straight_through)
        ng_cr = (E_g !== nothing && cfg.radiation.enabled && cfg.radiation.ngroups > 0) ? cfg.radiation.ngroups : 0
        E_cr  = ng_cr > 0 ? E_g : Float64[]
        edges_cr = ng_cr > 0 ? cfg.radiation.edges_ev : Float64[]
        par = DEFAULT_HSPAR
        # Metals at the kinetic H/He state: `hi` carries their stage moments (inactive/empty at Z = 0)
        mcomp = _coupled_metal_comp(rho, cfg, has_nuc ? Y_nuc : nothing)
        hm = mcomp !== nothing
        hi = hm ? metal_ions_fixed_hhe(rho, Tgas, d.nH2, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp, d.ne, mcomp;
                                       par = DEFAULT_HSPAR) : nothing
        ne_c = hm ? d.ne + hi.ne_I : d.ne          # total electron density seen by the atoms
        ne_pos = pval(ne_c) > 0.0 ? ne_c : zero(ne_c)
        nc = hm ? (ne_pos + d.nH + d.nH2 + d.nHe + d.nHep + hi.n_I) : (ne_pos + d.nH + d.nH2 + d.nHe + d.nHep)
        α3_H  = par.α_ub_H^3
        α3_He = par.α_ub_He^3
        eqk = equilibrium_constants(Tgas, d.nH2, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp, ne_c; par)
        # with metals the non-ideal shifts include the heavy-ion Coulomb / excitation-volume terms
        dμ_all = hm ? delta_mu_ex_7(Tgas, d.nH2, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp, ne_c; hi, par) : eqk.dμ
        _, dμ_H, dμ_Hp, dμ_He, dμ_Hep, dμ_Hepp, dμ_e = dμ_all
        dlnZ_H   = lnZ_atom(HI_DATA,   Tgas, nc, α3_H)  - eqk.lnZH_id
        dlnZ_He  = lnZ_atom(HEI_DATA,  Tgas, nc, α3_He) - eqk.lnZHe_id
        dlnZ_Hep = lnZ_atom(HEII_DATA, Tgas, nc, α3_He) - eqk.lnZHep_id
        dmu_H   = (dμ_H   + dlnZ_H)   - dμ_Hp   - dμ_e
        dmu_He2 = (dμ_Hep + dlnZ_Hep) - dμ_Hepp - dμ_e
        dmu_He1 = (dμ_He  + dlnZ_He)  - (dμ_Hep + dlnZ_Hep) - dμ_e - nc * α3_He * HEII_DATA[1][3]
        dr_cr = dr === nothing ? zero(Tgas) : dr
        Tgas isa ForwardDiff.Dual ? (_ATOM_SOLVES_DUAL[] += 1) : (_ATOM_SOLVES_F64[] += 1)
        cr_out = solve_cr_triplet(Tgas, ne_c, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp,
                                  E_cr, ng_cr, edges_cr;
                                  dr = dr_cr, N_col_H = N_col_H, N_col_He1 = N_col_He1, N_col_He2 = N_col_He2,
                                  nc = nc, α3_H = α3_H, α3_He = α3_He,
                                  dmu_H = dmu_H, dmu_He1 = dmu_He1, dmu_He2 = dmu_He2)
        cr_E_exc = cr_out.H.E_exc + cr_out.He1.E_exc + cr_out.He2.E_exc
        cr_P_ub  = cr_out.H.P_ub  + cr_out.He1.P_ub  + cr_out.He2.P_ub
        hi_kw = hm ? (; hi) : (;)
        u, p = eos_nonlte_dens(rho, Tgas, d.nH2, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp;
                               nD = d.nD, nDp = d.nDp, nHD = d.nHD,
                               cr_E_exc = cr_E_exc, cr_P_ub = cr_P_ub, hi_kw...)
        cs = sqrt(max((5.0 / 3.0) * p / rho, zero(p / rho)))
        return (p, u, cs, cr_out)
    end
    if has_nuc
        u, p = eos_lte_nuc(rho, Tgas, Y_nuc, NUC_ZZ, NUC_AA; precomp = nuc_pre, z0 = nuc_z0)
    else
        tab = lte_tab === nothing ? get_lte_table(cfg.microphysics.x_primordial, cfg.microphysics.y_primordial, 0.0) : lte_tab
        u, p = lte_eos(tab, rho, Tgas)
    end
    cs = sqrt(max((5.0 / 3.0) * p / rho, zero(p / rho)))
    return (p, u, cs, nothing)
end

function eval_eos(rho, Tgas, cfg::TitanConfig;
                  Y_nuc::Union{Nothing,AbstractVector} = nothing,
                  x_chem::Union{Nothing,AbstractVector} = nothing,
                  lte_tab::Union{Nothing,LTETable} = nothing,
                  E_g::Union{Nothing,AbstractVector} = nothing,
                  dr = nothing,
                  N_col_H = nothing, N_col_He1 = nothing, N_col_He2 = nothing,
                  nuc_pre::Union{Nothing,EosLteNucPrecomp} = nothing,
                  nuc_z0::Union{Nothing,Vector{Float64}} = nothing)
    p, u, cs, _ = _eval_eos_cr(rho, Tgas, cfg; Y_nuc, x_chem, lte_tab, E_g, dr,
                               N_col_H, N_col_He1, N_col_He2, nuc_pre, nuc_z0)
    return (p, u, cs)
end

"""Compute `(Ye, z2y, X, Y_he)` from `Y_nuc` if present, else primordial config composition."""
@inline function comp_moments(cfg::TitanConfig, Y_nuc::Union{Nothing,AbstractVector})
    if Y_nuc !== nothing && length(Y_nuc) == NNUC_NS
        Ye  = ye_of(Y_nuc)
        z2y = z2y_of(Y_nuc)
        X   = NUC_AA[I_P] * Y_nuc[I_P]
        Yhe = NUC_AA[I_HE4] * Y_nuc[I_HE4]
        return (Ye, z2y, X, Yhe)
    end
    X   = cfg.microphysics.x_primordial
    Yhe = cfg.microphysics.y_primordial
    Ye  = 0.5 * (1.0 + X)
    z2y = X + Yhe
    return (Ye, z2y, X, Yhe)
end

"""Constant/power-law mass opacity `(chi_R, kappa_P, kappa_E)` [cm² g⁻¹]."""
@inline function phase1_opacity(rho, Tgas, cfg::TitanConfig)
    if cfg.microphysics.opacity == :constant
        χ = cfg.microphysics.kappa_const
        f_scat = cfg.microphysics.kappa_scat_frac
        κ = χ * (1.0 - f_scat)
        return (χ * one(rho), κ * one(rho), κ * one(rho))
    elseif cfg.microphysics.opacity == :powerlaw
        κ = cfg.microphysics.kappa_const * rho * Tgas^(-3.5)
        return (κ, κ, κ)
    else
        χ = cfg.microphysics.kappa_const
        return (χ * one(rho), χ * one(rho), χ * one(rho))
    end
end

"""Unified opacity evaluator `(chi_R, kappa_P, kappa_E)` [cm² g⁻¹]."""
function eval_opacity(rho, Tgas, cfg::TitanConfig;
                      Y_nuc::Union{Nothing,AbstractVector} = nothing)
    op = cfg.microphysics.opacity
    if op == :constant || op == :powerlaw
        return phase1_opacity(rho, Tgas, cfg)
    elseif op == :high_t
        Ye, z2y, X, Yhe = comp_moments(cfg, Y_nuc)
        return high_t_kappas(rho, Tgas, X, Yhe, Ye, z2y)
    elseif op == :stellar_z0 || op == :multigroup_primordial
        Ye, z2y, X, Yhe = comp_moments(cfg, Y_nuc)
        if pval(1.0 - X - Yhe) > 1e-3
            return high_t_kappas(rho, Tgas, X, Yhe, Ye, z2y)
        end
        return stellar_z0_kappas(rho, Tgas, X)
    else
        return phase1_opacity(rho, Tgas, cfg)
    end
end

@inline function _lte_tab_for(cfg::TitanConfig, st::SimState)
    if cfg.microphysics.eos != :free_energy
        return nothing
    end
    # :primordial_coupled NEVER falls back to LTETable (neither in EOS nor in TDC LinearResponse!)
    if cfg.microphysics.kinetics == :primordial_coupled
        return nothing
    end
    # Nuclear-composition states call FreeEnergyEOS.eos_lte_nuc directly (no table, no metal gate!)
    if st.nnuc == NNUC_NS
        return nothing
    end
    return get_lte_table(cfg.microphysics.x_primordial, cfg.microphysics.y_primordial, 0.0)
end

@inline _tdc_par(cfg::TitanConfig) = TDCPar(
    A_s = 1.0, A_d = 1.0, A_c = 1.0,
    α_p = 2.0 / 3.0,
    α_t = cfg.convection.alpha_t,
    α_D = cfg.convection.alpha_d,
)

function compute_scales(st::SimState, cfg::TitanConfig)
    nz = st.nz
    ng = st.ngroups
    s_r = Vector{Float64}(undef, nz + 1)
    s_m = Vector{Float64}(undef, nz + 1)
    s_u = Vector{Float64}(undef, nz + 1)
    s_F = Matrix{Float64}(undef, ng, nz + 1)
    s_w = Vector{Float64}(undef, nz + 1)

    r_span = max(st.r[nz + 1] - st.r[1], 1e-30)
    m_tot  = max(st.m[nz + 1] - st.m[1], 1e-30)
    lte_tab = _lte_tab_for(cfg, st)

    cs = Vector{Float64}(undef, nz)
    for k in 1:nz
        Yk = st.nnuc == NNUC_NS ? view(st.Y_nuc, :, k) : nothing
        xk = st.nspecies > 0 ? view(st.x_chem, :, k) : nothing
        _, _, cs[k] = eval_eos(st.rho[k], st.T[k], cfg; Y_nuc = Yk, x_chem = xk, lte_tab)
    end

    for j in 1:(nz + 1)
        dr_loc = if j == 1
            st.r[2] - st.r[1]
        elseif j == nz + 1
            st.r[nz + 1] - st.r[nz]
        else
            min(st.r[j] - st.r[j - 1], st.r[j + 1] - st.r[j])
        end
        s_r[j] = max(dr_loc, 1e-12 * r_span)
        s_m[j] = max(st.m[j], 1e-12 * m_tot)
        cs_j   = j == 1 ? cs[1] : (j == nz + 1 ? cs[nz] : max(cs[j - 1], cs[j]))
        s_u[j] = max(abs(st.u[j]), cs_j, 1e-10)
        s_w[j] = max(abs(st.w[j]), cfg.convection.w_floor * cs_j, 1e-10)
        Etot_j = 0.0
        for g in 1:ng
            Eg_j = j == 1 ? st.E[g, 1] : (j == nz + 1 ? st.E[g, nz] : 0.5 * (st.E[g, j - 1] + st.E[g, j]))
            Etot_j += Eg_j
        end
        for g in 1:ng
            Eg_j = j == 1 ? st.E[g, 1] : (j == nz + 1 ? st.E[g, nz] : 0.5 * (st.E[g, j - 1] + st.E[g, j]))
            s_F[g, j] = max(abs(st.F[g, j]), C_LIGHT * max(Eg_j, 1e-12 * Etot_j, 1e-35))
        end
    end
    return NewtonScales(s_r, s_m, s_u, s_F, s_w)
end

"""C² strictly positive, reciprocal-symmetric, zero-overflow bijection ℝ → (0, ∞):
`f(δ) = 1 + δ + 0.5 (δ/(1+δ))²` for `δ ≥ 0`, and `f(δ) = 1 / f(-δ)` for `δ < 0`
(satisfies `f(0)=1, f'(0)=1, f''(0)=1`, never overflows `δ²` up to `|δ| = 10³⁰⁷`!)."""
@inline function posmap(δ)
    if value(δ) >= 0.0
        r = δ / (one(δ) + δ)
        return one(δ) + δ + 0.5 * r * r
    end
    u = -δ
    r = u / (one(δ) + u)
    return one(δ) / (one(δ) + u + 0.5 * r * r)
end

"""Apply dimensionless Newton step `α * δ` to `st` in place (positive-by-construction via `exp`,
`posmap`, and `unpack_species_softmax`). `underflow_guard` (default `1e-250`, well above
`floatmin(Float64) ≈ 2.2e-308`) prevents unpopulated Wien-tail `E_g` groups and depleted trace
`Y_nuc` isotopes from rounding to exact `0.0` in IEEE-754 `Float64` arithmetic."""
function apply_update!(st::SimState, δ::AbstractVector{Float64}, sc::NewtonScales,
                       L::EqLayout; α::Float64 = 1.0,
                       underflow_guard::Float64 = 1e-250)
    nz   = st.nz
    ng   = L.ng
    ns   = L.ns
    ny   = L.ny
    neqn = L.neqn
    inc_D = ns >= 6
    δx_buf = ns > 0 ? Vector{Float64}(undef, ns) : Float64[]
    @inbounds for j in 1:(nz + 1)
        off = (j - 1) * neqn
        st.r[j] += α * sc.s_r[j] * δ[off + L.ir]
        st.m[j] += α * sc.s_m[j] * δ[off + L.im]
        st.u[j] += α * sc.s_u[j] * δ[off + L.iu]
        for g in 1:ng
            st.F[g, j] += α * sc.s_F[g, j] * δ[off + idx_F(L, g)]
        end
        if L.iw > 0
            st.w[j] += α * sc.s_w[j] * δ[off + L.iw]
        end
        if j <= nz
            st.rho[j] *= exp(α * δ[off + L.id])
            st.T[j]   *= exp(α * δ[off + L.it])
            for g in 1:ng
                Eg_new = st.E[g, j] * posmap(α * δ[off + idx_E(L, g)])
                st.E[g, j] = max(Eg_new, underflow_guard)
            end
            if ns > 0
                for s in 1:ns
                    δx_buf[s] = α * δ[off + idx_x(L, s)]
                end
                sp = unpack_species_softmax(view(st.x_chem, :, j), δx_buf, inc_D)
                st.x_chem[I_HP, j]   = sp.xHp
                st.x_chem[I_H2, j]   = sp.xH2
                st.x_chem[I_HEP, j]  = sp.xHep
                st.x_chem[I_HEPP, j] = sp.xHepp
                if inc_D
                    st.x_chem[I_DP, j] = sp.xDp
                    st.x_chem[I_HD, j] = sp.xHD
                end
            end
            if ny > 0 && st.nnuc == ny
                for i in 1:ny
                    y0 = st.Y_nuc[i, j] > 0.0 ? st.Y_nuc[i, j] : 1.0e-30
                    st.Y_nuc[i, j] = max(y0 * posmap(α * δ[off + idx_Y(L, i)]), underflow_guard)
                end
            end
        end
    end
    return st
end

"""Old-state conserved quantities passed into `residual!` (supports both BE/θ and TR-BDF2 BDF2 stage)."""
struct OldStageData
    r::Vector{Float64}
    m::Vector{Float64}
    u::Vector{Float64}
    w::Vector{Float64}
    dV::Vector{Float64}
    dm::Vector{Float64}            # conserved old zone mass (ρ dV)*
    e_int::Vector{Float64}         # conserved old specific gas energy e*
    p_gas::Vector{Float64}         # old gas pressure p* (avoids redundant old-state EOS evals!)
    P_turb::Vector{Float64}        # old turbulent pressure per zone
    E_vol::Matrix{Float64}         # conserved old radiation energy (E_g dV)*
    F::Matrix{Float64}
    rho::Vector{Float64}
    T::Vector{Float64}
    E::Matrix{Float64}
    x_chem::Matrix{Float64}        # old coupled chemical species fractions (ns × nz)
    Y_nuc::Matrix{Float64}         # old coupled nuclear abundances (nnuc × nz)
    kstar::Vector{Float64}         # TR-BDF2 BDF2 kinetic-energy compatibility correction [erg]
end

"""
    accum_lyman_cols!(N_col_H, N_col_He1, N_col_He2, N_out_H, N_out_He1, N_out_He2,
                      r, d, x, X, Y, inc_D, freeze_nonlocal)

Accumulate outward Lyman-line column densities `N_col_s[k] = Σ_{m ≥ k} n_s[m] Δr[m]`
and overlying columns `N_out_s[k] = Σ_{m > k} n_s[m] Δr[m]` for `s ∈ {H I, He I, He II}`.
When `freeze_nonlocal = true` (banded preconditioner assembly), `N_out_s[k]` is frozen to
`Float64` while zone `k`'s own `n_s[k] Δr[k]` keeps its live local Dual partials; when
`freeze_nonlocal = false` (full residual & `nkcheck`), full cumulative Dual partials are kept.
"""
function accum_lyman_cols!(N_col_H::Vector{T}, N_col_He1::Vector{T}, N_col_He2::Vector{T},
                           N_out_H::Union{Nothing,Vector{T}}, N_out_He1::Union{Nothing,Vector{T}},
                           N_out_He2::Union{Nothing,Vector{T}},
                           r::AbstractVector{T}, d::AbstractVector{T}, x::AbstractMatrix{T},
                           X::Float64, Y::Float64, inc_D::Bool, freeze_nonlocal::Bool) where {T<:Real}
    nz = length(d)
    if freeze_nonlocal
        acc_H = 0.0; acc_He1 = 0.0; acc_He2 = 0.0
        @inbounds for k in nz:-1:1
            xDp_k = inc_D ? x[I_DP, k] : zero(T)
            xHD_k = inc_D ? x[I_HD, k] : zero(T)
            sp = species_densities(d[k], X, Y, x[I_HP, k], x[I_H2, k], x[I_HEP, k], x[I_HEPP, k];
                                   xDp = xDp_k, xHD = xHD_k, include_D = inc_D)
            dr_k = r[k + 1] - r[k]
            N_out_H   !== nothing && (N_out_H[k]   = T(acc_H))
            N_out_He1 !== nothing && (N_out_He1[k] = T(acc_He1))
            N_out_He2 !== nothing && (N_out_He2[k] = T(acc_He2))
            N_col_H[k]   = T(acc_H)   + sp.nH   * dr_k
            N_col_He1[k] = T(acc_He1) + sp.nHe  * dr_k
            N_col_He2[k] = T(acc_He2) + sp.nHep * dr_k
            dr_f = value(dr_k)
            acc_H   += value(sp.nH)   * dr_f
            acc_He1 += value(sp.nHe)  * dr_f
            acc_He2 += value(sp.nHep) * dr_f
        end
    else
        acc_H = zero(T); acc_He1 = zero(T); acc_He2 = zero(T)
        @inbounds for k in nz:-1:1
            xDp_k = inc_D ? x[I_DP, k] : zero(T)
            xHD_k = inc_D ? x[I_HD, k] : zero(T)
            sp = species_densities(d[k], X, Y, x[I_HP, k], x[I_H2, k], x[I_HEP, k], x[I_HEPP, k];
                                   xDp = xDp_k, xHD = xHD_k, include_D = inc_D)
            dr_k = r[k + 1] - r[k]
            N_out_H   !== nothing && (N_out_H[k]   = acc_H)
            N_out_He1 !== nothing && (N_out_He1[k] = acc_He1)
            N_out_He2 !== nothing && (N_out_He2[k] = acc_He2)
            acc_H   = acc_H   + sp.nH   * dr_k
            acc_He1 = acc_He1 + sp.nHe  * dr_k
            acc_He2 = acc_He2 + sp.nHep * dr_k
            N_col_H[k]   = acc_H
            N_col_He1[k] = acc_He1
            N_col_He2[k] = acc_He2
        end
    end
    return nothing
end

"""Compute outward cumulative Lyman-line columns `(N_col_H, N_col_He1, N_col_He2)` for a `SimState`."""
function state_lyman_cols(st::SimState, cfg::TitanConfig)
    if !(cfg.microphysics.kinetics == :primordial_coupled && st.nspecies >= 4)
        return (nothing, nothing, nothing)
    end
    nz = st.nz
    NcH   = Vector{Float64}(undef, nz)
    NcHe1 = Vector{Float64}(undef, nz)
    NcHe2 = Vector{Float64}(undef, nz)
    inc_D = cfg.microphysics.include_deuterium && st.nspecies >= 6
    accum_lyman_cols!(NcH, NcHe1, NcHe2, nothing, nothing, nothing,
                      st.r, st.rho, st.x_chem,
                      cfg.microphysics.x_primordial, cfg.microphysics.y_primordial,
                      inc_D, false)
    return (NcH, NcHe1, NcHe2)
end

function build_old_stage(st::SimState, cfg::TitanConfig; kstar::Vector{Float64} = zeros(Float64, st.nz))
    nz  = st.nz
    ng  = st.ngroups
    sph = is_spherical(cfg.mesh)
    lte_tab = _lte_tab_for(cfg, st)
    par = _tdc_par(cfg)
    NcH, NcHe1, NcHe2 = state_lyman_cols(st, cfg)

    dV     = Vector{Float64}(undef, nz)
    dm     = Vector{Float64}(undef, nz)
    e_int  = Vector{Float64}(undef, nz)
    p_gas  = Vector{Float64}(undef, nz)
    P_turb = zeros(Float64, nz)
    E_vol  = Matrix{Float64}(undef, ng, nz)
    for k in 1:nz
        dV[k] = zone_volume(st.r[k], st.r[k + 1], sph)
        dm[k] = st.rho[k] * dV[k]
        Yk = st.nnuc == NNUC_NS ? view(st.Y_nuc, :, k) : nothing
        xk = st.nspecies > 0 ? view(st.x_chem, :, k) : nothing
        Ek = ng > 0 ? view(st.E, :, k) : nothing
        p_gas[k], e_int[k], _ = eval_eos(st.rho[k], st.T[k], cfg; Y_nuc = Yk, x_chem = xk, lte_tab,
                                         E_g = Ek, dr = st.r[k + 1] - st.r[k],
                                         N_col_H   = NcH   === nothing ? nothing : NcH[k],
                                         N_col_He1 = NcHe1 === nothing ? nothing : NcHe1[k],
                                         N_col_He2 = NcHe2 === nothing ? nothing : NcHe2[k])
        if cfg.convection.enabled
            P_turb[k] = tdc_pturb(st.w[k], st.w[k + 1], st.rho[k], par)
        end
        for g in 1:ng
            E_vol[g, k] = st.E[g, k] * dV[k]
        end
    end
    return OldStageData(
        copy(st.r), copy(st.m), copy(st.u), copy(st.w),
        dV, dm, e_int, p_gas, P_turb, E_vol, copy(st.F),
        copy(st.rho), copy(st.T), copy(st.E), copy(st.x_chem), copy(st.Y_nuc),
        copy(kstar),
    )
end

struct _EvalEosUpMap{TAB,YF}
    cfg::TitanConfig
    lte_tab::TAB
    Y_f::YF
    pre::Union{Nothing,EosLteNucPrecomp}
    z0::Union{Nothing,Vector{Float64}}
end
@inline function (m::_EvalEosUpMap)(z::AbstractVector)
    p, u, _ = eval_eos(z[1], z[2], m.cfg; Y_nuc = m.Y_f, lte_tab = m.lte_tab,
                       nuc_pre = m.pre, nuc_z0 = m.z0)
    return [u, p]
end

"""
    _eval_eos_up_derivs(ρ, T, cfg, Yk, lte_tab; nuc_pre=nothing) -> (u, p, du_dρ, du_dT, dp_dρ, dp_dT)

Single unified thermodynamic derivative evaluator for convection: takes `(p, u)` and its
first `(ρ, T)` derivatives directly by differentiating the EXACT SAME `eval_eos` call used
by the residual value path (`:ideal`, primordial `Z = 0` `LteCache`, and multi-stage nuclear
`eos_lte_nuc`), with zero separate EOS branches and zero nested `ForwardDiff.Dual`.
"""
function _eval_eos_up_derivs(ρ::D, T::D, cfg::TitanConfig, Yk, lte_tab::Union{Nothing,LTETable};
                             nuc_pre::Union{Nothing,EosLteNucPrecomp} = nothing) where {D<:Real}
    ρf = Float64(pval(ρ)); Tf = Float64(pval(T))
    has_Y = Yk !== nothing && length(Yk) == NNUC_NS
    use_pre = has_Y && nuc_pre !== nothing && nuc_pre.ρ == ρf && nuc_pre.T == Tf && nuc_pre.has_J

    # Exact value from the SAME eval_eos call as the value path!
    p_D, u_D, _ = eval_eos(ρ, T, cfg; Y_nuc = Yk, lte_tab, nuc_pre)

    # Primal 2×2 Jacobian J0 = (du/dρ, du/dT, dp/dρ, dp/dT) from eval_eos (or cached IFT J0)
    Y_f = has_Y ? Float64[Float64(pval(Yk[i])) for i in 1:NNUC_NS] : nothing
    v   = Float64[ρf, Tf]
    if use_pre
        J0 = nuc_pre.J0
    else
        m_pr = _EvalEosUpMap(cfg, lte_tab, Y_f, nuc_pre, nothing)
        Jm0  = ForwardDiff.jacobian(m_pr, v, ForwardDiff.JacobianConfig(m_pr, v, ForwardDiff.Chunk{2}()))
        J0   = (Jm0[1, 1], Jm0[1, 2], Jm0[2, 1], Jm0[2, 2])
    end

    if !(D <: ForwardDiff.Dual)
        return (u_D, p_D, J0[1], J0[2], J0[3], J0[4])
    end

    # Exact zero-partial fast path (skips ALL FD work for inactive zones in assemble_band! coloring!)
    C  = ForwardDiff.npartials(D)
    Pρ = ForwardDiff.partials(ρ); PT = ForwardDiff.partials(T)
    has_y_dual = has_Y && (eltype(Yk) <: ForwardDiff.Dual)
    zpart = true
    @inbounds for c in 1:C
        if Pρ[c] != 0.0 || PT[c] != 0.0
            zpart = false; break
        end
        if has_y_dual
            for i in 1:NNUC_NS
                if ForwardDiff.partials(Yk[i])[c] != 0.0
                    zpart = false; break
                end
            end
            zpart || break
        end
    end
    if zpart
        return (u_D, p_D, convert(D, J0[1]), convert(D, J0[2]), convert(D, J0[3]), convert(D, J0[4]))
    end

    # 1-level outer Dual lift: directional derivatives of J0 via central FD (h = 1e-6) on eval_eos
    z0w = (has_Y && nuc_pre !== nothing) ? nuc_pre.w : nothing
    m0  = _EvalEosUpMap(cfg, lte_tab, Y_f, nothing, z0w)
    jcfg = ForwardDiff.JacobianConfig(m0, v, ForwardDiff.Chunk{2}())
    dJ  = zeros(Float64, 2, 2, C)
    Yp  = has_y_dual ? similar(Y_f) : Y_f
    Ym  = has_y_dual ? similar(Y_f) : Y_f
    @inbounds for c in 1:C
        p1 = Pρ[c]; p2 = PT[c]
        rn = max(abs(p1) / max(abs(v[1]), 1e-30), abs(p2) / max(abs(v[2]), 1e-30))
        if has_y_dual
            for i in 1:NNUC_NS
                pi = ForwardDiff.partials(Yk[i])[c]
                pi == 0.0 && continue
                rn = max(rn, abs(pi) / max(abs(Y_f[i]), 1e-12))
            end
        end
        rn == 0.0 && continue
        if !(isfinite(p1) && isfinite(p2) && isfinite(rn))
            dJ[:, :, c] .= NaN
            continue
        end
        h = 1.0e-6 / rn
        if has_y_dual
            for i in 1:NNUC_NS
                dy = h * ForwardDiff.partials(Yk[i])[c]
                Yp[i] = max(Y_f[i] + dy, 0.0)
                Ym[i] = max(Y_f[i] - dy, 0.0)
            end
            Jp = ForwardDiff.jacobian(_EvalEosUpMap(cfg, lte_tab, Yp, nothing, z0w), Float64[v[1] + h * p1, v[2] + h * p2], jcfg)
            Jm = ForwardDiff.jacobian(_EvalEosUpMap(cfg, lte_tab, Ym, nothing, z0w), Float64[v[1] - h * p1, v[2] - h * p2], jcfg)
        else
            Jp = ForwardDiff.jacobian(m0, Float64[v[1] + h * p1, v[2] + h * p2], jcfg)
            Jm = ForwardDiff.jacobian(m0, Float64[v[1] - h * p1, v[2] - h * p2], jcfg)
        end
        inv2h = 0.5 / h
        for j in 1:2, i in 1:2
            dJ[i, j, c] = (Jp[i, j] - Jm[i, j]) * inv2h
        end
    end
    @inline liftJ(idx, i, j) = D(J0[idx], ForwardDiff.Partials(ntuple(c -> @inbounds(dJ[i, j, c]), Val(C))))
    return (u_D, p_D, liftJ(1, 1, 1), liftJ(2, 1, 2), liftJ(3, 2, 1), liftJ(4, 2, 2))
end

"""Compute zone thermodynamic derivatives `(Γ₁, δ, c_P, P_tot, c_s)` directly from the EXACT
SAME `eval_eos` call as the value path (zero duplicate EOS dispatch!)."""
function _zone_conv_thermo(rho, Tgas, cfg::TitanConfig, Yk, lte_tab::Union{Nothing,LTETable}, lrad::Bool;
                           nuc_pre::Union{Nothing,EosLteNucPrecomp} = nothing)
    e, p, de_dρ, de_dT, dP_dρ, dP_dT = _eval_eos_up_derivs(rho, Tgas, cfg, Yk, lte_tab; nuc_pre)
    P_tot = lrad ? (p + A_RAD * Tgas^4 / 3.0) : p
    PT    = lrad ? (dP_dT + (4.0 / 3.0) * A_RAD * Tgas^3) : dP_dT
    eT    = lrad ? (de_dT + 4.0 * A_RAD * Tgas^3 / rho) : de_dT
    χρ  = rho * dP_dρ / P_tot
    χT  = Tgas * PT / P_tot
    δ   = χT / χρ
    # Exact subtraction-free Mayer/Maxwell forms (zero cancellation when P_rad >> P_gas!)
    cP  = eT + (Tgas * PT * PT) / (rho * rho * dP_dρ)
    Γ1  = χρ + (Tgas * PT * PT) / (rho * P_tot * eT)
    cs  = _sqrt_nn(Γ1 * P_tot / rho)
    return (Γ1, δ, cP, P_tot, cs)
end

struct _LRespLocal{PT}
    cfg::TitanConfig
    X::Float64
    Y::Float64
    inc_D::Bool
    lrad::Bool
    ng_eff::Int
    ns::Int
    n_in::Int
    edges::Vector{Float64}
    pt::PT
    Y_nuc::Union{Nothing,Vector{Float64}}   # frozen abundances (metals of the coupled EOS)
    cr::Base.RefValue{Any}                  # CR-atom triplet of the last evaluation (see `lresp_aux`)
end

# Float64 copy of a (Dual-valued) CR-triplet / any nested NamedTuple, Tuple or array of numbers.
@inline _strip_dual(x::ForwardDiff.Dual) = value(x)
@inline _strip_dual(x::Number) = x
_strip_dual(x::AbstractArray{<:Number}) = map(_strip_dual, x)
_strip_dual(x::Union{NamedTuple,Tuple}) = map(_strip_dual, x)
_strip_dual(x) = x

lresp_aux(fl::_LRespLocal) = _strip_dual(fl.cr[])

# Float64 constant lifted to the Dual type `T` with all-zero partials (same nesting as `_strip_dual`).
@inline _lift_const(::Type{T}, x::AbstractFloat) where {T} = convert(T, x)
@inline _lift_const(::Type{T}, x::Number) where {T} = x
_lift_const(::Type{T}, x::AbstractArray{<:AbstractFloat}) where {T} = map(z -> convert(T, z), x)
_lift_const(::Type{T}, x::Union{NamedTuple,Tuple}) where {T} = map(z -> _lift_const(T, z), x)
_lift_const(::Type{T}, x) where {T} = x

@inline _no_partials(x::ForwardDiff.Dual) = iszero(ForwardDiff.partials(x))
@inline _no_partials(::Real) = true
@inline _const_in(x::Real) = _no_partials(x)
@inline _const_in(::Nothing) = true
@inline _const_in(x::AbstractVector) = all(_no_partials, x)
@inline _key_push!(key::Vector{Float64}, x::Real) = push!(key, Float64(pval(x)))
@inline _key_push!(key::Vector{Float64}, ::Nothing) = key
@inline function _key_push!(key::Vector{Float64}, x::AbstractVector)
    for z in x
        push!(key, Float64(pval(z)))
    end
    return key
end

function (fl::_LRespLocal)(z::AbstractVector{S}) where {S}
    ρz = z[1]; Tz = z[2]
    x_vec = view(z, 3:(2 + fl.ns))
    xHp = x_vec[1]; xH2 = x_vec[2]; xHep = x_vec[3]; xHepp = x_vec[4]
    xDp = fl.inc_D ? x_vec[5] : zero(S)
    xHD = fl.inc_D ? x_vec[6] : zero(S)
    Ez_all = view(z, (3 + fl.ns):(2 + fl.ns + fl.ng_eff))
    Ez_cr  = fl.lrad ? Ez_all : S[]
    N_H2_z     = z[fl.n_in - 4]
    N_out_Hz   = z[fl.n_in - 3]
    N_out_He1z = z[fl.n_in - 2]
    N_out_He2z = z[fl.n_in - 1]
    dr_z       = z[fl.n_in]
    sp_z = species_densities(ρz, fl.X, fl.Y, xHp, xH2, xHep, xHepp;
                             xDp = xDp, xHD = xHD, include_D = fl.inc_D, straight_through = true)
    N_col_Hz   = N_out_Hz   + sp_z.nH   * dr_z
    N_col_He1z = N_out_He1z + sp_z.nHe  * dr_z
    N_col_He2z = N_out_He2z + sp_z.nHep * dr_z
    # Exact SAME _eval_eos_cr call (including CR excited-state energy, excluded-volume pressure & cumulative Lyman columns!)
    p_z, u_z, _, cr_out = _eval_eos_cr(ρz, Tz, fl.cfg; Y_nuc = fl.Y_nuc, x_chem = x_vec, E_g = Ez_cr, dr = dr_z,
                                       N_col_H = N_col_Hz, N_col_He1 = N_col_He1z, N_col_He2 = N_col_He2z,
                                       straight_through = true)
    b_z = Vector{S}(undef, fl.ng_eff)
    planck_group_fracs!(b_z, Tz, fl.ng_eff, fl.edges)
    pt_rhs = fl.lrad ? fl.pt : nothing
    rhs = primordial_rhs(ρz, Tz, xHp, xH2, xHep, xHepp, Ez_cr, b_z, pt_rhs;
                         X = fl.X, Y = fl.Y, xDp, xHD, include_D = fl.inc_D,
                         N_H2_col = N_H2_z, dr = dr_z,
                         N_col_H = N_col_Hz, N_col_He1 = N_col_He1z, N_col_He2 = N_col_He2z,
                         cr_trip = cr_out, straight_through = true)
    fl.cr[] = cr_out
    if fl.inc_D
        return S[p_z, u_z, rhs.dx_Hp, rhs.dx_H2, rhs.dx_Hep, rhs.dx_Hepp, rhs.dx_Dp, rhs.dx_HD]
    end
    return S[p_z, u_z, rhs.dx_Hp, rhs.dx_H2, rhs.dx_Hep, rhs.dx_Hepp]
end

"""
Local input tuple `[ρ, T, x_1..x_ns, E_1..E_ng_eff, N_H2_col, N_out_H, N_out_He1, N_out_He2, dr]` of the
zone's linear-response map, the map itself (`_LRespLocal`) and its frozen extra inputs (Float64 `Y_nuc`,
part of the memoization key).
"""
function _lresp_setup(rho::T, Tgas::T, x_col::AbstractVector{T}, E_col::AbstractVector{T},
                      N_H2_k::T, N_out_H_k::T, N_out_He1_k::T, N_out_He2_k::T,
                      dr_k::T, cfg::TitanConfig, ng::Int, ns::Int, lrad::Bool,
                      Y_nuc::Union{Nothing,AbstractVector}) where {T<:Real}
    X     = cfg.microphysics.x_primordial
    Y     = cfg.microphysics.y_primordial
    inc_D = cfg.microphysics.include_deuterium && ns >= 6
    ng_eff = max(ng, 1)
    edges  = cfg.radiation.edges_ev
    pt     = get_photo_table(ng_eff, edges)
    n_in = 2 + ns + ng_eff + 5
    ins  = Vector{T}(undef, n_in)
    ins[1] = rho
    ins[2] = Tgas
    @inbounds for s in 1:ns
        ins[2 + s] = x_col[s]
    end
    @inbounds for g in 1:ng_eff
        ins[2 + ns + g] = lrad ? E_col[g] : zero(T)
    end
    ins[n_in - 4] = N_H2_k
    ins[n_in - 3] = N_out_H_k
    ins[n_in - 2] = N_out_He1_k
    ins[n_in - 1] = N_out_He2_k
    ins[n_in]     = dr_k
    Yfro = Y_nuc === nothing ? nothing : Float64[pval(y) for y in Y_nuc]
    f_local = _LRespLocal(cfg, X, Y, inc_D, lrad, ng_eff, ns, n_in, edges, pt, Yfro, Ref{Any}(nothing))
    return f_local, ins, (Yfro === nothing ? Float64[] : Yfro)
end

"""
Non-LTE coupled species linear-response zone thermodynamics `(Γ₁(ω), δ(ω), c_P(ω), P_tot, c_s)`
for `:primordial_coupled` mode via the exact nested-AD Dual lift of the Float64 response (`LinearResponse.lresp_eval_lifted`),
calling the EXACT SAME `_eval_eos_cr` (with unified CR atom) as the value path. `entry` is the zone's
exact memo of the Float64 base pass (value, response Jacobian, CR triplet, response Hessian).
"""
function _zone_conv_thermo_lresp(rho::T, Tgas::T, x_col::AbstractVector{T}, E_col::AbstractVector{T},
                                 N_H2_k::T, N_out_H_k::T, N_out_He1_k::T, N_out_He2_k::T,
                                 r_lo::T, r_hi::T, m_c::T, w_c::T,
                                 cfg::TitanConfig, ng::Int, ns::Int, sph::Bool, lrad::Bool,
                                 ext_halo::Union{Nothing,ExternalHalo};
                                 Y_nuc::Union{Nothing,AbstractVector} = nothing,
                                 entry::Union{Nothing,LRespEntry} = nothing,
                                 freeze_nonlocal::Bool = false) where {T<:Real}
    dr_k   = r_hi - r_lo
    f_local, ins, ex = _lresp_setup(rho, Tgas, x_col, E_col, N_H2_k, N_out_H_k, N_out_He1_k, N_out_He2_k,
                                    dr_k, cfg, ng, ns, lrad, Y_nuc)
    # Inputs n_in-4:n_in-1 are the column densities (N_H2, N_out_{H,He1,He2}); with `freeze_nonlocal` they are Float64 constants
    # of the Newton unknowns (see `_accum_h2_col!`, `accum_lyman_cols!`), so the response Hessian has no column for them.
    n_in   = length(ins)
    hess_inputs = freeze_nonlocal ? [1:(n_in - 5); n_in] : collect(1:n_in)
    d_lr   = lresp_eval_lifted(f_local, ins, ns; entry, ex, owner = cfg, hess_inputs)
    th_fr  = lresp_frozen(d_lr; include_rad = lrad)
    P_tot  = th_fr.P
    cs_fr  = _sqrt_nn(th_fr.gam1 * P_tot / rho)

    # Local convective parcel frequency ω = w_eff / (α_mlt H_P)
    rc_k   = 0.5 * (r_lo + r_hi)
    m_gk   = ext_halo === nothing ? m_c : (m_c + halo_mass(ext_halo, rc_k))
    g_k    = grav_accel(rc_k, m_gk, rho, P_tot, d_lr.u, cfg.hydro.gravity, sph)
    HP_k   = if pval(g_k) > 0.0
        hp_raw = P_tot / (rho * g_k)
        sph ? (hp_raw * rc_k / (hp_raw + rc_k)) : hp_raw
    else
        dr_k
    end
    ell_k  = cfg.convection.alpha_mlt * HP_k
    w_eff  = cfg.convection.fb_eps > 0.0 ?
        sqrt(w_c * w_c + (cfg.convection.fb_eps * cs_fr)^2) :
        (pval(w_c) >= 0.0 ? w_c : -w_c)
    ω_k    = w_eff / ell_k

    th = lresp(d_lr, ω_k; include_rad = lrad)
    cs = _sqrt_nn(th.gam1 * th.P / rho)
    return (th.gam1, th.del, th.cp, th.P, cs)
end

@noinline function _eval_tdc_block!(F_conv::Vector{T}, Q_gas::Vector{T}, R_tdc::Vector{T},
                                    D_if::Vector{T},
                                    rθ::Vector{T}, rcθ::Vector{T}, Azθ::Vector{T}, Aθ::Vector{T},
                                    mθ::Vector{T}, uθ::Vector{T}, dθ::Vector{T}, Tθ::Vector{T}, eθ::Vector{T},
                                    dmn::Vector{T}, dm_old::Vector{Float64}, dmdt::Vector{T},
                                    wn::Vector{T}, wθ::Vector{T}, w_old::Vector{Float64}, Ptθ::Vector{T},
                                    chi_m::Matrix{T}, kcond::Vector{T}, lcond::Bool,
                                    Eθ::Matrix{T}, xθ::Matrix{T}, Yθ::Matrix{T},
                                    N_H2_col::Vector{T},
                                    st::SimState, cfg::TitanConfig,
                                    lte_tab::Union{Nothing,LTETable}, tdc_par::TDCPar,
                                    dt::Float64, ng::Int, ns::Int, ny::Int,
                                    sph::Bool, lrad::Bool, lchem::Bool, has_nuc::Bool,
                                    ext_halo::Union{Nothing,ExternalHalo};
                                    nuc_pre_θ::Union{Nothing,Vector{EosLteNucPrecomp}} = nothing,
                                    lcache::Union{Nothing,LRespCache} = nothing,
                                    freeze_nonlocal::Bool = false,
                                    N_out_H::Union{Nothing,Vector{T}} = nothing,
                                    N_out_He1::Union{Nothing,Vector{T}} = nothing,
                                    N_out_He2::Union{Nothing,Vector{T}} = nothing,
                                    F_out::Union{Nothing,AbstractVector{T}} = nothing,
                                    diag_out::Union{Nothing,AbstractDict{Symbol,Any}} = nothing) where {T<:Real}
    nz = st.nz
    nb = nz + 1
    kapR_z = diag_out === nothing ? nothing : fill(NaN, nz)   # sink: Rosseland-mean extinction without conduction
    gam1_z = Vector{T}(undef, nz)
    del_z  = Vector{T}(undef, nz)
    cp_z   = Vector{T}(undef, nz)
    Ptot_z = Vector{T}(undef, nz)
    cs_z   = Vector{T}(undef, nz)
    kap_z  = Vector{T}(undef, nz)
    w_ross = lrad && ng > 1 ? Vector{T}(undef, ng) : Vector{T}(undef, 0)
    @inbounds for k in 1:nz
        Yk = ny == NNUC_NS ? view(Yθ, :, k) : (has_nuc ? view(st.Y_nuc, :, k) : nothing)
        if lchem
            Ek = lrad ? view(Eθ, :, k) : Vector{T}(undef, 0)
            NoH   = N_out_H   === nothing ? zero(T) : N_out_H[k]
            NoHe1 = N_out_He1 === nothing ? zero(T) : N_out_He1[k]
            NoHe2 = N_out_He2 === nothing ? zero(T) : N_out_He2[k]
            g1k, dk, cpk, Pk, csk = _zone_conv_thermo_lresp(
                dθ[k], Tθ[k], view(xθ, :, k), Ek, N_H2_col[k], NoH, NoHe1, NoHe2,
                rθ[k], rθ[k + 1], 0.5 * (mθ[k] + mθ[k + 1]), 0.5 * (wθ[k] + wθ[k + 1]),
                cfg, ng, ns, sph, lrad, ext_halo; Y_nuc = Yk,
                entry = lcache === nothing ? nothing : lcache.entries[k], freeze_nonlocal,
            )
        else
            pre_k = nuc_pre_θ === nothing ? nothing : nuc_pre_θ[k]
            g1k, dk, cpk, Pk, csk = _zone_conv_thermo(dθ[k], Tθ[k], cfg, Yk, lte_tab, lrad; nuc_pre = pre_k)
        end
        gam1_z[k] = g1k
        del_z[k]  = dk
        cp_z[k]   = cpk
        Ptot_z[k] = Pk
        cs_z[k]   = csk
        if lrad
            if ng == 1
                kapR_z === nothing || (kapR_z[k] = pval(chi_m[1, k]))
                kap_z[k] = lcond ? one(T) / (one(T) / chi_m[1, k] + inv_kappa_cond(kcond[k])) : chi_m[1, k]
            else
                # Exact multigroup Rosseland mean opacity across all ng groups (reduces to chi_m[1,k] for ng=1)
                planck_dB_group_fracs!(w_ross, Tθ[k], ng, cfg.radiation.edges_ev)
                inv_kR = zero(T)
                w_sum  = zero(T)
                for g in 1:ng
                    inv_kR += w_ross[g] / chi_m[g, k]
                    w_sum  += w_ross[g]
                end
                # The blob's thermal diffusion (TDC) is a diffusion-limit quantity: it carries the photon AND the
                # electron-conduction flux, 1/κ_tot = 1/κ_R,rad + 1/κ_cond (conduction is not in chi_m).
                kapR_z === nothing || (kapR_z[k] = pval(w_sum / inv_kR))
                lcond && (inv_kR += w_sum * inv_kappa_cond(kcond[k]))
                kap_z[k] = w_sum / inv_kR
            end
        else
            χk, _, _ = eval_opacity(dθ[k], Tθ[k], cfg; Y_nuc = Yk)
            kap_z[k] = lcond ? one(T) / (one(T) / χk + inv_kappa_cond(kcond[k])) : χk
        end
    end

    a_if   = zeros(T, nb)
    U_if   = zeros(T, nb)
    sup_if = zeros(T, nb)
    ell_if = zeros(T, nb)
    eps_if = zeros(T, nb)
    has_g  = fill(false, nb)
    fill!(D_if, zero(T))

    @inbounds for j in 2:nz
        rho_j  = 0.5 * (dθ[j - 1] + dθ[j])
        T_j    = 0.5 * (Tθ[j - 1] + Tθ[j])
        P_j    = 0.5 * (Ptot_z[j - 1] + Ptot_z[j])
        gam1_j = 0.5 * (gam1_z[j - 1] + gam1_z[j])
        del_j  = 0.5 * (del_z[j - 1] + del_z[j])
        cp_j   = 0.5 * (cp_z[j - 1] + cp_z[j])
        kap_j  = 0.5 * (kap_z[j - 1] + kap_z[j])
        cs_j   = 0.5 * (cs_z[j - 1] + cs_z[j])
        drc    = rcθ[j] - rcθ[j - 1]

        m_gj  = ext_halo === nothing ? mθ[j] : (mθ[j] + halo_mass(ext_halo, rθ[j]))
        g_raw = grav_accel(rθ[j], m_gj, rho_j, P_j, 0.5 * (eθ[j - 1] + eθ[j]), cfg.hydro.gravity, sph)
        if pval(g_raw) <= 0.0
            # Zero gravity: convection cannot drive buoyancy; R_tdc[j] = wn[j], D_if[j] = 0
            F_conv[j] = zero(T)
            D_if[j]   = zero(T)
            continue
        end
        has_g[j] = true
        HP_raw = P_j / (rho_j * g_raw)
        HP_j   = sph ? (HP_raw * rθ[j] / (HP_raw + rθ[j])) : HP_raw
        ell_j  = cfg.convection.alpha_mlt * HP_j
        ell_if[j] = ell_j

        ΔlnP    = _log_nn(Ptot_z[j] / Ptot_z[j - 1])
        Δlnρ    = _log_nn(dθ[j] / dθ[j - 1])
        ΔlnP_hs = drc / HP_j
        sup_j, _ = blob_sup(ΔlnP, Δlnρ, gam1_j, del_j, ΔlnP_hs)
        a_j, U_j = tdc_ay(ell_j, g_raw, del_j, HP_j, cp_j, rho_j, kap_j, T_j)
        a_if[j]   = a_j
        U_if[j]   = U_j
        sup_if[j] = sup_j
        eps_if[j] = cfg.convection.fb_eps * cs_j
        F_conv[j] = tdc_flux(wθ[j], a_j, U_j, sup_j, ell_j, rho_j, cp_j, T_j, HP_j, tdc_par)
        # Smooth non-negative turbulent diffusivity D_if = (α_D / 3) ℓ w_+ [cm² s⁻¹]
        w_pos   = 0.5 * (wθ[j] + sqrt(wθ[j] * wθ[j] + (1e-12 * cs_j)^2))
        D_if[j] = (tdc_par.α_D / 3.0) * ell_j * w_pos
    end

    ell_z = Vector{T}(undef, nz)
    @inbounds for k in 1:nz
        el = if k == 1
            nz >= 2 ? ell_if[2] : (rθ[2] - rθ[1])
        elseif k == nz
            ell_if[nz]
        else
            0.5 * (ell_if[k] + ell_if[k + 1])
        end
        ell_z[k] = pval(el) > 0.0 ? el : (rθ[k + 1] - rθ[k])
    end

    dVdt  = [Aθ[k + 1] * uθ[k + 1] - Aθ[k] * uθ[k] for k in 1:nz]
    G_tdc = TDCGeom(nz, rθ, Azθ, dmn, dm_old, dmdt, dVdt)
    B_tdc = TDCBack(a_if, U_if, sup_if, ell_if, dθ, ell_z)
    F_tdc = Vector{T}(undef, nb)
    tdc_F!(F_tdc, wn, w_old, G_tdc, B_tdc, dt, tdc_par)
    F_out === nothing || copyto!(F_out, F_tdc)
    if diag_out !== nothing
        _sink!(diag_out, :kapR, kapR_z); _sink!(diag_out, :kap_tot, kap_z); _sink!(diag_out, :ell_if, ell_if)
        _sink!(diag_out, :sup_if, sup_if); _sink!(diag_out, :gam1, gam1_z); _sink!(diag_out, :delta, del_z)
        _sink!(diag_out, :cp, cp_z); _sink!(diag_out, :cs_tdc, cs_z); _sink!(diag_out, :a_if, a_if); _sink!(diag_out, :U_if, U_if)
        _sink!(diag_out, :has_g, Float64.(has_g)); _sink!(diag_out, :F_tdc, F_tdc)
    end
    R_tdc[1]  = wn[1]
    R_tdc[nb] = wn[nb]
    @inbounds for j in 2:nz
        R_tdc[j] = has_g[j] ? fb_smooth(wn[j], F_tdc[j], eps_if[j]) : wn[j]
    end
    Q_tdc, _ = tdc_exchange(wn, w_old, G_tdc, B_tdc, dt, tdc_par; Ptc = Ptθ)
    Q_gas .= tdc_gas_exchange(Q_tdc)
    return nothing
end

"""Outward-accumulated H₂ column density `N_H2_col[k] = Σ_{m≥k} n_H2[m] Δr[m]` (live Dual partials unless `freeze_nonlocal`)."""
function _accum_h2_col!(N_H2_col::Vector{T}, rθ::Vector{T}, dθ::Vector{T}, xθ::Matrix{T},
                        X::Float64, freeze_nonlocal::Bool) where {T<:Real}
    nz = length(dθ)
    if freeze_nonlocal
        acc_f = 0.0
        @inbounds for k in nz:-1:1
            nH2_k = 0.5 * (value(dθ[k]) * X / M_H) * value(xθ[I_H2, k])
            acc_f += nH2_k * (value(rθ[k + 1]) - value(rθ[k]))
            N_H2_col[k] = T(acc_f)
        end
    else
        acc = zero(T)
        @inbounds for k in nz:-1:1
            nH2_k = 0.5 * (dθ[k] * X / M_H) * xθ[I_H2, k]
            acc += nH2_k * (rθ[k + 1] - rθ[k])
            N_H2_col[k] = acc
        end
    end
    return nothing
end

@noinline function _eval_chem_rad_block!(dx_dt::Matrix{T}, Λ_line::Matrix{T}, nH_z::Vector{T},
                                         N_H2_col::Vector{T},
                                         chi_m::Matrix{T}, kap_P::Matrix{T}, kap_E::Matrix{T},
                                         emiss::Matrix{T}, sig_s_m::Matrix{T},
                                         X_z::Vector{T}, Y_z::Vector{T},
                                         rθ::Vector{T}, dθ::Vector{T}, Tθ::Vector{T},
                                         Eθ::Matrix{T}, xθ::Matrix{T},
                                         cfg::TitanConfig, ng::Int, ns::Int, lrad::Bool;
                                         freeze_nonlocal::Bool = false,
                                         cr_trips_in = nothing,
                                         N_col_H::Union{Nothing,Vector{T}} = nothing,
                                         N_col_He1::Union{Nothing,Vector{T}} = nothing,
                                         N_col_He2::Union{Nothing,Vector{T}} = nothing,
                                         diag_out::Union{Nothing,AbstractDict{Symbol,Any}} = nothing) where {T<:Real}
    nz = length(dθ)
    nHm_s = diag_out === nothing ? nothing : zeros(Float64, nz)    # sink arrays (write-only)
    nHt_s = diag_out === nothing ? nothing : zeros(Float64, nz)
    ne_s  = diag_out === nothing ? nothing : zeros(Float64, nz)
    X  = cfg.microphysics.x_primordial
    Y  = cfg.microphysics.y_primordial
    inc_D = cfg.microphysics.include_deuterium && ns >= 6
    ot = get_opacity_table(max(ng, 1), cfg.radiation.edges_ev)
    pt = ot.pt
    use_mg_opac = lrad && (cfg.microphysics.opacity == :multigroup_primordial)

    # N_H2_col is filled by `_accum_h2_col!` before the zone EOS loop (shared with the TDC pass inputs)

    ng_eff = max(ng, 1)
    b_g   = Vector{T}(undef, ng_eff)
    E_col = Vector{T}(undef, ng_eff)
    χ_col = Vector{T}(undef, ng_eff)
    κP_c  = Vector{T}(undef, ng_eff)
    κE_c  = Vector{T}(undef, ng_eff)
    em_c  = Vector{T}(undef, ng_eff)
    sigS_c = Vector{T}(undef, ng_eff)

    @inbounds for k in 1:nz
        planck_group_fracs!(b_g, Tθ[k], ng_eff, cfg.radiation.edges_ev)
        if lrad
            for g in 1:ng
                E_col[g] = Eθ[g, k]
            end
        else
            E_col[1] = zero(T)
        end

        xHp_k   = xθ[I_HP, k]
        xH2_k   = xθ[I_H2, k]
        xHep_k  = xθ[I_HEP, k]
        xHepp_k = xθ[I_HEPP, k]
        xDp_k   = inc_D ? xθ[I_DP, k] : zero(T)
        xHD_k   = inc_D ? xθ[I_HD, k] : zero(T)

        sp = species_densities(dθ[k], X, Y, xHp_k, xH2_k, xHep_k, xHepp_k;
                               xDp = xDp_k, xHD = xHD_k, include_D = inc_D)
        nH_z[k] = sp.nH
        if nHm_s !== nothing
            nHt_s[k] = pval(sp.nH_tot); ne_s[k] = pval(sp.ne)
        end

        dr_k    = rθ[k + 1] - rθ[k]
        cr_k    = cr_trips_in === nothing ? nothing : cr_trips_in[k]
        E_rhs   = lrad ? E_col : T[]
        pt_rhs  = lrad ? pt : nothing
        NcH_k   = N_col_H   === nothing ? nothing : N_col_H[k]
        NcHe1_k = N_col_He1 === nothing ? nothing : N_col_He1[k]
        NcHe2_k = N_col_He2 === nothing ? nothing : N_col_He2[k]

        rhs = primordial_rhs(dθ[k], Tθ[k], xHp_k, xH2_k, xHep_k, xHepp_k,
                             E_rhs, b_g, pt_rhs;
                             X, Y, xDp = xDp_k, xHD = xHD_k, include_D = inc_D,
                             N_H2_col = N_H2_col[k], dr = dr_k,
                             N_col_H = NcH_k, N_col_He1 = NcHe1_k, N_col_He2 = NcHe2_k,
                             cr_trip = cr_k)
        dx_dt[I_HP, k]   = rhs.dx_Hp
        dx_dt[I_H2, k]   = rhs.dx_H2
        dx_dt[I_HEP, k]  = rhs.dx_Hep
        dx_dt[I_HEPP, k] = rhs.dx_Hepp
        if inc_D
            dx_dt[I_DP, k] = rhs.dx_Dp
            dx_dt[I_HD, k] = rhs.dx_HD
        end

        nHm_s === nothing || (nHm_s[k] = pval(rhs.nHm))
        if use_mg_opac
            eval_multigroup_opacity!(χ_col, κP_c, κE_c, em_c,
                                     dθ[k], Tθ[k], E_col, b_g,
                                     sp.nH, sp.nHp, sp.nH2, sp.nHe, sp.nHep, sp.nHepp,
                                     sp.ne, rhs.nHm, ot;
                                     X = X_z[k], Y = Y_z[k], N_H2_col = N_H2_col[k],
                                     lnK_Hm1 = rhs.lnK_Hm1,
                                     cr_trip = rhs.cr_trip,
                                     sig_s_out = sigS_c)
            for g in 1:ng
                chi_m[g, k]   = χ_col[g]
                kap_P[g, k]   = κP_c[g]
                kap_E[g, k]   = κE_c[g]
                emiss[g, k]   = em_c[g]
                sig_s_m[g, k] = sigS_c[g]
            end
        end

        # Non-LTE H₂ + HD + unified multilevel CR atomic line + 2-photon cooling (ng ≥ 1 AND ng == 0)!
        E_ir  = lrad ? E_col[pt.g_ir] : zero(T); b_ir = b_g[pt.g_ir]
        Λ_ir = h2_cooling_analytic(Tθ[k], sp.nH, sp.nH2, sp.nHe, sp.nHp, sp.ne, E_ir, b_ir)
        if inc_D
            Λ_ir += hd_cooling(Tθ[k], sp.nH, sp.nH2, sp.nHD, E_ir, b_ir)
        end
        for g in 1:ng_eff
            Λ_line[g, k] = zero(T)
        end
        Λ_line[pt.g_ir, k] += Λ_ir
        cr_t = rhs.cr_trip
        if lrad
            for g in 1:ng_eff
                Λ_line[g, k] += cr_t.H.Λ_bb_g[g] + cr_t.He1.Λ_bb_g[g] + cr_t.He2.Λ_bb_g[g]
            end
        else
            # Zero radiation groups: total atomic line + 2-photon + recombination cooling goes into gas cooling
            Λ_line[1, k] += cr_t.H.Λ_bb_tot + cr_t.He1.Λ_bb_tot + cr_t.He2.Λ_bb_tot +
                            cr_t.H.Λ_rec + cr_t.He1.Λ_rec + cr_t.He2.Λ_rec
        end
    end
    if diag_out !== nothing
        _sink!(diag_out, :nHm, nHm_s); _sink!(diag_out, :nH_tot, nHt_s); _sink!(diag_out, :ne, ne_s)
    end
    return nothing
end

"""Precompute immutable primal `eos_lte_nuc` equilibrium & IFT LU per zone at `δ = 0` for `assemble_band!` / `gmres_solve!`."""
function precomp_nuc_eos(st::SimState, old::OldStageData, cfg::TitanConfig, θ::Float64)
    if cfg.microphysics.kinetics == :primordial_coupled
        # Coupled kinetics has no nuclear-EOS precompute; the per-iteration state is the exact memo of the
        # TDC linear-response base pass (see `LRespCache`), reused by residual!/jv_ad!/assemble_band!.
        return (cfg.convection.enabled && cfg.microphysics.eos != :ideal) ? LRespCache(st.nz) : nothing
    end
    if cfg.microphysics.eos != :free_energy || st.nnuc != NNUC_NS
        return nothing
    end
    nz = st.nz
    need_J = cfg.convection.enabled
    pre_n = Vector{EosLteNucPrecomp}(undef, nz)
    Ybuf = Vector{Float64}(undef, NNUC_NS)
    @inbounds for k in 1:nz
        for i in 1:NNUC_NS
            Ybuf[i] = st.Y_nuc[i, k] > 0.0 ? st.Y_nuc[i, k] : 1.0e-30
        end
        pre_n[k] = precomp_eos_lte_nuc(st.rho[k], st.T[k], Ybuf, NUC_ZZ, NUC_AA; with_derivs = (need_J && θ == 1.0))
    end
    if θ == 1.0
        return (pre_n, pre_n)
    end
    pre_θ = Vector{EosLteNucPrecomp}(undef, nz)
    @inbounds for k in 1:nz
        ρθ = θ * st.rho[k] + (1.0 - θ) * old.rho[k]
        Tθ = θ * st.T[k]   + (1.0 - θ) * old.T[k]
        for i in 1:NNUC_NS
            yn = st.Y_nuc[i, k] > 0.0 ? st.Y_nuc[i, k] : 1.0e-30
            Ybuf[i] = θ * yn + (1.0 - θ) * old.Y_nuc[i, k]
        end
        pre_θ[k] = precomp_eos_lte_nuc(ρθ, Tθ, Ybuf, NUC_ZZ, NUC_AA; with_derivs = need_J)
    end
    return (pre_n, pre_θ)
end

# Diagnostic output sink (explorer frame recorder): `nothing` by default; with a `Dict{Symbol,Any}` it receives Float64 copies of
# locals that the residual computes anyway.  Write-only: no value of the residual depends on it.
@inline _sink!(::Nothing, ::Symbol, A) = nothing
@inline function _sink!(d::AbstractDict, key::Symbol, A)
    d[key] = A isa AbstractArray ? Float64.(pval.(A)) : Float64(pval(A))
    return nothing
end

"""
Evaluate the full implicit residual `R` (length `neqn * (nz + 1)`) at `state ⊕ δ` for
a θ-step of duration `dt` from `old::OldStageData`.
"""
function residual!(R::AbstractVector{T}, δ::AbstractVector{T},
                   st::SimState, old::OldStageData, sc::NewtonScales,
                   cfg::TitanConfig, bc::BoundarySpec, L::EqLayout,
                   dt::Float64, θ::Float64;
                   u_grid_prescribed::Union{Nothing,Vector{Float64}} = nothing,
                   freeze_nonlocal::Bool = false,
                   eos_nuc_pre = nothing,
                   tdc_F_out::Union{Nothing,AbstractVector{T}} = nothing,   # tdc_F_out: receives the TDC operator F_tdc (nb), for the FB-row merit scale
                   diag_out::Union{Nothing,AbstractDict{Symbol,Any}} = nothing) where {T<:Real}   # diag_out: write-only diagnostic sink (see `_sink!`)
    nz   = st.nz
    nb   = nz + 1
    ng   = L.ng
    ns   = L.ns
    ny   = L.ny
    neqn = L.neqn
    sph  = is_spherical(cfg.mesh)
    lrad = cfg.radiation.enabled && ng > 0
    lchem = ns > 0
    inc_D = lchem && cfg.microphysics.include_deuterium && ns >= 6
    lnuc  = ny == NNUC_NS && st.nnuc == NNUC_NS
    ltdc  = cfg.convection.enabled && L.iw > 0
    lte_tab = _lte_tab_for(cfg, st)
    has_nuc = st.nnuc == NNUC_NS

    # --- 1. Unpack trial state (positive-by-construction ρ, T, E_g, x_chem, Y_nuc) ---
    rn  = Vector{T}(undef, nb)
    mn  = Vector{T}(undef, nb)
    un  = Vector{T}(undef, nb)
    wn  = Vector{T}(undef, nb)
    dn  = Vector{T}(undef, nz)
    Tn  = Vector{T}(undef, nz)
    En  = Matrix{T}(undef, ng, nz)
    Fn  = Matrix{T}(undef, ng, nb)
    xn  = Matrix{T}(undef, ns, nz)
    Yn  = Matrix{T}(undef, lnuc ? ny : 0, nz)

    @inbounds for j in 1:nb
        off = (j - 1) * neqn
        rn[j] = st.r[j] + sc.s_r[j] * δ[off + L.ir]
        mn[j] = st.m[j] + sc.s_m[j] * δ[off + L.im]
        un[j] = st.u[j] + sc.s_u[j] * δ[off + L.iu]
        wn[j] = ltdc ? (st.w[j] + sc.s_w[j] * δ[off + L.iw]) : zero(T)
        for g in 1:ng
            Fn[g, j] = st.F[g, j] + sc.s_F[g, j] * δ[off + idx_F(L, g)]
        end
        if j <= nz
            dn[j] = st.rho[j] * exp(δ[off + L.id])
            Tn[j] = st.T[j]   * exp(δ[off + L.it])
            for g in 1:ng
                En[g, j] = st.E[g, j] * posmap(δ[off + idx_E(L, g)])
            end
            if lchem
                sp = unpack_species_softmax(view(st.x_chem, :, j),
                                            view(δ, (off + L.ix0 + 1):(off + L.ix0 + ns)), inc_D)
                xn[I_HP, j]   = sp.xHp
                xn[I_H2, j]   = sp.xH2
                xn[I_HEP, j]  = sp.xHep
                xn[I_HEPP, j] = sp.xHepp
                if inc_D
                    xn[I_DP, j] = sp.xDp
                    xn[I_HD, j] = sp.xHD
                end
            end
            if lnuc
                for i in 1:ny
                    y0 = st.Y_nuc[i, j] > 0.0 ? st.Y_nuc[i, j] : 1.0e-30
                    Yn[i, j] = y0 * posmap(δ[off + idx_Y(L, i)])
                end
            end
        end
    end

    # --- 2. Time-centred (θ-weighted) geometry, kinematics & EOS ---
    rθ = Vector{T}(undef, nb)
    uθ = Vector{T}(undef, nb)
    mθ = Vector{T}(undef, nb)
    wθ = Vector{T}(undef, nb)
    Aθ = Vector{T}(undef, nb)
    ug = Vector{T}(undef, nb)
    ur = Vector{T}(undef, nb)
    @inbounds for j in 1:nb
        rθ[j] = θ * rn[j] + (1.0 - θ) * old.r[j]
        uθ[j] = θ * un[j] + (1.0 - θ) * old.u[j]
        mθ[j] = θ * mn[j] + (1.0 - θ) * old.m[j]
        wθ[j] = ltdc ? (θ * wn[j] + (1.0 - θ) * old.w[j]) : zero(T)
        Aθ[j] = face_area(rθ[j], sph)
        ug[j] = (rn[j] - old.r[j]) / dt
        ur[j] = uθ[j] - ug[j]
    end

    dVn = Vector{T}(undef, nz)
    dVθ = Vector{T}(undef, nz)
    dmn = Vector{T}(undef, nz)
    dmθ = Vector{T}(undef, nz)
    rcθ = Vector{T}(undef, nz)
    Azθ = Vector{T}(undef, nz)
    dθ  = Vector{T}(undef, nz)
    Tθ  = Vector{T}(undef, nz)
    Eθ  = Matrix{T}(undef, ng, nz)
    xθ  = Matrix{T}(undef, ns, nz)
    Yθ  = Matrix{T}(undef, lnuc ? ny : 0, nz)
    pn  = Vector{T}(undef, nz)
    en  = Vector{T}(undef, nz)
    pθ  = Vector{T}(undef, nz)
    eθ  = Vector{T}(undef, nz)
    csθ = Vector{T}(undef, nz)
    Ptθ = zeros(T, nz)
    tdc_par = _tdc_par(cfg)
    reuse_cr = lchem
    cr_trips = reuse_cr ? Vector{Any}(undef, nz) : nothing

    @inbounds for k in 1:nz
        dVn[k] = zone_volume(rn[k], rn[k + 1], sph)
        dVθ[k] = zone_volume(rθ[k], rθ[k + 1], sph)
        dmn[k] = dn[k] * dVn[k]
        dmθ[k] = θ * dmn[k] + (1.0 - θ) * old.dm[k]
        rcθ[k] = 0.5 * (rθ[k] + rθ[k + 1])
        Azθ[k] = face_area(rcθ[k], sph)
        dθ[k]  = θ * dn[k] + (1.0 - θ) * old.rho[k]
        Tθ[k]  = θ * Tn[k] + (1.0 - θ) * old.T[k]
        if lrad
            for g in 1:ng
                Eθ[g, k] = θ * En[g, k] + (1.0 - θ) * old.E[g, k]
            end
        end
        if lchem
            for s in 1:ns
                xθ[s, k] = θ * xn[s, k] + (1.0 - θ) * old.x_chem[s, k]
            end
        end
        if lnuc
            for i in 1:ny
                Yθ[i, k] = θ * Yn[i, k] + (1.0 - θ) * old.Y_nuc[i, k]
            end
        end
    end

    # Outward cumulative Lyman-line columns N_col_s[k] = Σ_{m≥k} n_s[m] Δr[m] (matching N_H2_col!)
    N_col_H_n   = lchem ? Vector{T}(undef, nz) : nothing
    N_col_He1_n = lchem ? Vector{T}(undef, nz) : nothing
    N_col_He2_n = lchem ? Vector{T}(undef, nz) : nothing
    N_col_H_θ   = lchem ? Vector{T}(undef, nz) : nothing
    N_col_He1_θ = lchem ? Vector{T}(undef, nz) : nothing
    N_col_He2_θ = lchem ? Vector{T}(undef, nz) : nothing
    N_out_H_θ   = lchem ? Vector{T}(undef, nz) : nothing
    N_out_He1_θ = lchem ? Vector{T}(undef, nz) : nothing
    N_out_He2_θ = lchem ? Vector{T}(undef, nz) : nothing
    if lchem
        inc_D = cfg.microphysics.include_deuterium && ns >= 6
        X_p   = cfg.microphysics.x_primordial
        Y_p   = cfg.microphysics.y_primordial
        if θ == 1.0
            accum_lyman_cols!(N_col_H_n, N_col_He1_n, N_col_He2_n,
                              N_out_H_θ, N_out_He1_θ, N_out_He2_θ,
                              rn, dn, xn, X_p, Y_p, inc_D, freeze_nonlocal)
            N_col_H_θ   = N_col_H_n
            N_col_He1_θ = N_col_He1_n
            N_col_He2_θ = N_col_He2_n
        else
            accum_lyman_cols!(N_col_H_n, N_col_He1_n, N_col_He2_n,
                              nothing, nothing, nothing,
                              rn, dn, xn, X_p, Y_p, inc_D, freeze_nonlocal)
            accum_lyman_cols!(N_col_H_θ, N_col_He1_θ, N_col_He2_θ,
                              N_out_H_θ, N_out_He1_θ, N_out_He2_θ,
                              rθ, dθ, xθ, X_p, Y_p, inc_D, freeze_nonlocal)
        end
    end

    N_H2_col = zeros(T, nz)
    lchem && _accum_h2_col!(N_H2_col, rθ, dθ, xθ, cfg.microphysics.x_primordial, freeze_nonlocal)
    # Per-zone exact memo of the Float64 linear-response base pass (shared by the zone EOS and the TDC block;
    # persistent across residual!/jv_ad!/assemble_band! calls when supplied through `eos_nuc_pre`)
    lcache = (ltdc && lchem) ? (eos_nuc_pre isa LRespCache ? eos_nuc_pre : LRespCache(nz)) : nothing
    merge_f64 = lcache !== nothing && T === Float64 && cfg.microphysics.eos != :ideal
    dual_skip = lcache !== nothing && T !== Float64 && cfg.microphysics.eos != :ideal
    nmemo = lcache !== nothing && θ != 1.0 && cfg.microphysics.eos != :ideal   # n-state (p, e) memo (the θ-state is the base entry)
    lr_empty = Vector{T}(undef, 0)

    @inbounds for k in 1:nz
        Ynk = lnuc ? view(Yn, :, k) : (has_nuc ? view(st.Y_nuc, :, k) : nothing)
        Yθk = lnuc ? view(Yθ, :, k) : (has_nuc ? view(st.Y_nuc, :, k) : nothing)
        xnk = lchem ? view(xn, :, k) : nothing
        xθk = lchem ? view(xθ, :, k) : nothing
        Enk = lrad ? view(En, :, k) : nothing
        Eθk = lrad ? view(Eθ, :, k) : nothing
        pre_nk = eos_nuc_pre isa Tuple ? eos_nuc_pre[1][k] : nothing
        pre_θk = eos_nuc_pre isa Tuple ? eos_nuc_pre[2][k] : nothing
        # Float64 coupled zone: the θ-state EOS value, CR triplet and the TDC response base are ONE evaluation
        # (same function, same inputs: ρ, T, x, E_g, dr, N_col_*, frozen Y_nuc) from the linear-response Dual pass.
        if merge_f64
            f_loc, ins_k, ex_k = _lresp_setup(dθ[k], Tθ[k], xθk, lrad ? Eθk : lr_empty, N_H2_col[k],
                                              N_out_H_θ[k], N_out_He1_θ[k], N_out_He2_θ[k],
                                              rθ[k + 1] - rθ[k], cfg, ng, ns, lrad, Yθk)
            v_k = Float64[pval(z) for z in ins_k]
            y_k, _, cr_m = lresp_base!(lcache.entries[k], f_loc, v_k, 2 + ns, ex_k, cfg)
            p_m = y_k[1]; u_m = y_k[2]
            cs_m = sqrt(max((5.0 / 3.0) * p_m / dθ[k], zero(p_m / dθ[k])))
        end
        # Dual pass whose zone inputs ALL have zero partials (e.g. the other colours of `assemble_band!`): the zone's
        # EOS outputs are constants, equal to the memoized Float64 base of the same inputs (exact, partials = 0).
        # θ-state: the memoized base; n-state at θ ≠ 1: the memoized (p, e) of the same bit-equal inputs.
        skip_dual = false
        ent_θ = nothing
        if dual_skip
            f_loc, ins_k, ex_k = _lresp_setup(dθ[k], Tθ[k], xθk, lrad ? Eθk : lr_empty, N_H2_col[k],
                                              N_out_H_θ[k], N_out_He1_θ[k], N_out_He2_θ[k],
                                              rθ[k + 1] - rθ[k], cfg, ng, ns, lrad, Yθk)
            if all(_no_partials, ins_k) && (Yθk === nothing || all(_no_partials, Yθk))
                v_k = Float64[pval(z) for z in ins_k]
                ent_θ = lresp_lookup(lcache.entries[k], v_k, ex_k, cfg)
            end
        end
        if ent_θ !== nothing
            p_c = ent_θ.y[1]; u_c = ent_θ.y[2]
            cs_c = convert(T, sqrt(max((5.0 / 3.0) * p_c / pval(dθ[k]), zero(p_c))))
            cr_c = _lift_const(T, ent_θ.aux)
            if θ == 1.0
                pn[k] = convert(T, p_c); en[k] = convert(T, u_c)
                cs_n = cs_c; cr_k = cr_c
                skip_dual = true
            end
        end
        if !skip_dual && merge_f64 && θ == 1.0
            pn[k] = p_m; en[k] = u_m; cs_n = cs_m; cr_k = cr_m
        elseif !skip_dual
            nkey = nothing; pe_n = nothing
            if nmemo
                nkey = Float64[]
                _key_push!(nkey, dn[k]); _key_push!(nkey, Tn[k]); _key_push!(nkey, xnk); _key_push!(nkey, Enk)
                _key_push!(nkey, N_col_H_n[k]); _key_push!(nkey, N_col_He1_n[k]); _key_push!(nkey, N_col_He2_n[k])
                _key_push!(nkey, rn[k + 1] - rn[k]); _key_push!(nkey, Ynk)
                if dual_skip && _const_in(dn[k]) && _const_in(Tn[k]) && _const_in(xnk) && _const_in(Enk) &&
                   _const_in(N_col_H_n[k]) && _const_in(N_col_He1_n[k]) && _const_in(N_col_He2_n[k]) &&
                   _const_in(rn[k + 1] - rn[k]) && _const_in(Ynk)
                    pe_n = lresp_nlookup(lcache.entries[k], nkey, cfg)
                end
            end
            if pe_n !== nothing
                pn[k] = convert(T, pe_n[1]); en[k] = convert(T, pe_n[2])
            else
                pn[k], en[k], cs_n, cr_k = _eval_eos_cr(dn[k], Tn[k], cfg; Y_nuc = Ynk, x_chem = xnk, lte_tab,
                                                        E_g = Enk, dr = rn[k + 1] - rn[k],
                                                        N_col_H   = lchem ? N_col_H_n[k]   : nothing,
                                                        N_col_He1 = lchem ? N_col_He1_n[k] : nothing,
                                                        N_col_He2 = lchem ? N_col_He2_n[k] : nothing,
                                                        nuc_pre = pre_nk)
                nmemo && lresp_nstore!(lcache.entries[k], nkey, Float64(pval(pn[k])), Float64(pval(en[k])), cfg)
            end
        end
        pθ[k] = θ * pn[k] + (1.0 - θ) * old.p_gas[k]
        eθ[k] = θ * en[k] + (1.0 - θ) * old.e_int[k]
        if θ == 1.0
            csθ[k] = cs_n
            reuse_cr && (cr_trips[k] = cr_k)
        elseif merge_f64
            csθ[k] = cs_m
            reuse_cr && (cr_trips[k] = cr_m)
        elseif ent_θ !== nothing
            csθ[k] = cs_c
            reuse_cr && (cr_trips[k] = cr_c)
        else
            _, _, csθ[k], cr_θ = _eval_eos_cr(dθ[k], Tθ[k], cfg; Y_nuc = Yθk, x_chem = xθk, lte_tab,
                                              E_g = Eθk, dr = rθ[k + 1] - rθ[k],
                                              N_col_H   = lchem ? N_col_H_θ[k]   : nothing,
                                              N_col_He1 = lchem ? N_col_He1_θ[k] : nothing,
                                              N_col_He2 = lchem ? N_col_He2_θ[k] : nothing,
                                              nuc_pre = pre_θk)
            reuse_cr && (cr_trips[k] = cr_θ)
        end
        if ltdc
            Pt_n   = tdc_pturb(wn[k], wn[k + 1], dn[k], tdc_par)
            Ptθ[k] = θ * Pt_n + (1.0 - θ) * old.P_turb[k]
        end
    end

    _sink!(diag_out, :cs, csθ); _sink!(diag_out, :p_gas, pθ); _sink!(diag_out, :e_int, eθ); _sink!(diag_out, :P_turb, Ptθ)
    _sink!(diag_out, :dm, dmθ)

    # --- 3. Artificial viscosity: TITAN tensor stress qf, momentum force and compatible viscous heating ---
    # Port of TITAN `viscous` as in popiii-proto (julia/TitanResid.jl; heating in the compatible ECOMPAT form of
    # TitanResidFast.jl); see `av_stress`. qf[k] = stress of zone k; r3z[k] = r̄_k^{3μ/2} (μ = 2 spherical, 0 planar);
    # node work flux vnode(k, j) = cA r3z[k] u_j / r_j^{μ/2} (cA = 4π: TITAN's per-steradian rows × 4π).
    # Momentum force at node j: cA r_j^{-μ/2} (r3z[j] qf[j] - r3z[j-1] qf[j-1]); energy-row term of zone k: qf (vhi - vlo) (= -heating ≤ 0, see av_stress)
    # is minus the exact discrete work of that force (summation by parts): Σ_j u_j F_j + Σ_k term_k = boundary power (EnergyLedger).
    qf_av   = Vector{T}(undef, nz)
    av_act  = (T === Float64 && AV_ACTIVE_LOG[] !== nothing) ? Vector{Bool}(undef, nz) : nothing
    r3z     = Vector{T}(undef, nz)
    av_heat = Vector{T}(undef, nz)
    cA_av   = sph ? 4.0 * π : 1.0
    @inbounds for k in 1:nz
        # u/r at the lower node: regular centre (r[1] = 0, u[1] = 0) uses the limit u[2]/r[2] (proto REGULAR_CENTRE `uor`)
        uork = !sph ? zero(T) : ((cfg.mesh.regular_centre && k == 1) ? uθ[2] / rθ[2] : uθ[k] / rθ[k])
        qf_av[k], _, act_k = av_stress(cfg.hydro, rθ[k], rθ[k + 1], uθ[k], uθ[k + 1], uork, dθ[k], csθ[k],
                                       Aθ[k], Aθ[k + 1], dVθ[k], sph;
                                       frozen = (T === Float64 && AV_FREEZE[] !== nothing) ? AV_FREEZE[][k] : nothing)
        (T === Float64 && av_act !== nothing) && (av_act[k] = act_k)
        r3z[k] = sph ? rcθ[k] * rcθ[k] * rcθ[k] : one(T)
        cfg.hydro.hydrostatic && (qf_av[k] = zero(T))   # proto: no AV stress in hydrostatic momentum rows, hence no viscous heating (the pairing)
    end
    av_act !== nothing && push!(AV_ACTIVE_LOG[], av_act)
    outer_has_row = bc.outer_kind in (:free, :constant_p)
    @inbounds for k in 1:nz
        # node 1 has no momentum row (wall / centre / piston): boundary power A u qf (EnergyLedger); same at a wall/inflow outer node
        vlo = k == 1 ? Aθ[1] * uθ[1] : (sph ? cA_av * r3z[k] * uθ[k] / rθ[k] : uθ[k])
        vhi = (k == nz && !outer_has_row) ? Aθ[nz + 1] * uθ[nz + 1] :
              (sph ? cA_av * r3z[k] * uθ[k + 1] / rθ[k + 1] : uθ[k + 1])
        av_heat[k] = qf_av[k] * (vhi - vlo)
    end

    # --- 4. Advective mass fluxes & upwinded face states ---
    dmdt   = Vector{T}(undef, nb)
    e_face = Vector{T}(undef, nb)
    dmdt[1] = zero(T)
    e_face[1] = eθ[1]
    @inbounds for j in 2:nz
        if cfg.mesh.mode == :lagrangian
            dmdt[j]   = zero(T)
            e_face[j] = zero(T)
        else
            rho_f     = vanleer_face(dθ, rθ, rcθ, ur[j], j, nz)
            dmdt[j]   = Aθ[j] * ur[j] * rho_f
            e_face[j] = vanleer_face(eθ, rθ, rcθ, ur[j], j, nz)
        end
    end
    if bc.outer_kind == :inflow
        rho_in = bc.rho_outer
        Y_out  = lnuc ? view(old.Y_nuc, :, nz) : (has_nuc ? view(st.Y_nuc, :, nz) : nothing)
        x_out  = lchem ? view(old.x_chem, :, nz) : nothing
        _, e_in, _ = eval_eos(rho_in, bc.T_outer, cfg; Y_nuc = Y_out, x_chem = x_out, lte_tab)
        v_out = ur[nb]
        if value(v_out) < 0.0
            dmdt[nb]   = Aθ[nb] * v_out * rho_in
            e_face[nb] = T(e_in)
        else
            dmdt[nb]   = Aθ[nb] * v_out * dθ[nz]
            e_face[nb] = eθ[nz]
        end
    else
        dmdt[nb]   = zero(T)
        e_face[nb] = eθ[nz]
    end

    dm_z = Vector{T}(undef, nz)
    u_z  = Vector{T}(undef, nz)
    @inbounds for k in 1:nz
        dm_z[k] = 0.5 * (dmdt[k] + dmdt[k + 1])
        if value(dm_z[k]) >= 0.0
            if k > 1
                dm_u = (uθ[k] - uθ[k - 1]) / (rθ[k] - rθ[k - 1])
                dp_u = (uθ[k + 1] - uθ[k]) / (rθ[k + 1] - rθ[k])
                su = value(dm_u) * value(dp_u) > 0.0 ? (2.0 * dm_u * dp_u / (dm_u + dp_u)) : zero(dm_u)
                u_z[k] = uθ[k] + su * (rcθ[k] - rθ[k])
            else
                u_z[k] = uθ[k]
            end
        else
            if k < nz
                dm_u = (uθ[k + 1] - uθ[k]) / (rθ[k + 1] - rθ[k])
                dp_u = (uθ[k + 2] - uθ[k + 1]) / (rθ[k + 2] - rθ[k + 1])
                su = value(dm_u) * value(dp_u) > 0.0 ? (2.0 * dm_u * dp_u / (dm_u + dp_u)) : zero(dm_u)
                u_z[k] = uθ[k + 1] - su * (rθ[k + 1] - rcθ[k])
            else
                u_z[k] = uθ[k + 1]
            end
        end
    end

    # --- 5. Radiation opacities, primordial kinetics, nuclear burning, Bézier VEF ---
    Fθ      = Matrix{T}(undef, ng, nb)
    chi_m   = Matrix{T}(undef, ng, nz)
    kap_P   = Matrix{T}(undef, ng, nz)
    kap_E   = Matrix{T}(undef, ng, nz)
    emiss   = Matrix{T}(undef, ng, nz)
    sig_s_m = zeros(T, ng, nz)
    # Electron conduction is a gas-energy heat flux of the conduction model itself, the Cassisi et al. (2007) table (the only
    # model; `kappa_cond_comp`: zero below its edges, typed trial failure above), independent of the radiative opacity model.
    lcond   = true
    kcond   = zeros(T, nz)           # Cassisi (2007) electron-conduction opacity [cm² g⁻¹]
    X_z     = Vector{T}(undef, nz)   # composition moments (comp_moments: the same source as `eval_opacity`)
    Y_z     = Vector{T}(undef, nz)
    @inbounds for k in 1:nz
        Yck = lnuc ? view(Yθ, :, k) : (has_nuc ? view(st.Y_nuc, :, k) : nothing)
        _, z2y_c, X_c, Y_c = comp_moments(cfg, Yck)
        X_z[k] = X_c; Y_z[k] = Y_c
        lcond && (kcond[k] = kappa_cond_comp(dθ[k], Tθ[k], X_c, Y_c, z2y_c))
    end
    f_edd   = Matrix{T}(undef, ng, nz)
    h_edd   = Matrix{T}(undef, ng, nb)
    avchi   = Matrix{T}(undef, ng, nb)
    chi_mom = Matrix{T}(undef, ng, nb)
    g_out   = Vector{T}(undef, ng)
    E_cmb   = Vector{Float64}(undef, ng)
    E_in_rad = Vector{Float64}(undef, ng)

    if lrad
        @inbounds for j in 1:nb, g in 1:ng
            Fθ[g, j] = θ * Fn[g, j] + (1.0 - θ) * old.F[g, j]
        end
    end

    dx_dt    = Matrix{T}(undef, ns, nz)
    Λ_line   = zeros(T, max(ng, 1), nz)
    nH_z     = zeros(T, nz)
    if lchem
        _eval_chem_rad_block!(dx_dt, Λ_line, nH_z, N_H2_col, chi_m, kap_P, kap_E, emiss, sig_s_m, X_z, Y_z,
                              rθ, dθ, Tθ, Eθ, xθ, cfg, ng, ns, lrad;
                              freeze_nonlocal, cr_trips_in = cr_trips,
                              N_col_H = N_col_H_θ, N_col_He1 = N_col_He1_θ, N_col_He2 = N_col_He2_θ,
                              diag_out)
    end

    # Single-pass implicit nuclear rates (feeds BOTH Y_nuc Newton rows AND src_nuc in gas energy row!)
    Ydot_z  = Matrix{T}(undef, lnuc ? ny : 0, nz)
    eps_n_z = zeros(T, nz)
    proc_z  = diag_out === nothing ? nothing : zeros(Float64, 9, nz)   # sink: ε_nuc by process (NucNet `proc_out`)
    if lnuc
        @inbounds for k in 1:nz
            εk, _ = network_rates!(view(Ydot_z, :, k), dθ[k], Tθ[k], view(Yθ, :, k);
                                   proc_out = proc_z === nothing ? nothing : view(proc_z, :, k))
            eps_n_z[k] = εk
        end
        _sink!(diag_out, :eps_nuc, eps_n_z); _sink!(diag_out, :eps_proc, proc_z)
    end

    if lrad
        T_cmb = bc.T_rad_outer >= 0.0 ? bc.T_rad_outer : cfg.radiation.t_cmb
        b_cmb = Vector{Float64}(undef, ng)
        planck_group_fracs!(b_cmb, max(T_cmb, 1e-30), ng, cfg.radiation.edges_ev)
        b_in = Vector{Float64}(undef, ng)
        planck_group_fracs!(b_in, max(bc.T_rad_inner, 1e-30), ng, cfg.radiation.edges_ev)
        F_in_rad = zeros(Float64, ng)
        A1_in = face_area(value(rθ[1]), sph)
        for g in 1:ng
            E_cmb[g] = T_cmb > 0.0 ? A_RAD * T_cmb^4 * b_cmb[g] : 0.0
            if bc.rad_inner == :flux && bc.L_rad_inner > 0.0 && A1_in > 0.0
                F_in_rad[g] = (bc.L_rad_inner / A1_in) * b_in[g]
                E_in_rad[g] = 4.0 * F_in_rad[g] / C_LIGHT
            else
                E_in_rad[g] = bc.T_rad_inner > 0.0 ? A_RAD * bc.T_rad_inner^4 * b_in[g] : 0.0
            end
        end

        if !(lchem && cfg.microphysics.opacity == :multigroup_primordial)
            b_g = Vector{T}(undef, ng)
            @inbounds for k in 1:nz
                planck_group_fracs!(b_g, Tθ[k], ng, cfg.radiation.edges_ev)
                Yk = lnuc ? view(Yθ, :, k) : (has_nuc ? view(st.Y_nuc, :, k) : nothing)
                χk, κPk, κEk = eval_opacity(dθ[k], Tθ[k], cfg; Y_nuc = Yk)
                Btot4pi = 4.0 * SIGMA_SB * Tθ[k]^4
                σsk = χk - κPk
                for g in 1:ng
                    chi_m[g, k]   = χk
                    kap_P[g, k]   = κPk
                    kap_E[g, k]   = κEk
                    emiss[g, k]   = κPk * b_g[g] * Btot4pi
                    sig_s_m[g, k] = pval(σsk) > 0.0 ? σsk : zero(σsk)
                end
            end
        end

        chi_vol = Vector{T}(undef, nz)
        sf_g    = Vector{T}(undef, nz)
        f_col   = Vector{T}(undef, nz)
        h_col   = Vector{T}(undef, nb)
        r_f     = freeze_nonlocal ? Float64[value(rθ[j]) for j in 1:nb] : Float64[]
        chi_vf  = freeze_nonlocal ? Vector{Float64}(undef, nz) : Float64[]
        sf_gf   = freeze_nonlocal ? Vector{Float64}(undef, nz) : Float64[]
        f_colf  = freeze_nonlocal ? Vector{Float64}(undef, nz) : Float64[]
        h_colf  = freeze_nonlocal ? Vector{Float64}(undef, nb) : Float64[]
        pt_rad  = get_photo_table(ng, cfg.radiation.edges_ev)
        g_opt_r = pt_rad.g_opt
        for g in 1:ng
            I_out_f = E_cmb[g] * C_LIGHT / (4.0 * π)
            I_in_f  = E_in_rad[g] * C_LIGHT / (4.0 * π)
            if freeze_nonlocal
                @inbounds for k in 1:nz
                    χk = value(chi_m[g, k])
                    chi_vf[k] = value(dθ[k]) * χk
                    sig_s = value(sig_s_m[g, k])
                    # VEF source S = (η/4π + σ_S J)/(κ_P + σ_S)  (= B_g in an LTE bath; no stimulated term: κ_P is net)
                    sf_gf[k] = vef_source(value(emiss[g, k]), value(kap_P[g, k]), sig_s, value(Eθ[g, k]), value(dθ[k]), value(Tθ[k]))
                end
                res_vef = bezier_eddfac!(f_colf, h_colf, r_f, chi_vf, sf_gf;
                                         I_in = I_in_f, I_out = I_out_f,
                                         inner_reflect = (bc.rad_inner == :reflect),
                                         spherical = sph)
                g_out[g] = T(res_vef.g_out)
                @inbounds for k in 1:nz
                    f_edd[g, k] = T(f_colf[k])
                end
                @inbounds for j in 1:nb
                    h_edd[g, j] = T(h_colf[j])
                end
            else
                @inbounds for k in 1:nz
                    chi_vol[k] = dθ[k] * chi_m[g, k]
                    sig_s = sig_s_m[g, k]
                    sf_g[k] = vef_source(emiss[g, k], kap_P[g, k], sig_s, Eθ[g, k], dθ[k], Tθ[k])
                end
                res_vef = bezier_eddfac!(f_col, h_col, rθ, chi_vol, sf_g;
                                         I_in = T(I_in_f), I_out = T(I_out_f),
                                         inner_reflect = (bc.rad_inner == :reflect),
                                         spherical = sph)
                g_out[g] = res_vef.g_out
                @inbounds for k in 1:nz
                    f_edd[g, k] = f_col[k]
                end
                @inbounds for j in 1:nb
                    h_edd[g, j] = h_col[j]
                end
            end
            @inbounds begin
                avchi[g, 1]  = chi_m[g, 1]
                avchi[g, nb] = chi_m[g, nz]
                chi_mom[g, 1]  = avchi[g, 1]
                chi_mom[g, nb] = avchi[g, nb]
                for j in 2:nz
                    avchi[g, j] = interface_chi(chi_m[g, j - 1], chi_m[g, j],
                                                dmθ[j - 1], dmθ[j], Aθ[j], cfg.radiation.slab_flux)
                    chi_mom[g, j] = avchi[g, j]
                end
            end
        end
    end

    if lrad
        _sink!(diag_out, :chi_m, chi_m); _sink!(diag_out, :kap_P, kap_P); _sink!(diag_out, :kap_E, kap_E)
        _sink!(diag_out, :sig_s, sig_s_m); _sink!(diag_out, :f_edd, f_edd); _sink!(diag_out, :h_edd, h_edd)
        _sink!(diag_out, :g_out, g_out)
    end
    _sink!(diag_out, :kcond, kcond)

    # --- 5b. TDC Convection (LinearResponse in :primordial_coupled + implicit diffusivity D_if) ---
    F_conv = zeros(T, nb)
    Q_gas  = zeros(T, nz)
    R_tdc  = zeros(T, nb)
    D_if   = zeros(T, nb)
    if ltdc
        nuc_pre_θ = eos_nuc_pre isa Tuple ? eos_nuc_pre[2] : nothing
        _eval_tdc_block!(F_conv, Q_gas, R_tdc, D_if,
                         rθ, rcθ, Azθ, Aθ, mθ, uθ, dθ, Tθ, eθ,
                         dmn, old.dm, dmdt, wn, wθ, old.w, Ptθ,
                         chi_m, kcond, lcond, Eθ, xθ, Yθ, N_H2_col,
                         st, cfg, lte_tab, tdc_par, dt, ng, ns, lnuc ? ny : 0,
                         sph, lrad, lchem, has_nuc, bc.ext_halo;
                         nuc_pre_θ = nuc_pre_θ, lcache = lcache, freeze_nonlocal,
                         N_out_H = N_out_H_θ, N_out_He1 = N_out_He1_θ, N_out_He2 = N_out_He2_θ,
                         F_out = tdc_F_out, diag_out)
        _sink!(diag_out, :F_conv, F_conv); _sink!(diag_out, :Q_gas, Q_gas); _sink!(diag_out, :D_if, D_if)
    end

    # Precompute interface turbulent mixing conductance C_mix[j] = A_j * ρ_j * D_if[j] / Δr_c [g s⁻¹]
    C_mix = zeros(T, nb)
    if ltdc && (lchem || lnuc)
        @inbounds for j in 2:nz
            rho_j    = 0.5 * (dθ[j - 1] + dθ[j])
            C_mix[j] = Aθ[j] * rho_j * D_if[j] / (rcθ[j] - rcθ[j - 1])
        end
    end

    # --- 6. Assemble Residual Rows ---
    fill!(R, zero(T))

    # 6a. GRID EQUATION (IR) for j = 1..nb
    @inbounds for j in 1:nb
        off = (j - 1) * neqn
        if j == 1 && (cfg.mesh.regular_centre || bc.inner_kind == :wall)
            R[off + L.ir] = rn[1] - old.r[1]
        elseif j == 1 && bc.inner_kind == :piston
            R[off + L.ir] = (rn[1] - old.r[1]) / dt - uθ[1]
        elseif j == nb && bc.outer_kind in (:wall, :inflow)
            R[off + L.ir] = rn[nb] - old.r[nb]
        elseif cfg.mesh.mode == :eulerian
            R[off + L.ir] = rn[j] - old.r[j]
        elseif cfg.mesh.mode == :lagrangian
            R[off + L.ir] = (rn[j] - old.r[j]) / dt - uθ[j]
        elseif cfg.mesh.mode == :prescribed
            vg = u_grid_prescribed === nothing ? 0.0 : u_grid_prescribed[j]
            R[off + L.ir] = (rn[j] - old.r[j]) / dt - vg
        else
            R[off + L.ir] = rn[j] - old.r[j]
        end
    end

    # 6b. MASS EQUATION (IM) for j = 1..nb
    @inbounds begin
        R[L.im] = mn[1] - cfg.mesh.inner_mass
        for j in 2:nb
            off = (j - 1) * neqn
            R[off + L.im] = mn[j] - mn[j - 1] - dmn[j - 1]
        end
    end

    # 6c. CONTINUITY EQUATION (ID) for k = 1..nz (and identity at nb)
    @inbounds for k in 1:nz
        off = (k - 1) * neqn
        R[off + L.id] = (dmn[k] - old.dm[k]) / dt + dmdt[k + 1] - dmdt[k]
    end
    R[(nb - 1) * neqn + L.id] = δ[(nb - 1) * neqn + L.id]

    # 6d. GAS MOMENTUM EQUATION (IU) for j = 1..nb
    @inbounds begin
        if bc.inner_kind == :wall || cfg.mesh.regular_centre
            R[L.iu] = un[1]
        else
            R[L.iu] = un[1] - bc.u_inner
        end
    end
    @inbounds for j in 2:nz
        off  = (j - 1) * neqn
        Mj_n = 0.5 * (dmn[j - 1] + dmn[j])
        Mj_o = 0.5 * (old.dm[j - 1] + old.dm[j])
        Mj_θ = 0.5 * (dmθ[j - 1] + dmθ[j])

        rho_f = 0.5 * (dθ[j - 1] + dθ[j])
        P_tot = 0.5 * (pθ[j - 1] + Ptθ[j - 1] + pθ[j] + Ptθ[j])
        e_tot = 0.5 * (eθ[j - 1] + eθ[j])
        if lrad
            P_rad_m = zero(T); P_rad_p = zero(T)
            E_rad_m = zero(T); E_rad_p = zero(T)
            for g in 1:ng
                P_rad_m += f_edd[g, j - 1] * Eθ[g, j - 1]
                P_rad_p += f_edd[g, j]     * Eθ[g, j]
                E_rad_m += Eθ[g, j - 1]
                E_rad_p += Eθ[g, j]
            end
            P_tot += 0.5 * (P_rad_m + P_rad_p)
            e_tot += 0.5 * (E_rad_m / dθ[j - 1] + E_rad_p / dθ[j])
        end
        m_gj = bc.ext_halo === nothing ? mθ[j] : (mθ[j] + halo_mass(bc.ext_halo, rθ[j]))
        g_j = grav_accel(rθ[j], m_gj, rho_f, P_tot, e_tot, cfg.hydro.gravity, sph)

        rad_frc = zero(T)
        if lrad
            for g in 1:ng
                rad_frc += chi_mom[g, j] * Fθ[g, j] / C_LIGHT
            end
        end

        p_eff_lo = pθ[j - 1] + Ptθ[j - 1]
        p_eff_hi = pθ[j]     + Ptθ[j]
        av_frc   = (sph ? cA_av / rθ[j] : one(T)) * (r3z[j] * qf_av[j] - r3z[j - 1] * qf_av[j - 1])

        w_mom = if cfg.hydro.hydrostatic
            Aθ[j] * (p_eff_hi - p_eff_lo) + g_j * Mj_θ - rad_frc * Mj_θ
        else
            (Mj_n * un[j] - Mj_o * old.u[j]) / dt +
            (dm_z[j] * u_z[j] - dm_z[j - 1] * u_z[j - 1]) +
            Aθ[j] * (p_eff_hi - p_eff_lo) +
            av_frc +
            g_j * Mj_θ -
            rad_frc * Mj_θ
        end
        if cfg.hydro.hydrostatic
            R[off + L.ir] = w_mom
            R[off + L.iu] = (rn[j] - old.r[j]) / dt - uθ[j]
        else
            R[off + L.iu] = w_mom
        end
    end
    @inbounds begin
        off_b = (nb - 1) * neqn
        if bc.outer_kind == :wall
            R[off_b + L.iu] = un[nb]
        elseif bc.outer_kind == :inflow
            R[off_b + L.iu] = un[nb] - bc.u_outer
        elseif bc.outer_kind in (:free, :constant_p)
            Mb_n = 0.5 * dmn[nz]
            Mb_o = 0.5 * old.dm[nz]
            Mb_θ = 0.5 * dmθ[nz]
            m_gb = bc.ext_halo === nothing ? mθ[nb] : (mθ[nb] + halo_mass(bc.ext_halo, rθ[nb]))
            g_b  = grav_accel(rθ[nb], m_gb, dθ[nz], pθ[nz] + Ptθ[nz], eθ[nz], cfg.hydro.gravity, sph)
            rad_frc = zero(T)
            if lrad
                for g in 1:ng
                    rad_frc += chi_mom[g, nb] * Fθ[g, nb] / C_LIGHT
                end
            end
            av_b = -(sph ? cA_av / rθ[nb] : one(T)) * r3z[nz] * qf_av[nz]
            w_b = if cfg.hydro.hydrostatic
                Aθ[nb] * (bc.p_outer - (pθ[nz] + Ptθ[nz])) + g_b * Mb_θ - rad_frc * Mb_θ
            else
                (Mb_n * un[nb] - Mb_o * old.u[nb]) / dt -
                dm_z[nz] * u_z[nz] +
                Aθ[nb] * (bc.p_outer - (pθ[nz] + Ptθ[nz])) +
                av_b +
                g_b * Mb_θ -
                rad_frc * Mb_θ
            end
            if cfg.hydro.hydrostatic
                R[off_b + L.ir] = w_b
                R[off_b + L.iu] = (rn[nb] - old.r[nb]) / dt - uθ[nb]
            else
                R[off_b + L.iu] = w_b
            end
        else
            R[off_b + L.iu] = un[nb]
        end
    end

    # 6e-0. Electron-conduction heat flux F_cond[j] = -K ∇T at interior interfaces (K = 16σT³/(3ρκ_cond), Cassisi et al.
    # 2007), exact series resistance of the two half zones (mass-weighted arithmetic κ_cond; the radiative diffusion potential T⁴).
    # F_cond[1] = F_cond[nb] = 0: no conductive flux through the centre (symmetry) or the outer face (the gas-energy row has
    # no outer-boundary heat flux, as for F_conv; the surface energy loss is the radiative Marshak flux), so the
    # divergence telescopes and the total-energy ledger needs no boundary term.
    F_cond = zeros(T, nb)
    if lcond
        @inbounds for j in 2:nz
            F_cond[j] = electron_conduction_flux(Tθ[j - 1], Tθ[j], kcond[j - 1], kcond[j],
                                                 dmθ[j - 1], dmθ[j], Aθ[j])
        end
    end

    _sink!(diag_out, :F_cond, F_cond)

    # 6e. COMPATIBLE INTERNAL-ENERGY GAS ROW (IT) for k = 1..nz
    @inbounds for k in 1:nz
        off  = (k - 1) * neqn
        mn_k = dmn[k]
        mo_k = old.dm[k]

        c_lo = (k > 1) ? 1.0 : 0.0
        c_hi = (k < nz || bc.outer_kind in (:free, :constant_p)) ? 1.0 : 0.0
        du2_active = c_lo * (un[k] - old.u[k])^2 + c_hi * (un[k + 1] - old.u[k + 1])^2

        e_kin_t = cfg.hydro.hydrostatic ? zero(T) :
            (-(2.0 * θ - 1.0) * 0.125 * (mn_k + mo_k) +
             (θ^2 - θ + 0.5) * 0.25 * (mn_k - mo_k)) * du2_active / dt

        e_kin_adv = if cfg.hydro.hydrostatic || cfg.mesh.mode == :lagrangian
            zero(T)
        else
            ks_lo = (k > 1)  ? (let up = value(dmdt[k])     >= 0.0 ? k - 1 : k;     dmdt[k]     * 0.125 * (uθ[up + 1] - uθ[up])^2 end) : zero(T)
            ks_hi = (k < nz) ? (let up = value(dmdt[k + 1]) >= 0.0 ? k     : k + 1; dmdt[k + 1] * 0.125 * (uθ[up + 1] - uθ[up])^2 end) : zero(T)
            -dm_z[k] * (uθ[k + 1] - uθ[k]) * (0.5 * (uθ[k] + uθ[k + 1]) - u_z[k]) + (ks_hi - ks_lo)
        end

        rad_xch = zero(T)
        if lrad
            for g in 1:ng
                rad_xch += (C_LIGHT * kap_E[g, k] * Eθ[g, k] - emiss[g, k]) * dmθ[k] -
                           Λ_line[g, k] * dVθ[k]
            end
        elseif lchem
            rad_xch -= Λ_line[1, k] * dVθ[k]
        end

        src_nuc = lnuc ? (eps_n_z[k] * dmθ[k]) : zero(T)
        src_nu  = zero(T)
        if cfg.microphysics.include_neutrinos
            Yk = lnuc ? view(Yθ, :, k) : (has_nuc ? view(st.Y_nuc, :, k) : nothing)
            Ye_k, z2y_k, _, _ = comp_moments(cfg, Yk)
            src_nu = eps_nu(dθ[k], Tθ[k], Ye_k, z2y_k) * dmθ[k]
        end

        conv_div = ltdc ? (Aθ[k + 1] * F_conv[k + 1] - Aθ[k] * F_conv[k]) : zero(T)
        cond_div = lcond ? (Aθ[k + 1] * F_cond[k + 1] - Aθ[k] * F_cond[k]) : zero(T)
        turb_xch = ltdc ? Q_gas[k] : zero(T)

        R[off + L.it] = (mn_k * en[k] - mo_k * old.e_int[k]) / dt +
                        (dmdt[k + 1] * e_face[k + 1] - dmdt[k] * e_face[k]) +
                        pθ[k] * (Aθ[k + 1] * uθ[k + 1] - Aθ[k] * uθ[k]) + av_heat[k] +
                        e_kin_t + e_kin_adv + old.kstar[k] / dt +
                        conv_div + cond_div - turb_xch -
                        rad_xch - src_nuc + src_nu
    end
    R[(nb - 1) * neqn + L.it] = δ[(nb - 1) * neqn + L.it]

    # 6f. MULTIGROUP LAB-FRAME RADIATION ENERGY & MOMENTUM ROWS (g = 1..ng)
    if lrad
        Eg_row = Vector{T}(undef, nz)
        for g in 1:ng
            ie = idx_E(L, g)
            iF = idx_F(L, g)
            @inbounds for k in 1:nz
                Eg_row[k] = Eθ[g, k]
            end

            E_adv_f = Vector{T}(undef, nb)
            E_adv_f[1] = zero(T)
            @inbounds for j in 2:nz
                if cfg.mesh.mode == :lagrangian
                    E_adv_f[j] = zero(T)
                else
                    Ef = vanleer_face(Eg_row, rθ, rcθ, ur[j], j, nz)
                    E_adv_f[j] = Aθ[j] * ur[j] * Ef
                end
            end
            E_adv_f[nb] = bc.outer_kind == :inflow ? Aθ[nb] * ur[nb] * (value(ur[nb]) < 0.0 ? T(E_cmb[g]) : Eθ[g, nz]) : zero(T)

            @inbounds for k in 1:nz
                off = (k - 1) * neqn
                fE_lo = k == 1  ? f_edd[g, 1] * Eθ[g, 1]   : 0.5 * (f_edd[g, k - 1] * Eθ[g, k - 1] + f_edd[g, k] * Eθ[g, k])
                fE_hi = k == nz ? f_edd[g, nz] * Eθ[g, nz] : 0.5 * (f_edd[g, k] * Eθ[g, k] + f_edd[g, k + 1] * Eθ[g, k + 1])

                wk = Aθ[k + 1] * uθ[k + 1] * fE_hi - Aθ[k] * uθ[k] * fE_lo
                if k > 1
                    wk += 0.5 * dmθ[k] * uθ[k] * chi_mom[g, k] * Fθ[g, k] / C_LIGHT
                end
                if k < nz || bc.outer_kind in (:free, :constant_p)
                    wk += 0.5 * dmθ[k] * uθ[k + 1] * chi_mom[g, k + 1] * Fθ[g, k + 1] / C_LIGHT
                end

                xch_g = (C_LIGHT * kap_E[g, k] * Eθ[g, k] - emiss[g, k]) * dmθ[k] -
                        Λ_line[g, k] * dVθ[k]

                R[off + ie] = (En[g, k] * dVn[k] - old.E_vol[g, k]) / dt +
                              (Aθ[k + 1] * Fθ[g, k + 1] - Aθ[k] * Fθ[g, k]) +
                              (E_adv_f[k + 1] - E_adv_f[k]) +
                              wk + xch_g
            end
            R[(nb - 1) * neqn + ie] = δ[(nb - 1) * neqn + ie]

            if bc.rad_inner == :reflect || cfg.mesh.regular_centre
                R[iF] = Fn[g, 1]
            elseif bc.rad_inner == :flux
                R[iF] = Fn[g, 1] - F_in_rad[g]
            else
                R[iF] = Fn[g, 1] + 0.5 * C_LIGHT * (En[g, 1] - E_in_rad[g])
            end

            @inbounds for j in 2:nz
                off = (j - 1) * neqn
                Mj_n = 0.5 * (dmn[j - 1] + dmn[j])
                Mj_o = 0.5 * (old.dm[j - 1] + old.dm[j])
                Mj_θ = 0.5 * (dmθ[j - 1] + dmθ[j])
                rho_f_n = 0.5 * (dn[j - 1] + dn[j])
                rho_f_o = 0.5 * (old.rho[j - 1] + old.rho[j])

                qs = vefq(f_edd[g, j - 1], f_edd[g, j], rθ[j - 1], rθ[j], rθ[j + 1], sph)
                R_mom_rad = ((Mj_n * Fn[g, j] / rho_f_n) - (Mj_o * old.F[g, j] / rho_f_o)) / (C_LIGHT * C_LIGHT * dt) +
                            Aθ[j] * (qs * f_edd[g, j] * Eθ[g, j] - f_edd[g, j - 1] * Eθ[g, j - 1] / qs) +
                            Mj_θ * avchi[g, j] * Fθ[g, j] / C_LIGHT

                tau_pair = 0.5 * (dθ[j - 1] * chi_m[g, j - 1] * (rθ[j] - rθ[j - 1]) +
                                  dθ[j]     * chi_m[g, j]     * (rθ[j + 1] - rθ[j]))
                wt = flux_tie_weight(tau_pair, cfg.radiation.flux_tie_lo, cfg.radiation.flux_tie_hi)
                if value(wt) > 0.0
                    # Tight C∞ M-matrix upwind splitting h = h_pos - h_neg
                    h_abs = sqrt(h_edd[g, j] * h_edd[g, j] + 1.0e-12)
                    h_pos = 0.5 * (h_abs + h_edd[g, j])
                    h_neg = 0.5 * (h_abs - h_edd[g, j])
                    R_tie = Aθ[j] * (Fθ[g, j] / C_LIGHT -
                                     (h_pos * (Eθ[g, j - 1] - E_cmb[g]) - h_neg * (Eθ[g, j] - E_cmb[g])))
                    R[off + iF] = (1.0 - wt) * R_mom_rad + wt * R_tie
                else
                    R[off + iF] = R_mom_rad
                end
            end

            off_b = (nb - 1) * neqn
            if bc.rad_outer == :reflect
                R[off_b + iF] = Fn[g, nb]
            elseif bc.rad_outer == :marshak
                R[off_b + iF] = Fn[g, nb] - 0.5 * C_LIGHT * (En[g, nz] - E_cmb[g])
            else
                R[off_b + iF] = Fn[g, nb] - C_LIGHT * g_out[g] * (En[g, nz] - E_cmb[g])
            end
        end
    end

    # 6g. COUPLED PRIMORDIAL CHEMICAL SPECIES CONTINUITY ROWS (advection + implicit mixing + kinetics)
    if lchem
        xs_row = Vector{T}(undef, nz)
        xf_row = Vector{T}(undef, nb)
        fm_row = Vector{T}(undef, nb)
        for s in 1:ns
            ix = idx_x(L, s)
            @inbounds for k in 1:nz
                xs_row[k] = xθ[s, k]
            end
            xf_row[1] = xs_row[1]
            fm_row[1] = zero(T)
            @inbounds for j in 2:nz
                xf_row[j] = cfg.mesh.mode == :lagrangian ? zero(T) : vanleer_face(xs_row, rθ, rcθ, ur[j], j, nz)
                fm_row[j] = ltdc ? (-C_mix[j] * (xs_row[j] - xs_row[j - 1])) : zero(T)
            end
            xf_row[nb] = xs_row[nz]
            fm_row[nb] = zero(T)
            @inbounds for k in 1:nz
                off = (k - 1) * neqn
                R[off + ix] = (dmn[k] * xn[s, k] - old.dm[k] * old.x_chem[s, k]) / dt +
                              (dmdt[k + 1] * xf_row[k + 1] - dmdt[k] * xf_row[k]) +
                              (fm_row[k + 1] - fm_row[k]) -
                              dmθ[k] * dx_dt[s, k]
            end
            R[(nb - 1) * neqn + ix] = δ[(nb - 1) * neqn + ix]
        end
    end

    # 6g-nuc. COUPLED NUCLEAR ISOTOPE CONTINUITY ROWS (advection + implicit mixing + implicit burning)
    if lnuc
        Ys_row = Vector{T}(undef, nz)
        Yf_row = Vector{T}(undef, nb)
        fm_row = Vector{T}(undef, nb)
        for i in 1:ny
            iy = idx_Y(L, i)
            @inbounds for k in 1:nz
                Ys_row[k] = Yθ[i, k]
            end
            Yf_row[1] = Ys_row[1]
            fm_row[1] = zero(T)
            @inbounds for j in 2:nz
                Yf_row[j] = cfg.mesh.mode == :lagrangian ? zero(T) : vanleer_face(Ys_row, rθ, rcθ, ur[j], j, nz)
                fm_row[j] = ltdc ? (-C_mix[j] * (Ys_row[j] - Ys_row[j - 1])) : zero(T)
            end
            Yf_row[nb] = Ys_row[nz]
            fm_row[nb] = zero(T)
            @inbounds for k in 1:nz
                off = (k - 1) * neqn
                R[off + iy] = (dmn[k] * Yn[i, k] - old.dm[k] * old.Y_nuc[i, k]) / dt +
                              (dmdt[k + 1] * Yf_row[k + 1] - dmdt[k] * Yf_row[k]) +
                              (fm_row[k + 1] - fm_row[k]) -
                              dmθ[k] * Ydot_z[i, k]
            end
            R[(nb - 1) * neqn + iy] = δ[(nb - 1) * neqn + iy]
        end
    end

    # 6h. TDC TURBULENT VELOCITY ROW (IW) for j = 1..nb
    if ltdc
        @inbounds for j in 1:nb
            off = (j - 1) * neqn
            R[off + L.iw] = R_tdc[j]
        end
    end

    return R
end

"""
    conduction_table_diagnostic(st, cfg; xHp_max = 0.99) -> Vector{NamedTuple}

Diagnostic only (no effect on the solve).  Zones lying INSIDE the Cassisi et al. (2007) conduction table (`kappa_cond_comp`:
`log10 ρ ∈ [-6, 11.5]`, `log10 T ∈ [3, 10]`) whose hydrogen ionized fraction `x_H+ = st.x_chem[I_HP, k]` is below `xHp_max`,
where the (fully-ionized) table overestimates the conductivity.  Each entry `(zone, rho, T, xHp, ratio)` carries
`ratio = K_cond/K_rad = κ_R/κ_cond` with `κ_R` the radiative Rosseland opacity of `eval_opacity` (same `K = 16σT³/(3ρκ)` for both).
"""
function conduction_table_diagnostic(st::SimState, cfg::TitanConfig; xHp_max::Float64 = 0.99)
    out = NamedTuple{(:zone, :rho, :T, :xHp, :ratio),Tuple{Int,Float64,Float64,Float64,Float64}}[]
    has_nuc = st.nnuc == NNUC_NS
    if size(st.x_chem, 1) < I_HP    # no kinetic species (nspecies = 0): x_H+ is undefined, diagnostic skipped
        @info "conduction_table_diagnostic skipped: state has no x_chem (nspecies = 0), x_H+ unavailable" maxlog = 1
        return out
    end
    for k in 1:st.nz
        ρ = Float64(st.rho[k]); T = Float64(st.T[k])
        lρ = log10(ρ); lT = log10(T)
        (CRHO0 <= lρ <= CRHO_TOP && CT0 <= lT <= CT_TOP) || continue
        xHp = Float64(st.x_chem[I_HP, k])
        xHp < xHp_max || continue
        Yk = has_nuc ? view(st.Y_nuc, :, k) : nothing
        Ye, z2y, X, Yhe = comp_moments(cfg, Yk)
        κc = kappa_cond_comp(ρ, T, X, Yhe, z2y)
        κR, _, _ = eval_opacity(ρ, T, cfg; Y_nuc = Yk)
        push!(out, (zone = k, rho = ρ, T = T, xHp = xHp, ratio = Float64(κR / κc)))
    end
    return out
end

"""`(count, max K_cond/K_rad)` of `conduction_table_diagnostic` (`(0, 0.0)` if no zone qualifies)."""
function conduction_table_summary(st::SimState, cfg::TitanConfig; xHp_max::Float64 = 0.99)
    d = conduction_table_diagnostic(st, cfg; xHp_max = xHp_max)
    return (length(d), isempty(d) ? 0.0 : maximum(e -> e.ratio, d))
end

export BoundarySpec, EqLayout, idx_E, idx_F, idx_x, idx_Y, NewtonScales, compute_scales, apply_update!,
       conduction_table_diagnostic, conduction_table_summary,
       ideal_eos, eval_eos, comp_moments, phase1_opacity, eval_opacity,
       accum_lyman_cols!, state_lyman_cols,
       OldStageData, build_old_stage, precomp_nuc_eos, residual!

end # module Residuals
