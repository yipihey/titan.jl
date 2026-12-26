"""
Implicit 1D ALE radiation-hydrodynamics residual evaluator for Titan.jl v2.

All physics coupled directly inside the Newton-Krylov rows (zero operator splitting,
zero global state, zero ENV switches, strictly 1-level ForwardDiff):
- Strictly positive unknowns `(ρ, T, E_g, x_chem, Y_nuc)` via exponential / `posmap` /
  element-conserving simplex coordinates (zero physical floors; configurable IEEE-754
  `underflow_guard = 1e-250` on `E_g, x_chem, Y_nuc` verified bit-invariant across `100×`).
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

using LinearAlgebra: lu!, ldiv!, issuccess
using ForwardDiff
using ForwardDiff: value
using ..Constants: C_LIGHT, K_BOLTZ, M_H, M_HE, A_RAD, SIGMA_SB, N_AVOG, TITAN_MAX_SLOTS, titan_slot, titan_pfor
using ..Config: TitanConfig
using ..State: SimState, SimWorkspace, n_coupled_species, n_coupled_nuc
using ..State: density_tail, density_length
using ..MeshMotion: is_spherical, face_area, zone_volume, vanleer_face, graded_face, upwind_face
using ..Gravity: add_gravity_work!, gravity_face_work, binding_quadratic, grav_accel, ExternalHalo, halo_mass
using ..BezierVEF: bezier_eddfac!
import ..TimeRays
using ..MultigroupRad: planck_group_fracs!, planck_dB_group_fracs!, vefq, interface_chi, smooth_ramp, flux_tie_weight,
                       electron_conduction_flux, inv_kappa_cond, m1_eddfac!
using ..FermiDirac: pval, electron_pe_derivs
using ..FreeEnergyEOS: eos_nonlte_dens, eos_lte_nuc, EosLteNucPrecomp, precomp_eos_lte_nuc,
                       thermo_from_up, HI_DATA, HEI_DATA, HEII_DATA, lnZ_atom, DEFAULT_HSPAR, eos_parameters,
                       HeavyIons, empty_heavy_ions, METAL_Z_TRACE_LO,
                       metal_comp_from_nuc, metal_comp_from_z, metal_ions_fixed_hhe, delta_mu_ex_7
using ..LteCache: LTETable, get_lte_table, lte_eos
using ..NucNet: NS as NNUC_NS, ZZ as NUC_ZZ, AA as NUC_AA, I_P, I_D, I_HE3, I_HE4, I_N,
                ye_of, z2y_of, network_rates!, eps_nuc
using ..Neutrinos: eps_nu
using ..HighTOpacity: high_t_kappas, stellar_z0_kappas, kappa_cond_comp, load_stellar_table, CRHO0, CRHO_TOP, CT0, CT_TOP
using ..ModelAtom: solve_cr_triplet, solve_cr_triplet_summary, solve_cr_triplet_thermo,
                   CR_SUMMARY_NSH, CR_SUMMARY_MAXG, CR_TRIPLET_SUM_LEN, COMPENSATED_LINE_GROUPS,
                   CRAtomSummary, CRTripletSummary, _alloc_cr_sum_buf,
                   CRAtomResult, CRTripletResult, CRTripletThermo
using ..H2Levels: h2_emission_analytic, ir_balance
using ..H2Lines: H2Stage, H2MaterialField, material_cooling!
using ..PrimordialNet: I_HP, I_H2, I_HEP, I_HEPP, I_DP, I_HD, D_OVER_H,
                       get_photo_table, unpack_species_softmax, species_densities,
                       equilibrium_constants, primordial_rhs, hd_emission, _he1_ion_ub_shift
using ..MultigroupOpacity: get_opacity_table, eval_multigroup_opacity!, vef_source, _vef_extinction
using ..LyaPressure: lya_sigma0_av, lya_escape_prob
using ..TDC: TDCPar, _tdc_par, tdc_dmix, TDCGeom, TDCBack, fb_smooth, blob_sup, tdc_ay, tdc_flux,
             tdc_pturb, tdc_F!, tdc_gas_exchange!
using ..LinearResponse: lresp, lresp_frozen, lresp_eval_lifted, lresp_dJ, fe_conv_thermo, LRespCache, LRespEntry, lresp_base!, lresp_lookup, lresp_nlookup, lresp_nstore!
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
    rad_outer::Symbol    = :cmb       # :cmb (isotropic incident hemisphere), :reflect (F = 0), :marshak
    T_rad_inner::Float64 = 0.0        # incident/spectral temperature at inner boundary if :incident or :flux
    L_rad_inner::Float64 = 0.0        # total inner radiative luminosity [erg s⁻¹] if rad_inner == :flux
    T_rad_outer::Float64 = -1.0       # if < 0, uses cfg.radiation.t_cmb
    ext_halo::Union{Nothing,ExternalHalo} = nothing # optional static spherical DM halo
    x_outer::Union{Nothing,Vector{Float64}} = nothing # optional inflow chemical composition at j = nz + 1
    Y_outer::Union{Nothing,Vector{Float64}} = nothing # optional inflow nuclear composition at j = nz + 1
end

"""True exactly where the radius row prescribes r_new = r_old.
A piston can move on an Eulerian grid. In hydrostatic mode interior
and free-surface radius rows instead impose momentum balance.
"""
@inline function fixed_radius(cfg::TitanConfig, bc::BoundarySpec, j::Int, nb::Int)
    if j == 1
        (cfg.mesh.regular_centre || bc.inner_kind == :wall) && return true
        bc.inner_kind == :piston && return false
    elseif j == nb && bc.outer_kind in (:wall, :inflow)
        return true
    end
    return cfg.mesh.mode == :eulerian && (j == 1 || !cfg.hydro.hydrostatic)
end

# Velocity constraints are independent of grid motion, e.g. flow through
# an Eulerian face. A free surface solves the momentum equation instead.
@inline inner_velocity(cfg::TitanConfig, bc::BoundarySpec) =
    (cfg.mesh.regular_centre || bc.inner_kind == :wall) ? 0.0 : bc.u_inner

@inline function outer_velocity(bc::BoundarySpec)
    bc.outer_kind in (:free, :constant_p) && return nothing
    return bc.outer_kind == :inflow ? bc.u_outer : 0.0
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

"""Dimensionless column scales for the Newton correction vector `δ` (length `neqn * (nz + 1)`),
frozen per-zone total-thermal LTE row indicator `rad_therm` (length `nz`), and cached zone sound speeds `cs`."""
struct NewtonScales
    s_r::Vector{Float64}
    s_m::Vector{Float64}
    s_u::Vector{Float64}
    s_F::Matrix{Float64}
    s_w::Vector{Float64}
    rad_therm::Vector{Bool}
    cs::Vector{Float64}
end

NewtonScales(s_r::Vector{Float64}, s_m::Vector{Float64}, s_u::Vector{Float64},
             s_F::Matrix{Float64}, s_w::Vector{Float64}, rad_therm::Vector{Bool}) =
    NewtonScales(s_r, s_m, s_u, s_F, s_w, rad_therm, zeros(Float64, max(length(s_r) - 1, 0)))

NewtonScales(s_r::Vector{Float64}, s_m::Vector{Float64}, s_u::Vector{Float64},
             s_F::Matrix{Float64}, s_w::Vector{Float64}) =
    NewtonScales(s_r, s_m, s_u, s_F, s_w, Vector{Bool}(falses(max(length(s_r) - 1, 0))))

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
const _ATOM_SOLVES_F64  = Threads.Atomic{Int}(0)
const _ATOM_SOLVES_DUAL = Threads.Atomic{Int}(0)

function _eval_eos_cr(rho, Tgas, cfg::TitanConfig;
                      Y_nuc::Union{Nothing,AbstractVector} = nothing,
                      x_chem::Union{Nothing,AbstractVector} = nothing,
                      lte_tab::Union{Nothing,LTETable} = nothing,
                      E_g::Union{Nothing,AbstractVector} = nothing,
                      dr = nothing,
                      N_col_H = nothing, N_col_He1 = nothing, N_col_He2 = nothing,
                      nuc_pre::Union{Nothing,EosLteNucPrecomp} = nothing,
                      nuc_z0::Union{Nothing,Vector{Float64}} = nothing,
                      straight_through::Bool = false,
                      need_opac::Bool = true,
                      count_dual::Bool = false)
    S_out = promote_type(typeof(rho), typeof(Tgas),
                         Y_nuc === nothing ? Float64 : eltype(Y_nuc),
                         x_chem === nothing ? Float64 : eltype(x_chem),
                         E_g === nothing ? Float64 : eltype(E_g),
                         dr === nothing ? Float64 : typeof(dr),
                         N_col_H === nothing ? Float64 : typeof(N_col_H),
                         N_col_He1 === nothing ? Float64 : typeof(N_col_He1),
                         N_col_He2 === nothing ? Float64 : typeof(N_col_He2),
                         Float64)
    if cfg.microphysics.eos == :ideal
        p, u, cs = ideal_eos(rho, Tgas, cfg)
        return (convert(S_out, p), convert(S_out, u), convert(S_out, cs), nothing)
    end
    has_nuc = Y_nuc !== nothing && length(Y_nuc) == NNUC_NS
    # Coupled non-LTE kinetics: H/He populations are kinetic variables; metals (if any) are in ionization
    # equilibrium of the SAME FreeEnergyEOS at the local T and the kinetic n_e (+ their own electrons).
    if cfg.microphysics.kinetics == :primordial_coupled && x_chem !== nothing && length(x_chem) >= 4
        inc_D = cfg.microphysics.include_deuterium && length(x_chem) >= 6
        xDp = inc_D ? x_chem[I_DP] : zero(x_chem[I_HP])
        xHD = inc_D ? x_chem[I_HD] : zero(x_chem[I_HP])
        X_c, Y_c, doh_c, nn_c = _chem_comp_from_nuc(S_out, rho, cfg, has_nuc ? Y_nuc : nothing)
        d = species_densities(rho, X_c, Y_c,
                              x_chem[I_HP], x_chem[I_H2], x_chem[I_HEP], x_chem[I_HEPP];
                              xDp, xHD, include_D = inc_D, d_over_h = doh_c, straight_through)
        ng_cr = (E_g !== nothing && !isempty(E_g) && cfg.radiation.enabled && cfg.radiation.ngroups > 0) ? cfg.radiation.ngroups : 0
        E_cr  = (E_g === nothing || isempty(E_g)) ? Float64[] : E_g
        edges_cr = ng_cr > 0 ? cfg.radiation.edges_ev : Float64[]
        par = eos_parameters(cfg.microphysics)
        α3_H  = par.α_ub_H^3
        α3_He = par.α_ub_He^3
        # Metals at the kinetic H/He state: `hi` carries their stage moments (inactive/empty at Z = 0).
        # Use direct `if mcomp !== nothing` union-splitting so `mcomp` and `hi` infer concretely with zero boxing.
        mcomp = _coupled_metal_comp(rho, cfg, has_nuc ? Y_nuc : nothing)
        if mcomp !== nothing
            hi = metal_ions_fixed_hhe(rho, Tgas, d.nH2, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp, d.ne, mcomp;
                                      par, mode = cfg.microphysics.metal_eos_mode)
            ne_c   = d.ne + hi.ne_I
            ne_pos = pval(ne_c) > 0.0 ? ne_c : zero(ne_c)
            nc     = ne_pos + d.nH + d.nH2 + d.nHe + d.nHep + hi.n_I
            eqk    = equilibrium_constants(Tgas, d.nH2, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp, ne_c; par)
            dμ_all = delta_mu_ex_7(Tgas, d.nH2, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp, ne_c; hi, par)
            _, dμ_H, dμ_Hp, dμ_He, dμ_Hep, dμ_Hepp, dμ_e = dμ_all
            dlnZ_H   = lnZ_atom(HI_DATA,   Tgas, nc, α3_H)  - eqk.lnZH_id
            dlnZ_He  = lnZ_atom(HEI_DATA,  Tgas, nc, α3_He) - eqk.lnZHe_id
            dlnZ_Hep = lnZ_atom(HEII_DATA, Tgas, nc, α3_He) - eqk.lnZHep_id
            dmu_H   = (dμ_H   + dlnZ_H)   - dμ_Hp   - dμ_e
            dmu_He2 = (dμ_Hep + dlnZ_Hep) - dμ_Hepp - dμ_e
            dmu_He1 = (dμ_He  + dlnZ_He)  - (dμ_Hep + dlnZ_Hep) - dμ_e - _he1_ion_ub_shift(nc * α3_He * HEII_DATA[1][3])
            dr_cr = dr === nothing ? zero(Tgas) : dr
            (count_dual || Tgas isa ForwardDiff.Dual) ? Threads.atomic_add!(_ATOM_SOLVES_DUAL, 1) : Threads.atomic_add!(_ATOM_SOLVES_F64, 1)
            cr_out = if ng_cr <= CR_SUMMARY_MAXG
                solve_cr_triplet_summary(Tgas, ne_c, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp,
                                         E_cr, ng_cr, edges_cr;
                                         dr = dr_cr, N_col_H = N_col_H, N_col_He1 = N_col_He1, N_col_He2 = N_col_He2,
                                         nc = nc, α3_H = α3_H, α3_He = α3_He,
                                         dmu_H = dmu_H, dmu_He1 = dmu_He1, dmu_He2 = dmu_He2,
                                         need_opac, track_line_slope=cfg.solver.correct_thermal_groups,
                                         compensated_lines=cfg.solver.compensated_atomic_lines)::CRTripletSummary{S_out}
            else
                solve_cr_triplet(Tgas, ne_c, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp,
                                 E_cr, ng_cr, edges_cr;
                                 dr = dr_cr, N_col_H = N_col_H, N_col_He1 = N_col_He1, N_col_He2 = N_col_He2,
                                 nc = nc, α3_H = α3_H, α3_He = α3_He,
                                 dmu_H = dmu_H, dmu_He1 = dmu_He1, dmu_He2 = dmu_He2,
                                 need_opac = need_opac)::CRTripletResult{S_out}
            end
            cr_E_exc = cr_out.H.E_exc + cr_out.He1.E_exc + cr_out.He2.E_exc
            cr_P_ub  = cr_out.H.P_ub  + cr_out.He1.P_ub  + cr_out.He2.P_ub
            u, p = eos_nonlte_dens(rho, Tgas, d.nH2, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp;
                                   nD = d.nD, nDp = d.nDp, nHD = d.nHD, n_n = nn_c, par,
                                   cr_E_exc = cr_E_exc, cr_P_ub = cr_P_ub, hi = hi)
        else
            ne_c   = d.ne
            ne_pos = pval(ne_c) > 0.0 ? ne_c : zero(ne_c)
            nc     = ne_pos + d.nH + d.nH2 + d.nHe + d.nHep
            eqk    = equilibrium_constants(Tgas, d.nH2, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp, ne_c; par)
            _, dμ_H, dμ_Hp, dμ_He, dμ_Hep, dμ_Hepp, dμ_e = eqk.dμ
            dlnZ_H   = lnZ_atom(HI_DATA,   Tgas, nc, α3_H)  - eqk.lnZH_id
            dlnZ_He  = lnZ_atom(HEI_DATA,  Tgas, nc, α3_He) - eqk.lnZHe_id
            dlnZ_Hep = lnZ_atom(HEII_DATA, Tgas, nc, α3_He) - eqk.lnZHep_id
            dmu_H   = (dμ_H   + dlnZ_H)   - dμ_Hp   - dμ_e
            dmu_He2 = (dμ_Hep + dlnZ_Hep) - dμ_Hepp - dμ_e
            dmu_He1 = (dμ_He  + dlnZ_He)  - (dμ_Hep + dlnZ_Hep) - dμ_e - _he1_ion_ub_shift(nc * α3_He * HEII_DATA[1][3])
            dr_cr = dr === nothing ? zero(Tgas) : dr
            (count_dual || Tgas isa ForwardDiff.Dual) ? Threads.atomic_add!(_ATOM_SOLVES_DUAL, 1) : Threads.atomic_add!(_ATOM_SOLVES_F64, 1)
            cr_out = if ng_cr <= CR_SUMMARY_MAXG
                solve_cr_triplet_summary(Tgas, ne_c, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp,
                                         E_cr, ng_cr, edges_cr;
                                         dr = dr_cr, N_col_H = N_col_H, N_col_He1 = N_col_He1, N_col_He2 = N_col_He2,
                                         nc = nc, α3_H = α3_H, α3_He = α3_He,
                                         dmu_H = dmu_H, dmu_He1 = dmu_He1, dmu_He2 = dmu_He2,
                                         need_opac, track_line_slope=cfg.solver.correct_thermal_groups,
                                         compensated_lines=cfg.solver.compensated_atomic_lines)::CRTripletSummary{S_out}
            else
                solve_cr_triplet(Tgas, ne_c, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp,
                                 E_cr, ng_cr, edges_cr;
                                 dr = dr_cr, N_col_H = N_col_H, N_col_He1 = N_col_He1, N_col_He2 = N_col_He2,
                                 nc = nc, α3_H = α3_H, α3_He = α3_He,
                                 dmu_H = dmu_H, dmu_He1 = dmu_He1, dmu_He2 = dmu_He2,
                                 need_opac = need_opac)::CRTripletResult{S_out}
            end
            cr_E_exc = cr_out.H.E_exc + cr_out.He1.E_exc + cr_out.He2.E_exc
            cr_P_ub  = cr_out.H.P_ub  + cr_out.He1.P_ub  + cr_out.He2.P_ub
            u, p = eos_nonlte_dens(rho, Tgas, d.nH2, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp;
                                   nD = d.nD, nDp = d.nDp, nHD = d.nHD, n_n = nn_c, par,
                                   cr_E_exc = cr_E_exc, cr_P_ub = cr_P_ub)
        end
        cs = sqrt(max((5.0 / 3.0) * p / rho, zero(p / rho)))
        return (convert(S_out, p), convert(S_out, u), convert(S_out, cs), cr_out)
    end
    # The fallback LTE cache assumes the legacy spectrum. Do not
    # silently change the thermodynamics when species are missing.
    cfg.microphysics.h2_spectrum === :racppk && throw(ArgumentError("RACPPK requires explicit chemical abundances"))
    u_lte, p_lte = if has_nuc
        eos_lte_nuc(rho, Tgas, Y_nuc, NUC_ZZ, NUC_AA; precomp = nuc_pre, z0 = nuc_z0)
    else
        tab = lte_tab === nothing ? get_lte_table(cfg.microphysics.x_primordial, cfg.microphysics.y_primordial, 0.0) : lte_tab
        lte_eos(tab, rho, Tgas)
    end
    u_s = convert(S_out, u_lte)::S_out
    p_s = convert(S_out, p_lte)::S_out
    cs_s = convert(S_out, sqrt(max((5.0 / 3.0) * p_s / rho, zero(p_s / rho))))::S_out
    return (p_s, u_s, cs_s, nothing)
end

function _eval_eos_cr_thermo(rho, Tgas, cfg::TitanConfig;
                             Y_nuc::Union{Nothing,AbstractVector} = nothing,
                             x_chem::Union{Nothing,AbstractVector} = nothing,
                             lte_tab::Union{Nothing,LTETable} = nothing,
                             E_g::Union{Nothing,AbstractVector} = nothing,
                             dr = nothing,
                             N_col_H = nothing, N_col_He1 = nothing, N_col_He2 = nothing,
                             nuc_pre::Union{Nothing,EosLteNucPrecomp} = nothing,
                             nuc_z0::Union{Nothing,Vector{Float64}} = nothing,
                             straight_through::Bool = false,
                             count_dual::Bool = false)
    S_out = promote_type(typeof(rho), typeof(Tgas),
                         Y_nuc === nothing ? Float64 : eltype(Y_nuc),
                         x_chem === nothing ? Float64 : eltype(x_chem),
                         E_g === nothing ? Float64 : eltype(E_g),
                         dr === nothing ? Float64 : typeof(dr),
                         N_col_H === nothing ? Float64 : typeof(N_col_H),
                         N_col_He1 === nothing ? Float64 : typeof(N_col_He1),
                         N_col_He2 === nothing ? Float64 : typeof(N_col_He2),
                         Float64)
    if cfg.microphysics.eos == :ideal
        p, u, cs = ideal_eos(rho, Tgas, cfg)
        return (convert(S_out, p), convert(S_out, u), convert(S_out, cs), nothing)
    end
    has_nuc = Y_nuc !== nothing && length(Y_nuc) == NNUC_NS
    if cfg.microphysics.kinetics == :primordial_coupled && x_chem !== nothing && length(x_chem) >= 4
        inc_D = cfg.microphysics.include_deuterium && length(x_chem) >= 6
        xDp = inc_D ? x_chem[I_DP] : zero(x_chem[I_HP])
        xHD = inc_D ? x_chem[I_HD] : zero(x_chem[I_HP])
        X_c, Y_c, doh_c, nn_c = _chem_comp_from_nuc(S_out, rho, cfg, has_nuc ? Y_nuc : nothing)
        d = species_densities(rho, X_c, Y_c,
                              x_chem[I_HP], x_chem[I_H2], x_chem[I_HEP], x_chem[I_HEPP];
                              xDp, xHD, include_D = inc_D, d_over_h = doh_c, straight_through)
        ng_cr = (E_g !== nothing && !isempty(E_g) && cfg.radiation.enabled && cfg.radiation.ngroups > 0) ? cfg.radiation.ngroups : 0
        E_cr  = (E_g === nothing || isempty(E_g)) ? Float64[] : E_g
        edges_cr = ng_cr > 0 ? cfg.radiation.edges_ev : Float64[]
        par = eos_parameters(cfg.microphysics)
        α3_H  = par.α_ub_H^3
        α3_He = par.α_ub_He^3
        mcomp = _coupled_metal_comp(rho, cfg, has_nuc ? Y_nuc : nothing)
        if mcomp !== nothing
            hi = metal_ions_fixed_hhe(rho, Tgas, d.nH2, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp, d.ne, mcomp;
                                      par, mode = cfg.microphysics.metal_eos_mode)
            ne_c   = d.ne + hi.ne_I
            ne_pos = pval(ne_c) > 0.0 ? ne_c : zero(ne_c)
            nc     = ne_pos + d.nH + d.nH2 + d.nHe + d.nHep + hi.n_I
            eqk    = equilibrium_constants(Tgas, d.nH2, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp, ne_c; par)
            dμ_all = delta_mu_ex_7(Tgas, d.nH2, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp, ne_c; hi, par)
            _, dμ_H, dμ_Hp, dμ_He, dμ_Hep, dμ_Hepp, dμ_e = dμ_all
            dlnZ_H   = lnZ_atom(HI_DATA,   Tgas, nc, α3_H)  - eqk.lnZH_id
            dlnZ_He  = lnZ_atom(HEI_DATA,  Tgas, nc, α3_He) - eqk.lnZHe_id
            dlnZ_Hep = lnZ_atom(HEII_DATA, Tgas, nc, α3_He) - eqk.lnZHep_id
            dmu_H   = (dμ_H   + dlnZ_H)   - dμ_Hp   - dμ_e
            dmu_He2 = (dμ_Hep + dlnZ_Hep) - dμ_Hepp - dμ_e
            dmu_He1 = (dμ_He  + dlnZ_He)  - (dμ_Hep + dlnZ_Hep) - dμ_e - _he1_ion_ub_shift(nc * α3_He * HEII_DATA[1][3])
            dr_cr = dr === nothing ? zero(Tgas) : dr
            (count_dual || Tgas isa ForwardDiff.Dual) ? Threads.atomic_add!(_ATOM_SOLVES_DUAL, 1) : Threads.atomic_add!(_ATOM_SOLVES_F64, 1)
            crt = solve_cr_triplet_thermo(Tgas, ne_c, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp,
                                          E_cr, ng_cr, edges_cr;
                                          dr = dr_cr, N_col_H = N_col_H, N_col_He1 = N_col_He1, N_col_He2 = N_col_He2,
                                          nc = nc, α3_H = α3_H, α3_He = α3_He,
                                          dmu_H = dmu_H, dmu_He1 = dmu_He1, dmu_He2 = dmu_He2)
            u, p = eos_nonlte_dens(rho, Tgas, d.nH2, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp;
                                   nD = d.nD, nDp = d.nDp, nHD = d.nHD, n_n = nn_c, par,
                                   cr_E_exc = crt.E_exc, cr_P_ub = crt.P_ub, hi = hi)
        else
            ne_c   = d.ne
            ne_pos = pval(ne_c) > 0.0 ? ne_c : zero(ne_c)
            nc     = ne_pos + d.nH + d.nH2 + d.nHe + d.nHep
            eqk    = equilibrium_constants(Tgas, d.nH2, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp, ne_c; par)
            _, dμ_H, dμ_Hp, dμ_He, dμ_Hep, dμ_Hepp, dμ_e = eqk.dμ
            dlnZ_H   = lnZ_atom(HI_DATA,   Tgas, nc, α3_H)  - eqk.lnZH_id
            dlnZ_He  = lnZ_atom(HEI_DATA,  Tgas, nc, α3_He) - eqk.lnZHe_id
            dlnZ_Hep = lnZ_atom(HEII_DATA, Tgas, nc, α3_He) - eqk.lnZHep_id
            dmu_H   = (dμ_H   + dlnZ_H)   - dμ_Hp   - dμ_e
            dmu_He2 = (dμ_Hep + dlnZ_Hep) - dμ_Hepp - dμ_e
            dmu_He1 = (dμ_He  + dlnZ_He)  - (dμ_Hep + dlnZ_Hep) - dμ_e - _he1_ion_ub_shift(nc * α3_He * HEII_DATA[1][3])
            dr_cr = dr === nothing ? zero(Tgas) : dr
            (count_dual || Tgas isa ForwardDiff.Dual) ? Threads.atomic_add!(_ATOM_SOLVES_DUAL, 1) : Threads.atomic_add!(_ATOM_SOLVES_F64, 1)
            crt = solve_cr_triplet_thermo(Tgas, ne_c, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp,
                                          E_cr, ng_cr, edges_cr;
                                          dr = dr_cr, N_col_H = N_col_H, N_col_He1 = N_col_He1, N_col_He2 = N_col_He2,
                                          nc = nc, α3_H = α3_H, α3_He = α3_He,
                                          dmu_H = dmu_H, dmu_He1 = dmu_He1, dmu_He2 = dmu_He2)
            u, p = eos_nonlte_dens(rho, Tgas, d.nH2, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp;
                                   nD = d.nD, nDp = d.nDp, nHD = d.nHD, n_n = nn_c, par,
                                   cr_E_exc = crt.E_exc, cr_P_ub = crt.P_ub)
        end
        cs = sqrt(max((5.0 / 3.0) * p / rho, zero(p / rho)))
        return (convert(S_out, p), convert(S_out, u), convert(S_out, cs), crt::CRTripletThermo{S_out})
    end
    cfg.microphysics.h2_spectrum === :racppk && throw(ArgumentError("RACPPK requires explicit chemical abundances"))
    u_lte, p_lte = if has_nuc
        eos_lte_nuc(rho, Tgas, Y_nuc, NUC_ZZ, NUC_AA; precomp = nuc_pre, z0 = nuc_z0)
    else
        tab = lte_tab === nothing ? get_lte_table(cfg.microphysics.x_primordial, cfg.microphysics.y_primordial, 0.0) : lte_tab
        lte_eos(tab, rho, Tgas)
    end
    u_s = convert(S_out, u_lte)::S_out
    p_s = convert(S_out, p_lte)::S_out
    cs_s = convert(S_out, sqrt(max((5.0 / 3.0) * p_s / rho, zero(p_s / rho))))::S_out
    return (p_s, u_s, cs_s, nothing)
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
        X   = NUC_AA[I_P] * Y_nuc[I_P] + NUC_AA[I_D] * Y_nuc[I_D]
        Yhe = NUC_AA[I_HE3] * Y_nuc[I_HE3] + NUC_AA[I_HE4] * Y_nuc[I_HE4]
        return (Ye, z2y, X, Yhe)
    end
    X   = cfg.microphysics.x_primordial
    Yhe = cfg.microphysics.y_primordial
    Ye  = 0.5 * (1.0 + X)
    z2y = X + Yhe
    return (Ye, z2y, X, Yhe)
end

@inline function comp_moments(::Type{S}, cfg::TitanConfig, Y_nuc::Union{Nothing,AbstractVector}) where {S<:Real}
    if Y_nuc !== nothing && length(Y_nuc) == NNUC_NS
        Ye  = convert(S, ye_of(Y_nuc))
        z2y = convert(S, z2y_of(Y_nuc))
        X   = convert(S, NUC_AA[I_P] * Y_nuc[I_P] + NUC_AA[I_D] * Y_nuc[I_D])
        Yhe = convert(S, NUC_AA[I_HE3] * Y_nuc[I_HE3] + NUC_AA[I_HE4] * Y_nuc[I_HE4])
        return (Ye, z2y, X, Yhe)
    end
    X   = cfg.microphysics.x_primordial
    Yhe = cfg.microphysics.y_primordial
    Ye  = 0.5 * (1.0 + X)
    z2y = X + Yhe
    return (convert(S, Ye), convert(S, z2y), convert(S, X), convert(S, Yhe))
end

"""C∞, bit-exact (`=== D_OVER_H` at BBN ICs and `value(Dual) === Float64`), bounded (`∈ [0, 1)`) D/H ratio from `(Y_p, Y_d)`."""
@inline function _doh_from_yp_yd(Yp, Yd)
    r = Yd / sqrt(Yp * Yp + 1.0e-120)
    r2 = r * r
    return r / sqrt(sqrt(one(r) + r2 * r2))
end

"""Smooth AD-exact elemental `(X_H, Y_He, d_over_h, n_n)` extracted from `Y_nuc` (or config defaults)."""
@inline function _chem_comp_from_nuc(::Type{S}, rho, cfg::TitanConfig,
                                     Y_nuc::Union{Nothing,AbstractVector}) where {S<:Real}
    if Y_nuc !== nothing && length(Y_nuc) == NNUC_NS
        Yp  = Y_nuc[I_P]
        Yd  = Y_nuc[I_D]
        X_c = convert(S, NUC_AA[I_P] * Yp + NUC_AA[I_D] * Yd)
        Y_c = convert(S, NUC_AA[I_HE3] * Y_nuc[I_HE3] + NUC_AA[I_HE4] * Y_nuc[I_HE4])
        doh = cfg.microphysics.include_deuterium ?
              convert(S, _doh_from_yp_yd(Yp, Yd)) :
              convert(S, D_OVER_H)
        nn  = convert(S, rho * N_AVOG * Y_nuc[I_N])
        return (X_c, Y_c, doh, nn)
    end
    return (convert(S, cfg.microphysics.x_primordial),
            convert(S, cfg.microphysics.y_primordial),
            convert(S, D_OVER_H),
            zero(S))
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
    S = promote_type(typeof(rho), typeof(Tgas), Y_nuc === nothing ? Float64 : eltype(Y_nuc), Float64)
    if op == :constant || op == :powerlaw
        return phase1_opacity(rho, Tgas, cfg)
    elseif op == :high_t
        Ye, z2y, X, Yhe = comp_moments(S, cfg, Y_nuc)
        return high_t_kappas(rho, Tgas, X, Yhe, Ye, z2y)
    elseif op == :stellar_z0 || op == :multigroup_primordial
        Ye, z2y, X, Yhe = comp_moments(S, cfg, Y_nuc)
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

function compute_scales(st::SimState, cfg::TitanConfig;
                        dt::Float64 = 0.0,
                        rad_therm_fixed::Union{Nothing,Vector{Bool}} = nothing,
                        cs_cached::Union{Nothing,Vector{Float64}} = nothing)
    nz = st.nz
    ng = st.ngroups
    s_r = Vector{Float64}(undef, nz + 1)
    s_m = Vector{Float64}(undef, nz + 1)
    s_u = Vector{Float64}(undef, nz + 1)
    s_F = Matrix{Float64}(undef, ng, nz + 1)
    s_w = Vector{Float64}(undef, nz + 1)
    rad_therm = Vector{Bool}(undef, nz)

    r_span = max(st.r[nz + 1] - st.r[1], 1e-30)
    m_tot  = max(st.m[nz + 1] - st.m[1], 1e-30)
    lte_tab = _lte_tab_for(cfg, st)

    cs = Vector{Float64}(undef, nz)
    if cs_cached !== nothing && length(cs_cached) == nz
        copyto!(cs, cs_cached)
    else
        titan_pfor(nz) do k
            Yk = st.nnuc == NNUC_NS ? view(st.Y_nuc, :, k) : nothing
            xk = st.nspecies > 0 ? view(st.x_chem, :, k) : nothing
            _, _, cs[k] = eval_eos(st.rho[k], st.T[k], cfg; Y_nuc = Yk, x_chem = xk, lte_tab)
        end
    end

    if rad_therm_fixed !== nothing && length(rad_therm_fixed) == nz
        copyto!(rad_therm, rad_therm_fixed)
    elseif ng > 0 && cfg.radiation.enabled
        @inbounds for k in 1:nz
            Tk = st.T[k]
            ρk = st.rho[k]
            drk = max(st.r[k + 1] - st.r[k], 0.0)
            Erad_k = 0.0
            for g in 1:ng
                Erad_k += st.E[g, k]
            end
            Elte_k = A_RAD * (Tk * Tk)^2
            if (Tk >= 2500.0) && (ρk * drk >= 1.0) &&
               (Elte_k > 0.0) && (0.05 * Elte_k <= Erad_k <= 20.0 * Elte_k)
                if isfinite(dt)
                    kap_est = 0.35 + 1.0e24 * ρk * (Tk ^ (-3.5))
                    s_est   = kap_est * (9.08e-12 * Tk * Tk * Tk * dt) / max(ρk, 1.0e-30)
                    rad_therm[k] = s_est >= 5.0e12
                else
                    rad_therm[k] = true
                end
            else
                rad_therm[k] = false
            end
        end
    else
        fill!(rad_therm, false)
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
    return NewtonScales(s_r, s_m, s_u, s_F, s_w, rad_therm, cs)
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

const SIMPLEX_COMP_MIN = 5.0e-16

# exp(d) rounds to unity over an asymmetric interval around zero.
# Within a factor of two, form the small correction before rounding
# the density. Outside it use the direct product, in particular to
# avoid cancellation when expm1(d) approaches -1 in rarefaction.
@inline function _density_update(rho,d::Float64)
    abs(d) <= log(2.) ? fma(rho,expm1(d),rho) : rho*exp(d)
end
@inline function _density_update(rho,d::ForwardDiff.Dual)
    updated = _density_update(rho,value(d))
    updated + updated*(d-value(d))
end

# Compensate the addition of a small log-density correction. The low
# word tracks representational loss, not an estimate of the mass error.
# exp and expm1 still have binary64 accuracy. Use the same factor-of-two
# split as the one-word update so large decreases retain their scale.
@inline function _density_update(rho,lo,d::Float64)
    iszero(d) && return rho,lo
    r = _Wide(rho,lo)
    z = abs(d)<=log(2.) ? r+r*expm1(d) : r*exp(d)
    z.hi,z.lo
end
@inline function _density_update(rho,lo,d::ForwardDiff.Dual)
    hi,tail = _density_update(rho,lo,value(d))
    hi+hi*(d-value(d)),tail
end

# Same positive map as posmap. Form the factor in two parts before
# multiplication so a relative update smaller than eps(1)/2 survives.
@inline function _ir_update(E,lo,d::Float64)
    iszero(d) && return E,lo
    W = Base.TwicePrecision{Float64}
    u = abs(d)
    r = u/(1+u)
    factor = W(1.0) + u + (0.5*r*r)
    z = d >= 0 ? W(E,lo)*factor : W(E,lo)/factor
    z.hi,z.lo
end

# Differentiate the smooth map, not its rounding operations. The high
# part carries the tangent and the low part holds the primal roundoff.
@inline function _ir_update(E,lo,d::ForwardDiff.Dual)
    hi,tail = _ir_update(E,lo,value(d))
    v = E * posmap(d)
    (v-value(v))+hi,tail
end

@inline function _ir_storage(E,lo,V,old,k,g=1)
    change = (E-old.E[g,k]) + (lo-old.ir.energy_lo[g,k])
    # Fixed grid at a solution. Keep the volume variation when
    # differentiating with respect to an off-constraint trial radius.
    change*old.dV[k] + E*(V-old.dV[k])
end

"""Keep coupled 3-vertex simplex `(1 - a - b, a, b)` strictly inside IEEE-754 `Float64` mantissa resolution
(`1 - a - b >= SIMPLEX_COMP_MIN ≈ 90 ULPs` when `ug > 0`) without perturbing a minor trace species (`<= 0.25`)."""
@inline function _clamp_simplex_pair(xa::Float64, xb::Float64, ug::Float64)
    a = max(xa, ug)
    b = max(xb, ug)
    if ug > 0.0
        smax = 1.0 - SIMPLEX_COMP_MIN
        ab = a + b
        if ab > smax
            if a >= b && b <= 0.25 * smax
                a = max(smax - b, ug)
            elseif b > a && a <= 0.25 * smax
                b = max(smax - a, ug)
            else
                fac = smax / ab
                a = max(a * fac, ug)
                b = max(b * fac, ug)
            end
        end
    end
    return a, b
end

"""Apply dimensionless Newton step `α * δ` to `st` in place (positive-by-construction via `exp`,
`posmap`, and `unpack_species_softmax`). `underflow_guard` (default `1e-250`, well above
`floatmin(Float64) ≈ 2.2e-308`) prevents unpopulated Wien-tail `E_g` groups, recombined/dissociated
trace `x_chem` species, and depleted trace `Y_nuc` isotopes from rounding to exact `0.0` in IEEE-754
`Float64` arithmetic."""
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
            if isempty(st.rho_lo)
                st.rho[j] = _density_update(st.rho[j],α * δ[off + L.id])
            else
                st.rho[j],st.rho_lo[j] = _density_update(st.rho[j],st.rho_lo[j],α * δ[off + L.id])
            end
            st.T[j]   *= exp(α * δ[off + L.it])
            for g in 1:ng
                d = α * δ[off + idx_E(L, g)]
                if g <= size(st.E_lo,1)
                    Eg_new,lo = _ir_update(st.E[g,j],st.E_lo[g,j],d)
                    st.E_lo[g,j] = Eg_new < underflow_guard ? 0.0 : lo
                else
                    Eg_new = st.E[g, j] * posmap(d)
                end
                st.E[g, j] = max(Eg_new, underflow_guard)
            end
            if ns > 0
                for s in 1:ns
                    δx_buf[s] = α * δ[off + idx_x(L, s)]
                end
                sp = unpack_species_softmax(view(st.x_chem, :, j), δx_buf, inc_D)
                st.x_chem[I_HP, j],  st.x_chem[I_H2, j]   = _clamp_simplex_pair(sp.xHp,  sp.xH2,   underflow_guard)
                st.x_chem[I_HEP, j], st.x_chem[I_HEPP, j] = _clamp_simplex_pair(sp.xHep, sp.xHepp, underflow_guard)
                if inc_D
                    st.x_chem[I_DP, j], st.x_chem[I_HD, j] = _clamp_simplex_pair(sp.xDp, sp.xHD, underflow_guard)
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

# A massive shell can change by much less than its binding energy.
# Form the same products as the total-energy ledger, then round only
# the differences in the continuity and internal-energy equations.
const _Wide = Base.TwicePrecision{Float64}
struct GasStorage
    mass::_Wide
    internal::_Wide
end
@inline function GasStorage(rho::Float64,V::Float64,e::Float64,lo::Float64=0.)
    m = _Wide(rho,lo)*V
    GasStorage(m,m*e)
end

# ForwardDiff differentiates the ordinary product. Replace just its
# primal value so that the differentiated and scalar residuals agree.
@inline _storage_delta(x::Float64,delta::_Wide) = Float64(delta)
@inline _storage_delta(x::ForwardDiff.Dual,delta::_Wide) = (x-value(x))+Float64(delta)
@inline function _mass_storage(rho,V,old::GasStorage,lo=0.)
    _storage_delta(rho*V,_Wide(value(rho),lo)*value(V)-old.mass)
end
@inline function _internal_storage(rho,V,e,old::GasStorage,lo=0.)
    _storage_delta(rho*V*e,_Wide(value(rho),lo)*value(V)*value(e)-old.internal)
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
    kstar::Vector{Float64}         # BDF2 kinetic, turbulent and self-gravity history correction [erg]
    gas::Vector{GasStorage}        # conserved products before stage rounding
    ir::Union{Nothing,TimeRays.Stage}
    lines::Union{Nothing,H2Stage}  # held radiation, transient and stage-local
end

# Historical stage constructors carry conserved history only.
function OldStageData(history::Vararg{Any,17})
    dm,e = history[6],history[7]
    gas = [GasStorage(_Wide(dm[k]),_Wide(dm[k])*e[k]) for k in eachindex(dm)]
    OldStageData(history...,gas,nothing,nothing)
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
                           X::Float64, Y::Float64, inc_D::Bool, freeze_nonlocal::Bool;
                           Y_nuc::Union{Nothing,AbstractMatrix} = nothing) where {T<:Real}
    nz = length(d)
    has_y = Y_nuc !== nothing && size(Y_nuc, 1) == NNUC_NS
    if freeze_nonlocal
        acc_H = 0.0; acc_He1 = 0.0; acc_He2 = 0.0
        @inbounds for k in nz:-1:1
            xDp_k = inc_D ? x[I_DP, k] : zero(T)
            xHD_k = inc_D ? x[I_HD, k] : zero(T)
            if has_y
                Yp = Y_nuc[I_P, k]; Yd = Y_nuc[I_D, k]
                X_k = convert(T, NUC_AA[I_P] * Yp + NUC_AA[I_D] * Yd)
                Y_k = convert(T, NUC_AA[I_HE3] * Y_nuc[I_HE3, k] + NUC_AA[I_HE4] * Y_nuc[I_HE4, k])
                doh_k = inc_D ? convert(T, _doh_from_yp_yd(Yp, Yd)) : convert(T, D_OVER_H)
                sp = species_densities(d[k], X_k, Y_k, x[I_HP, k], x[I_H2, k], x[I_HEP, k], x[I_HEPP, k];
                                       xDp = xDp_k, xHD = xHD_k, include_D = inc_D, d_over_h = doh_k)
            else
                sp = species_densities(d[k], X, Y, x[I_HP, k], x[I_H2, k], x[I_HEP, k], x[I_HEPP, k];
                                       xDp = xDp_k, xHD = xHD_k, include_D = inc_D)
            end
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
            if has_y
                Yp = Y_nuc[I_P, k]; Yd = Y_nuc[I_D, k]
                X_k = convert(T, NUC_AA[I_P] * Yp + NUC_AA[I_D] * Yd)
                Y_k = convert(T, NUC_AA[I_HE3] * Y_nuc[I_HE3, k] + NUC_AA[I_HE4] * Y_nuc[I_HE4, k])
                doh_k = inc_D ? convert(T, _doh_from_yp_yd(Yp, Yd)) : convert(T, D_OVER_H)
                sp = species_densities(d[k], X_k, Y_k, x[I_HP, k], x[I_H2, k], x[I_HEP, k], x[I_HEPP, k];
                                       xDp = xDp_k, xHD = xHD_k, include_D = inc_D, d_over_h = doh_k)
            else
                sp = species_densities(d[k], X, Y, x[I_HP, k], x[I_H2, k], x[I_HEP, k], x[I_HEPP, k];
                                       xDp = xDp_k, xHD = xHD_k, include_D = inc_D)
            end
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
                      inc_D, false;
                      Y_nuc = st.nnuc == NNUC_NS ? st.Y_nuc : nothing)
    return (NcH, NcHe1, NcHe2)
end

function build_old_stage(st::SimState, cfg::TitanConfig; kstar::Vector{Float64} = zeros(Float64, st.nz),
                         ir_snapshot::Bool = false,
                         h2_field::Union{Nothing,H2MaterialField} = nothing)
    nz  = st.nz
    ng  = st.ngroups
    sph = is_spherical(cfg.mesh)
    lte_tab = _lte_tab_for(cfg, st)
    par = _tdc_par(cfg)
    NcH_raw, NcHe1_raw, NcHe2_raw = state_lyman_cols(st, cfg)
    has_lym = NcH_raw !== nothing
    NcH_v   = has_lym ? NcH_raw::Vector{Float64}   : Float64[]
    NcHe1_v = has_lym ? NcHe1_raw::Vector{Float64} : Float64[]
    NcHe2_v = has_lym ? NcHe2_raw::Vector{Float64} : Float64[]

    dV     = Vector{Float64}(undef, nz)
    dm     = Vector{Float64}(undef, nz)
    e_int  = Vector{Float64}(undef, nz)
    p_gas  = Vector{Float64}(undef, nz)
    P_turb = zeros(Float64, nz)
    E_vol  = Matrix{Float64}(undef, ng, nz)
    titan_pfor(nz) do k
        dV[k] = zone_volume(st.r[k], st.r[k + 1], sph)
        dm[k] = st.rho[k] * dV[k]
        Yk = st.nnuc == NNUC_NS ? view(st.Y_nuc, :, k) : nothing
        xk = st.nspecies > 0 ? view(st.x_chem, :, k) : nothing
        Ek = ng > 0 ? view(st.E, :, k) : nothing
        p_gas[k], e_int[k], _ = eval_eos(st.rho[k], st.T[k], cfg; Y_nuc = Yk, x_chem = xk, lte_tab,
                                         E_g = Ek, dr = st.r[k + 1] - st.r[k],
                                         N_col_H   = has_lym ? NcH_v[k]   : nothing,
                                         N_col_He1 = has_lym ? NcHe1_v[k] : nothing,
                                         N_col_He2 = has_lym ? NcHe2_v[k] : nothing)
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
        copy(kstar), [GasStorage(st.rho[k],dV[k],e_int[k],density_tail(st,k)) for k in 1:nz], cfg.radiation.transient_ir ?
            TimeRays.Stage(TimeRays.geometry(st.r,cfg.radiation.ir_rings),copy(st.ir_history),ir_snapshot,copy(st.E_lo)) : nothing,
        h2_field === nothing ? nothing : H2Stage(h2_field,st.nz),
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

include("ZoneResponse.jl")
include("IRPower.jl")
include("IsotopeFlux.jl")
include("ResidualAssembly.jl")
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

"""
    polish_ynuc_at_trial!(st_try, old, cfg, bc, L, dt, θ, ω_mer; underflow_guard = 1e-250) -> Bool

Fast implicit block-tridiagonal `6g-nuc` (`advection + C_mix(w_try) + network_rates!`) Newton polish
on `st_try.Y_nuc` at fixed trial hydro/thermal/convective state `(r_try, rho_try, T_try, u_try, w_try)`.
Eliminates the bilinear turbulent-mixing flux overshoot `ΔC_mix(Δw) * ΔY` (and componentwise `posmap`
distortion across convective burning zones) when a large convective-velocity adjustment `Δw` at `α = 1`
leaves all non-nuclear equations in Armijo descent while spiking `R[idx_Y]`.

Uses the exact `Float64` workspace arrays (`dmn, dmθ, rθ, rcθ, ur, dmdt, dθ, Tθ, C_mix`) just populated
by `residual!` on `st_try`. Never modifies `residual!` or `jv_ad!`, and its output is accepted by
`NewtonKrylov` ONLY if a subsequent full 43-equation `residual!` check confirms strict global Armijo descent.
"""
struct _YNucPolTag end

function polish_ynuc_at_trial!(st_try::SimState, old::OldStageData, cfg::TitanConfig, bc::BoundarySpec,
                               L::EqLayout, dt::Float64, θ::Float64, ω_mer::Vector{Float64};
                               underflow_guard::Float64 = 1.0e-250)
    ny = L.ny
    nz = st_try.nz
    nb = nz + 1
    (ny == NNUC_NS && st_try.nnuc == NNUC_NS && dt > 0.0 && θ > 0.0) || return false
    rws = _resid_ws(Float64, nz, L.ng, L.ns, NNUC_NS)
    length(rws.dmn) == nz || return false

    is_lag = cfg.mesh.mode == :lagrangian
    joint  = !is_lag && cfg.hydro.balanced_isotope_flux
    ltdc   = cfg.convection.enabled && L.iw > 0
    dmn    = rws.dmn
    dmθ    = rws.dmθ
    rθ     = rws.rθ
    rcθ    = rws.rcθ
    ur     = rws.ur
    dmdt   = rws.dmdt
    dθ     = rws.dθ
    Tθ     = rws.Tθ
    C_mix  = rws.C_mix

    Y_bak    = copy(st_try.Y_nuc)
    Y_cur    = copy(Y_bak)
    Y_cand   = Matrix{Float64}(undef, ny, nz)
    Yθ_loc   = Matrix{Float64}(undef, ny, nz)
    Ydot_loc = zeros(Float64, ny, nz)
    RY       = Matrix{Float64}(undef, ny, nz)
    RY_cand  = Matrix{Float64}(undef, ny, nz)
    faces_j  = joint ? Matrix{Float64}(undef, ny, nz) : Matrix{Float64}(undef, 0, 0)
    Ys_row   = Vector{Float64}(undef, nz)
    Yf_row   = Vector{Float64}(undef, nb)
    fm_row   = Vector{Float64}(undef, nb)
    ω_y      = Matrix{Float64}(undef, ny, nz)
    @inbounds for k in 1:nz
        off = (k - 1) * L.neqn
        for i in 1:ny
            ω_y[i, k] = ω_mer[off + idx_Y(L, i)]
        end
    end

    function eval_ry!(out::Matrix{Float64}, Y_in::Matrix{Float64})
        @inbounds for k in 1:nz
            for i in 1:ny
                Yθ_loc[i, k] = θ * Y_in[i, k] + (1.0 - θ) * old.Y_nuc[i, k]
            end
            if Tθ[k] < 1.0e5
                for i in 1:ny
                    Ydot_loc[i, k] = 0.0
                end
            else
                network_rates!(view(Ydot_loc, :, k), dθ[k], Tθ[k], view(Yθ_loc, :, k))
            end
        end
        joint && balanced_faces!(faces_j, Yθ_loc, rθ, rcθ, ur, nz)
        @inbounds for i in 1:ny
            for k in 1:nz
                Ys_row[k] = Yθ_loc[i, k]
            end
            Yf_row[1] = Ys_row[1]
            fm_row[1] = 0.0
            for j in 2:nz
                Yf_row[j] = joint ? faces_j[i, j] : (is_lag ? 0.0 : vanleer_face(Ys_row, rθ, rcθ, ur[j], j, nz))
                fm_row[j] = ltdc ? (-C_mix[j] * (Ys_row[j] - Ys_row[j - 1])) : 0.0
            end
            Yf_row[nb] = (bc.outer_kind == :inflow && ur[nb] < 0.0 && bc.Y_outer !== nothing && i <= length(bc.Y_outer)) ?
                         Float64(bc.Y_outer[i]) : Ys_row[nz]
            fm_row[nb] = 0.0
            for k in 1:nz
                out[i, k] = (dmn[k] * Y_in[i, k] - old.dm[k] * old.Y_nuc[i, k]) / dt +
                            (dmdt[k + 1] * Yf_row[k + 1] - dmdt[k] * Yf_row[k]) +
                            (fm_row[k + 1] - fm_row[k]) -
                            dmθ[k] * Ydot_loc[i, k]
            end
        end
        m2 = 0.0
        @inbounds for k in 1:nz, i in 1:ny
            v = ω_y[i, k] * out[i, k]
            if !isfinite(v)
                return Inf
            end
            m2 += v * v
        end
        return sqrt(m2)
    end

    m_init = eval_ry!(RY, Y_cur)
    (isfinite(m_init) && m_init > 0.0) || return false
    m_cur = m_init

    sub_s  = zeros(Float64, nz)
    diag_s = zeros(Float64, nz)
    sup_s  = zeros(Float64, nz)
    @inbounds for k in 1:nz
        diag_s[k] = dmn[k] / dt
    end
    if ltdc
        @inbounds for j in 2:nz
            c = θ * C_mix[j]
            diag_s[j - 1] += c
            sup_s[j - 1]  -= c
            diag_s[j]     += c
            sub_s[j]      -= c
        end
    end
    if !is_lag
        @inbounds for j in 2:nz
            c = θ * dmdt[j]
            if ur[j] >= 0.0
                diag_s[j - 1] += c
                sub_s[j]      -= c
            else
                sup_s[j - 1]  += c
                diag_s[j]     -= c
            end
        end
        if !(bc.outer_kind == :inflow && ur[nb] < 0.0 && bc.Y_outer !== nothing)
            diag_s[nz] += θ * dmdt[nb]
        end
    end

    G_mod = zeros(Float64, ny, ny, nz)
    d_mod = zeros(Float64, ny, nz)
    ΔY    = zeros(Float64, ny, nz)
    A_k   = zeros(Float64, ny, ny)
    U_mat = zeros(Float64, ny, ny)
    rhs_k = zeros(Float64, ny)
    DType = ForwardDiff.Dual{ForwardDiff.Tag{_YNucPolTag,Float64},Float64,NNUC_NS}
    Yd_du = Vector{DType}(undef, ny)
    Y_du  = Vector{DType}(undef, ny)
    unit_p = ntuple(j -> ForwardDiff.Partials{NNUC_NS,Float64}(ntuple(i -> i == j ? 1.0 : 0.0, Val(NNUC_NS))), Val(NNUC_NS))
    q_thr = underflow_guard > 0.0 ? 1.01 * underflow_guard : -1.0

    for _ in 1:6
        solve_ok = true
        @inbounds for k in 1:nz
            fill!(A_k, 0.0)
            dk = diag_s[k]
            for i in 1:ny
                A_k[i, i] = dk
                rhs_k[i]  = -RY[i, k]
            end
            if Tθ[k] >= 1.0e5
                for i in 1:ny
                    Y_du[i] = DType(θ * Y_cur[i, k] + (1.0 - θ) * old.Y_nuc[i, k], unit_p[i])
                end
                network_rates!(Yd_du, dθ[k], Tθ[k], Y_du)
                fac_n = θ * dmθ[k]
                for j in 1:ny, i in 1:ny
                    A_k[i, j] -= fac_n * ForwardDiff.partials(Yd_du[i], j)
                end
            end
            if k >= 2 && sub_s[k] != 0.0
                sk = sub_s[k]
                for j in 1:ny, i in 1:ny
                    A_k[i, j] -= sk * G_mod[i, j, k - 1]
                end
                for i in 1:ny
                    rhs_k[i] -= sk * d_mod[i, k - 1]
                end
            end
            fill!(U_mat, 0.0)
            if k < nz && sup_s[k] != 0.0
                uk = sup_s[k]
                for i in 1:ny
                    U_mat[i, i] = uk
                end
            end
            for i in 1:ny
                if Y_cur[i, k] <= q_thr && RY[i, k] >= 0.0
                    for j in 1:ny
                        A_k[i, j]   = 0.0
                        U_mat[i, j] = 0.0
                    end
                    A_k[i, i] = 1.0
                    rhs_k[i]  = 0.0
                end
            end
            F_lu = lu!(A_k; check = false)
            if !issuccess(F_lu)
                solve_ok = false
                break
            end
            ldiv!(view(d_mod, :, k), F_lu, rhs_k)
            if k < nz
                ldiv!(view(G_mod, :, :, k), F_lu, U_mat)
            end
        end
        (solve_ok && all(isfinite, d_mod)) || break

        @inbounds for i in 1:ny
            ΔY[i, nz] = d_mod[i, nz]
        end
        @inbounds for k in (nz - 1):-1:1
            for i in 1:ny
                s = d_mod[i, k]
                for j in 1:ny
                    s -= G_mod[i, j, k] * ΔY[j, k + 1]
                end
                ΔY[i, k] = s
            end
        end
        all(isfinite, ΔY) || break

        @inbounds for k in 1:nz, i in 1:ny
            if Y_cur[i, k] <= q_thr && ΔY[i, k] < 0.0
                ΔY[i, k] = 0.0
            end
        end

        β = 1.0
        step_ok = false
        for _ in 1:9
            @inbounds for k in 1:nz, i in 1:ny
                Y_cand[i, k] = max(Y_cur[i, k] + β * ΔY[i, k], underflow_guard)
            end
            m_cand = eval_ry!(RY_cand, Y_cand)
            if isfinite(m_cand) && m_cand < (1.0 - 1.0e-4 * β) * m_cur
                copyto!(Y_cur, Y_cand)
                copyto!(RY, RY_cand)
                m_cur = m_cand
                step_ok = true
                break
            end
            β *= 0.5
        end
        (!step_ok || m_cur <= 1.0e-11) && break
    end

    if m_cur < 0.90 * m_init
        copyto!(st_try.Y_nuc, Y_cur)
        return true
    end
    copyto!(st_try.Y_nuc, Y_bak)
    return false
end

export BoundarySpec, EqLayout, idx_E, idx_F, idx_x, idx_Y, NewtonScales, compute_scales, apply_update!,
       conduction_table_diagnostic, conduction_table_summary,
       ideal_eos, eval_eos, comp_moments, phase1_opacity, eval_opacity,
       accum_lyman_cols!, state_lyman_cols,
       OldStageData, build_old_stage, precomp_nuc_eos, residual!, polish_ynuc_at_trial!

end # module Residuals
