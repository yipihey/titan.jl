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
using ..MeshMotion: is_spherical, face_area, zone_volume, vanleer_face, upwind_face
using ..Gravity: grav_accel, ExternalHalo, halo_mass
using ..BezierVEF: bezier_eddfac!
using ..MultigroupRad: planck_group_fracs!, planck_dB_group_fracs!, vefq, interface_chi, flux_tie_weight,
                       electron_conduction_flux, inv_kappa_cond
using ..FermiDirac: pval, electron_pe_derivs
using ..FreeEnergyEOS: eos_nonlte_dens, eos_lte_nuc, EosLteNucPrecomp, precomp_eos_lte_nuc,
                       thermo_from_up, HI_DATA, HEI_DATA, HEII_DATA, lnZ_atom, DEFAULT_HSPAR,
                       HeavyIons, empty_heavy_ions,
                       metal_comp_from_nuc, metal_comp_from_z, metal_ions_fixed_hhe, delta_mu_ex_7
using ..LteCache: LTETable, get_lte_table, lte_eos
using ..NucNet: NS as NNUC_NS, ZZ as NUC_ZZ, AA as NUC_AA, I_P, I_D, I_HE3, I_HE4, I_N,
                ye_of, z2y_of, network_rates!, eps_nuc
using ..Neutrinos: eps_nu
using ..HighTOpacity: high_t_kappas, stellar_z0_kappas, kappa_cond_comp, load_stellar_table, CRHO0, CRHO_TOP, CT0, CT_TOP
using ..ModelAtom: solve_cr_triplet, solve_cr_triplet_summary, solve_cr_triplet_thermo,
                   CR_SUMMARY_NSH, CR_SUMMARY_MAXG, CR_TRIPLET_SUM_LEN,
                   CRAtomSummary, CRTripletSummary, _alloc_cr_sum_buf,
                   CRAtomResult, CRTripletResult, CRTripletThermo
using ..H2Levels: h2_cooling_analytic
using ..PrimordialNet: I_HP, I_H2, I_HEP, I_HEPP, I_DP, I_HD, D_OVER_H,
                       get_photo_table, unpack_species_softmax, species_densities,
                       equilibrium_constants, primordial_rhs, hd_cooling
using ..MultigroupOpacity: get_opacity_table, eval_multigroup_opacity!, vef_source
using ..LyaPressure: lya_sigma0_av, lya_escape_prob
using ..TDC: TDCPar, TDCGeom, TDCBack, fb_smooth, blob_sup, tdc_ay, tdc_a0_u, tdc_flux,
             tdc_pturb, tdc_F!, tdc_exchange, tdc_gas_exchange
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
    rad_outer::Symbol    = :cmb       # :cmb (F = c g_out (E - E_cmb)), :reflect (F = 0), :marshak
    T_rad_inner::Float64 = 0.0        # incident/spectral temperature at inner boundary if :incident or :flux
    L_rad_inner::Float64 = 0.0        # total inner radiative luminosity [erg s⁻¹] if rad_inner == :flux
    T_rad_outer::Float64 = -1.0       # if < 0, uses cfg.radiation.t_cmb
    ext_halo::Union{Nothing,ExternalHalo} = nothing # optional static spherical DM halo
    x_outer::Union{Nothing,Vector{Float64}} = nothing # optional inflow chemical composition at j = nz + 1
    Y_outer::Union{Nothing,Vector{Float64}} = nothing # optional inflow nuclear composition at j = nz + 1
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
        par = DEFAULT_HSPAR
        α3_H  = par.α_ub_H^3
        α3_He = par.α_ub_He^3
        # Metals at the kinetic H/He state: `hi` carries their stage moments (inactive/empty at Z = 0).
        # Use direct `if mcomp !== nothing` union-splitting so `mcomp` and `hi` infer concretely with zero boxing.
        mcomp = _coupled_metal_comp(rho, cfg, has_nuc ? Y_nuc : nothing)
        if mcomp !== nothing
            hi = metal_ions_fixed_hhe(rho, Tgas, d.nH2, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp, d.ne, mcomp;
                                      par = DEFAULT_HSPAR, mode = cfg.microphysics.metal_eos_mode)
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
            dmu_He1 = (dμ_He  + dlnZ_He)  - (dμ_Hep + dlnZ_Hep) - dμ_e - nc * α3_He * HEII_DATA[1][3]
            dr_cr = dr === nothing ? zero(Tgas) : dr
            (count_dual || Tgas isa ForwardDiff.Dual) ? Threads.atomic_add!(_ATOM_SOLVES_DUAL, 1) : Threads.atomic_add!(_ATOM_SOLVES_F64, 1)
            cr_out = if ng_cr <= CR_SUMMARY_MAXG
                solve_cr_triplet_summary(Tgas, ne_c, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp,
                                         E_cr, ng_cr, edges_cr;
                                         dr = dr_cr, N_col_H = N_col_H, N_col_He1 = N_col_He1, N_col_He2 = N_col_He2,
                                         nc = nc, α3_H = α3_H, α3_He = α3_He,
                                         dmu_H = dmu_H, dmu_He1 = dmu_He1, dmu_He2 = dmu_He2,
                                         need_opac = need_opac)::CRTripletSummary{S_out}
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
                                   nD = d.nD, nDp = d.nDp, nHD = d.nHD, n_n = nn_c,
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
            dmu_He1 = (dμ_He  + dlnZ_He)  - (dμ_Hep + dlnZ_Hep) - dμ_e - nc * α3_He * HEII_DATA[1][3]
            dr_cr = dr === nothing ? zero(Tgas) : dr
            (count_dual || Tgas isa ForwardDiff.Dual) ? Threads.atomic_add!(_ATOM_SOLVES_DUAL, 1) : Threads.atomic_add!(_ATOM_SOLVES_F64, 1)
            cr_out = if ng_cr <= CR_SUMMARY_MAXG
                solve_cr_triplet_summary(Tgas, ne_c, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp,
                                         E_cr, ng_cr, edges_cr;
                                         dr = dr_cr, N_col_H = N_col_H, N_col_He1 = N_col_He1, N_col_He2 = N_col_He2,
                                         nc = nc, α3_H = α3_H, α3_He = α3_He,
                                         dmu_H = dmu_H, dmu_He1 = dmu_He1, dmu_He2 = dmu_He2,
                                         need_opac = need_opac)::CRTripletSummary{S_out}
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
                                   nD = d.nD, nDp = d.nDp, nHD = d.nHD, n_n = nn_c,
                                   cr_E_exc = cr_E_exc, cr_P_ub = cr_P_ub)
        end
        cs = sqrt(max((5.0 / 3.0) * p / rho, zero(p / rho)))
        return (convert(S_out, p), convert(S_out, u), convert(S_out, cs), cr_out)
    end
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
        par = DEFAULT_HSPAR
        α3_H  = par.α_ub_H^3
        α3_He = par.α_ub_He^3
        mcomp = _coupled_metal_comp(rho, cfg, has_nuc ? Y_nuc : nothing)
        if mcomp !== nothing
            hi = metal_ions_fixed_hhe(rho, Tgas, d.nH2, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp, d.ne, mcomp;
                                      par = DEFAULT_HSPAR, mode = cfg.microphysics.metal_eos_mode)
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
            dmu_He1 = (dμ_He  + dlnZ_He)  - (dμ_Hep + dlnZ_Hep) - dμ_e - nc * α3_He * HEII_DATA[1][3]
            dr_cr = dr === nothing ? zero(Tgas) : dr
            (count_dual || Tgas isa ForwardDiff.Dual) ? Threads.atomic_add!(_ATOM_SOLVES_DUAL, 1) : Threads.atomic_add!(_ATOM_SOLVES_F64, 1)
            crt = solve_cr_triplet_thermo(Tgas, ne_c, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp,
                                          E_cr, ng_cr, edges_cr;
                                          dr = dr_cr, N_col_H = N_col_H, N_col_He1 = N_col_He1, N_col_He2 = N_col_He2,
                                          nc = nc, α3_H = α3_H, α3_He = α3_He,
                                          dmu_H = dmu_H, dmu_He1 = dmu_He1, dmu_He2 = dmu_He2)
            u, p = eos_nonlte_dens(rho, Tgas, d.nH2, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp;
                                   nD = d.nD, nDp = d.nDp, nHD = d.nHD, n_n = nn_c,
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
            dmu_He1 = (dμ_He  + dlnZ_He)  - (dμ_Hep + dlnZ_Hep) - dμ_e - nc * α3_He * HEII_DATA[1][3]
            dr_cr = dr === nothing ? zero(Tgas) : dr
            (count_dual || Tgas isa ForwardDiff.Dual) ? Threads.atomic_add!(_ATOM_SOLVES_DUAL, 1) : Threads.atomic_add!(_ATOM_SOLVES_F64, 1)
            crt = solve_cr_triplet_thermo(Tgas, ne_c, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp,
                                          E_cr, ng_cr, edges_cr;
                                          dr = dr_cr, N_col_H = N_col_H, N_col_He1 = N_col_He1, N_col_He2 = N_col_He2,
                                          nc = nc, α3_H = α3_H, α3_He = α3_He,
                                          dmu_H = dmu_H, dmu_He1 = dmu_He1, dmu_He2 = dmu_He2)
            u, p = eos_nonlte_dens(rho, Tgas, d.nH2, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp;
                                   nD = d.nD, nDp = d.nDp, nHD = d.nHD, n_n = nn_c,
                                   cr_E_exc = crt.E_exc, cr_P_ub = crt.P_ub)
        end
        cs = sqrt(max((5.0 / 3.0) * p / rho, zero(p / rho)))
        return (convert(S_out, p), convert(S_out, u), convert(S_out, cs), crt::CRTripletThermo{S_out})
    end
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

@inline _tdc_par(cfg::TitanConfig) = TDCPar(
    A_s = 1.0, A_d = 1.0, A_c = 1.0,
    α_p = 2.0 / 3.0,
    α_t = cfg.convection.alpha_t,
    α_D = cfg.convection.alpha_d,
)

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

function build_old_stage(st::SimState, cfg::TitanConfig; kstar::Vector{Float64} = zeros(Float64, st.nz))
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
                           nuc_pre::Union{Nothing,EosLteNucPrecomp} = nothing,
                           rad_wt::Real = 1.0)
    e, p, de_dρ, de_dT, dP_dρ, dP_dT = _eval_eos_up_derivs(rho, Tgas, cfg, Yk, lte_tab; nuc_pre)
    TR    = promote_type(typeof(rho), typeof(Tgas), typeof(rad_wt))
    rw    = lrad ? convert(TR, rad_wt) : zero(TR)
    P_tot = lrad ? (p + rw * (A_RAD * Tgas^4 / 3.0)) : p
    PT    = lrad ? (dP_dT + rw * ((4.0 / 3.0) * A_RAD * Tgas^3)) : dP_dT
    eT    = lrad ? (de_dT + rw * (4.0 * A_RAD * Tgas^3 / rho)) : de_dT
    χρ  = rho * dP_dρ / P_tot
    χT  = Tgas * PT / P_tot
    δ   = χT / χρ
    # Exact subtraction-free Mayer/Maxwell forms (zero cancellation when P_rad >> P_gas!)
    cP  = eT + (Tgas * PT * PT) / (rho * rho * dP_dρ)
    Γ1  = χρ + (Tgas * PT * PT) / (rho * P_tot * eT)
    cs  = _sqrt_nn(Γ1 * P_tot / rho)
    return (Γ1, δ, cP, P_tot, cs)
end

struct _SVec6{S} <: AbstractVector{S}
    t::NTuple{6,S}
    n::Int
end
Base.size(v::_SVec6) = (v.n,)
Base.IndexStyle(::Type{<:_SVec6}) = IndexLinear()
@inline Base.getindex(v::_SVec6, i::Int) = @inbounds v.t[i]

@inline _lr_compl(c) = pval(c) <= 0.0 ? c - pval(c) : c

@inline _lresp_flip_mask(x_col, ns::Int, inc_D::Bool)::Int =
    ((ns >= 2 && pval(x_col[1]) > 0.5) ? 1 : 0) |
    ((ns >= 4 && pval(x_col[4]) > 0.5) ? 2 : 0) |
    ((inc_D && ns >= 6 && pval(x_col[5]) > 0.5) ? 4 : 0)

struct _LRespLocal{PT,YF,CRT}
    cfg::TitanConfig
    X::Float64
    Y::Float64
    d_over_h::Float64
    inc_D::Bool
    lrad::Bool
    ng_eff::Int
    ns::Int
    n_in::Int
    flip_mask::Int
    edges::Vector{Float64}
    pt::PT
    Y_nuc::YF                               # frozen abundances (Nothing or Vector{Float64})
    cr::Base.RefValue{Union{Nothing,CRT}}   # Float64 CR-atom summary/triplet of the last evaluation (see `lresp_aux`)
end

struct _LRespLocalDynY{PT}
    cfg::TitanConfig
    inc_D::Bool
    lrad::Bool
    ng_eff::Int
    ns::Int
    n_base::Int
    flip_mask::Int
    edges::Vector{Float64}
    pt::PT
end

# Float64 copy of a (Dual-valued) CR-triplet / summary / any nested NamedTuple, Tuple or array of numbers.
@inline _strip_dual(x::ForwardDiff.Dual) = value(x)
@inline _strip_dual(x::Number) = x
_strip_dual(x::AbstractArray{<:Number}) = Float64[_strip_dual(z) for z in x]
@inline function _strip_dual(cr::CRTripletSummary)
    cr isa CRTripletSummary{Float64} && return cr
    buf = Vector{Float64}(undef, CR_TRIPLET_SUM_LEN)
    @inbounds for i in 1:CR_TRIPLET_SUM_LEN
        buf[i] = Float64(value(cr.buf[i]))
    end
    return CRTripletSummary{Float64}(cr.ng, buf)
end
function _strip_dual(a::CRAtomResult)
    return CRAtomResult{Float64}(
        Float64[value(z) for z in a.n_lev], Float64(value(a.n_tail)),
        Float64(value(a.S_CR)), Float64(value(a.α_CR_ne)),
        Float64(value(a.S_eff)), Float64(value(a.α_eff_ne)),
        Float64(value(a.net_ion)), Float64(value(a.Γ_1)),
        Float64(value(a.α_tot)), Float64(value(a.α_B)),
        Float64[value(z) for z in a.Λ_bb_g], Float64(value(a.Λ_bb_tot)), Float64(value(a.Λ_rec)),
        Float64[value(z) for z in a.α_bf_net_g], Float64[value(z) for z in a.α_E_sp_g],
        Float64(value(a.E_exc)), Float64(value(a.P_ub)),
        Float64(value(a.S1)), Float64(value(a.Sp)),
    )
end
_strip_dual(cr::CRTripletResult) = CRTripletResult{Float64}(_strip_dual(cr.H), _strip_dual(cr.He1), _strip_dual(cr.He2), cr.models)
_strip_dual(x::Union{NamedTuple,Tuple}) = map(_strip_dual, x)
_strip_dual(x) = x

lresp_aux(fl::_LRespLocal) = fl.cr[]

# Float64 constant lifted to the Dual type `T` with all-zero partials (same nesting as `_strip_dual`).
@inline _lift_const(::Type{T}, x::AbstractFloat) where {T} = convert(T, x)
@inline _lift_const(::Type{T}, x::Number) where {T} = x
_lift_const(::Type{T}, x::AbstractArray{<:AbstractFloat}) where {T} = T[convert(T, z) for z in x]
@inline function _lift_const(::Type{T}, cr::CRTripletSummary{Float64}) where {T}
    T === Float64 && return cr
    buf = _alloc_cr_sum_buf(T)
    @inbounds for i in 1:CR_TRIPLET_SUM_LEN
        buf[i] = convert(T, cr.buf[i])
    end
    return CRTripletSummary{T}(cr.ng, buf)
end
function _lift_const(::Type{T}, a::CRAtomResult{Float64}) where {T}
    return CRAtomResult{T}(
        T[convert(T, z) for z in a.n_lev], convert(T, a.n_tail),
        convert(T, a.S_CR), convert(T, a.α_CR_ne),
        convert(T, a.S_eff), convert(T, a.α_eff_ne),
        convert(T, a.net_ion), convert(T, a.Γ_1),
        convert(T, a.α_tot), convert(T, a.α_B),
        T[convert(T, z) for z in a.Λ_bb_g], convert(T, a.Λ_bb_tot), convert(T, a.Λ_rec),
        T[convert(T, z) for z in a.α_bf_net_g], T[convert(T, z) for z in a.α_E_sp_g],
        convert(T, a.E_exc), convert(T, a.P_ub),
        convert(T, a.S1), convert(T, a.Sp),
    )
end
_lift_const(::Type{T}, cr::CRTripletResult{Float64}) where {T} =
    CRTripletResult{T}(_lift_const(T, cr.H), _lift_const(T, cr.He1), _lift_const(T, cr.He2), cr.models)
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

const _SLOT_KEY_BUF = [sizehint!(Float64[], 64) for _ in 1:TITAN_MAX_SLOTS]
const _SLOT_EX_BUF    = [sizehint!(Float64[], 32) for _ in 1:TITAN_MAX_SLOTS]
const _SLOT_EXKEY_BUF = [sizehint!(Float64[], 32) for _ in 1:TITAN_MAX_SLOTS]
@inline function _get_key_buf()
    s = titan_slot()
    buf = s > 0 ? (@inbounds _SLOT_KEY_BUF[s]) :
          get!(() -> sizehint!(Float64[], 64), task_local_storage(), :titan_key_buf)::Vector{Float64}
    empty!(buf)
    return buf
end
@inline function _get_ex_buf()
    s = titan_slot()
    buf = s > 0 ? (@inbounds _SLOT_EX_BUF[s]) :
          get!(() -> sizehint!(Float64[], 32), task_local_storage(), :titan_ex_buf)::Vector{Float64}
    empty!(buf)
    return buf
end
@inline function _get_exkey_buf()
    s = titan_slot()
    buf = s > 0 ? (@inbounds _SLOT_EXKEY_BUF[s]) :
          get!(() -> sizehint!(Float64[], 32), task_local_storage(), :titan_exkey_buf)::Vector{Float64}
    empty!(buf)
    return buf
end

const _SLOT_INS_BUF = [Dict{DataType,Any}() for _ in 1:TITAN_MAX_SLOTS]
@inline function _get_ins_buf(::Type{T}, n_in::Int) where {T}
    s = titan_slot()
    d = s > 0 ? (@inbounds _SLOT_INS_BUF[s]) :
        get!(() -> Dict{DataType,Any}(), task_local_storage(), :titan_ins_buf)::Dict{DataType,Any}
    v = get(d, T, nothing)
    if v === nothing
        iv = Vector{T}(undef, n_in)
        d[T] = iv
        return iv
    end
    iv = v::Vector{T}
    length(iv) != n_in && resize!(iv, n_in)
    return iv
end

function (fl::_LRespLocal)(z::AbstractVector{S}) where {S}
    ρz = z[1]; Tz = z[2]
    fm = fl.flip_mask
    xH2   = fl.ns >= 2 ? z[4] : zero(S)
    xHp   = fl.ns >= 1 ? ((fm & 1) != 0 ? (one(S) - z[3] - xH2) : z[3]) : zero(S)
    xHep  = fl.ns >= 4 ? z[5] : zero(S)
    xHepp = fl.ns >= 4 ? ((fm & 2) != 0 ? (one(S) - xHep - z[6]) : z[6]) : zero(S)
    xHD   = fl.inc_D ? z[8] : zero(S)
    xDp   = fl.inc_D ? ((fm & 4) != 0 ? (one(S) - z[7] - xHD) : z[7]) : zero(S)
    x_vec = _SVec6{S}((xHp, xH2, xHep, xHepp, xDp, xHD), fl.ns)
    Ez_all = view(z, (3 + fl.ns):(2 + fl.ns + fl.ng_eff))
    Ez_cr  = fl.lrad ? Ez_all : view(z, 1:0)
    N_H2_z     = z[fl.n_in - 4]
    N_out_Hz   = z[fl.n_in - 3]
    N_out_He1z = z[fl.n_in - 2]
    N_out_He2z = z[fl.n_in - 1]
    dr_z       = z[fl.n_in]
    sp_z = species_densities(ρz, fl.X, fl.Y, xHp, xH2, xHep, xHepp;
                             xDp = xDp, xHD = xHD, include_D = fl.inc_D, d_over_h = fl.d_over_h, straight_through = true)
    N_col_Hz   = N_out_Hz   + sp_z.nH   * dr_z
    N_col_He1z = N_out_He1z + sp_z.nHe  * dr_z
    N_col_He2z = N_out_He2z + sp_z.nHep * dr_z
    mcomp = _coupled_metal_comp(ρz, fl.cfg, fl.Y_nuc)
    hi_z = mcomp !== nothing ?
        metal_ions_fixed_hhe(ρz, Tz, sp_z.nH2, sp_z.nH, sp_z.nHp, sp_z.nHe, sp_z.nHep, sp_z.nHepp, sp_z.ne, mcomp;
                             par = DEFAULT_HSPAR, mode = fl.cfg.microphysics.metal_eos_mode) :
        empty_heavy_ions(S)
    # Exact SAME _eval_eos_cr call (including CR excited-state energy, excluded-volume pressure & cumulative Lyman columns!)
    b_z = Vector{S}(undef, fl.ng_eff)
    planck_group_fracs!(b_z, Tz, fl.ng_eff, fl.edges)
    pt_rhs = fl.lrad ? fl.pt : nothing
    out = Vector{S}(undef, fl.inc_D ? 8 : 6)
    if S <: ForwardDiff.Dual && ForwardDiff.valtype(S) <: ForwardDiff.Dual
        p_z, u_z, _, crt = _eval_eos_cr_thermo(ρz, Tz, fl.cfg; Y_nuc = fl.Y_nuc, x_chem = x_vec, E_g = Ez_cr, dr = dr_z,
                                               N_col_H = N_col_Hz, N_col_He1 = N_col_He1z, N_col_He2 = N_col_He2z,
                                               straight_through = true)
        rhs = primordial_rhs(ρz, Tz, xHp, xH2, xHep, xHepp, Ez_cr, b_z, pt_rhs;
                             X = fl.X, Y = fl.Y, d_over_h = fl.d_over_h, hi = hi_z,
                             xDp, xHD, include_D = fl.inc_D,
                             N_H2_col = N_H2_z, dr = dr_z,
                             N_col_H = N_col_Hz, N_col_He1 = N_col_He1z, N_col_He2 = N_col_He2z,
                             cr_trip = crt, straight_through = true)
        @inbounds begin
            out[1] = p_z; out[2] = u_z
            out[3] = (fm & 1) != 0 ? (-rhs.dx_Hp - rhs.dx_H2) : rhs.dx_Hp
            out[4] = rhs.dx_H2
            out[5] = rhs.dx_Hep
            out[6] = (fm & 2) != 0 ? (-rhs.dx_Hep - rhs.dx_Hepp) : rhs.dx_Hepp
            if fl.inc_D
                out[7] = (fm & 4) != 0 ? (-rhs.dx_Dp - rhs.dx_HD) : rhs.dx_Dp
                out[8] = rhs.dx_HD
            end
        end
        return out
    end
    p_z, u_z, _, cr_out = _eval_eos_cr(ρz, Tz, fl.cfg; Y_nuc = fl.Y_nuc, x_chem = x_vec, E_g = Ez_cr, dr = dr_z,
                                       N_col_H = N_col_Hz, N_col_He1 = N_col_He1z, N_col_He2 = N_col_He2z,
                                       straight_through = true)
    rhs = primordial_rhs(ρz, Tz, xHp, xH2, xHep, xHepp, Ez_cr, b_z, pt_rhs;
                         X = fl.X, Y = fl.Y, d_over_h = fl.d_over_h, hi = hi_z,
                         xDp, xHD, include_D = fl.inc_D,
                         N_H2_col = N_H2_z, dr = dr_z,
                         N_col_H = N_col_Hz, N_col_He1 = N_col_He1z, N_col_He2 = N_col_He2z,
                         cr_trip = cr_out, straight_through = true)
    fl.cr[] = cr_out === nothing ? nothing : _strip_dual(cr_out)
    @inbounds begin
        out[1] = p_z
        out[2] = u_z
        out[3] = (fm & 1) != 0 ? (-rhs.dx_Hp - rhs.dx_H2) : rhs.dx_Hp
        out[4] = rhs.dx_H2
        out[5] = rhs.dx_Hep
        out[6] = (fm & 2) != 0 ? (-rhs.dx_Hep - rhs.dx_Hepp) : rhs.dx_Hepp
        if fl.inc_D
            out[7] = (fm & 4) != 0 ? (-rhs.dx_Dp - rhs.dx_HD) : rhs.dx_Dp
            out[8] = rhs.dx_HD
        end
    end
    return out
end

function (fl::_LRespLocalDynY)(z::AbstractVector{S}) where {S}
    ρz = z[1]; Tz = z[2]
    fm = fl.flip_mask
    xH2   = fl.ns >= 2 ? z[4] : zero(S)
    xHp   = fl.ns >= 1 ? ((fm & 1) != 0 ? (one(S) - z[3] - xH2) : z[3]) : zero(S)
    xHep  = fl.ns >= 4 ? z[5] : zero(S)
    xHepp = fl.ns >= 4 ? ((fm & 2) != 0 ? (one(S) - xHep - z[6]) : z[6]) : zero(S)
    xHD   = fl.inc_D ? z[8] : zero(S)
    xDp   = fl.inc_D ? ((fm & 4) != 0 ? (one(S) - z[7] - xHD) : z[7]) : zero(S)
    x_vec = _SVec6{S}((xHp, xH2, xHep, xHepp, xDp, xHD), fl.ns)
    Ez_all = view(z, (3 + fl.ns):(2 + fl.ns + fl.ng_eff))
    Ez_cr  = fl.lrad ? Ez_all : view(z, 1:0)
    N_H2_z     = z[fl.n_base - 4]
    N_out_Hz   = z[fl.n_base - 3]
    N_out_He1z = z[fl.n_base - 2]
    N_out_He2z = z[fl.n_base - 1]
    dr_z       = z[fl.n_base]
    Yz         = view(z, (fl.n_base + 1):(fl.n_base + NNUC_NS))
    Xz, Yhez, dohz, _ = _chem_comp_from_nuc(S, ρz, fl.cfg, Yz)
    sp_z = species_densities(ρz, Xz, Yhez, xHp, xH2, xHep, xHepp;
                             xDp = xDp, xHD = xHD, include_D = fl.inc_D, d_over_h = dohz, straight_through = true)
    N_col_Hz   = N_out_Hz   + sp_z.nH   * dr_z
    N_col_He1z = N_out_He1z + sp_z.nHe  * dr_z
    N_col_He2z = N_out_He2z + sp_z.nHep * dr_z
    mcomp = _coupled_metal_comp(ρz, fl.cfg, Yz)
    hi_z = mcomp !== nothing ?
        metal_ions_fixed_hhe(ρz, Tz, sp_z.nH2, sp_z.nH, sp_z.nHp, sp_z.nHe, sp_z.nHep, sp_z.nHepp, sp_z.ne, mcomp;
                             par = DEFAULT_HSPAR, mode = fl.cfg.microphysics.metal_eos_mode) :
        empty_heavy_ions(S)
    b_z = Vector{S}(undef, fl.ng_eff)
    planck_group_fracs!(b_z, Tz, fl.ng_eff, fl.edges)
    pt_rhs = fl.lrad ? fl.pt : nothing
    out = Vector{S}(undef, fl.inc_D ? 8 : 6)
    if S <: ForwardDiff.Dual && ForwardDiff.valtype(S) <: ForwardDiff.Dual
        p_z, u_z, _, crt = _eval_eos_cr_thermo(ρz, Tz, fl.cfg; Y_nuc = Yz, x_chem = x_vec, E_g = Ez_cr, dr = dr_z,
                                               N_col_H = N_col_Hz, N_col_He1 = N_col_He1z, N_col_He2 = N_col_He2z,
                                               straight_through = true)
        rhs = primordial_rhs(ρz, Tz, xHp, xH2, xHep, xHepp, Ez_cr, b_z, pt_rhs;
                             X = Xz, Y = Yhez, d_over_h = dohz, hi = hi_z,
                             xDp, xHD, include_D = fl.inc_D,
                             N_H2_col = N_H2_z, dr = dr_z,
                             N_col_H = N_col_Hz, N_col_He1 = N_col_He1z, N_col_He2 = N_col_He2z,
                             cr_trip = crt, straight_through = true)
    else
        p_z, u_z, _, cr_out = _eval_eos_cr(ρz, Tz, fl.cfg; Y_nuc = Yz, x_chem = x_vec, E_g = Ez_cr, dr = dr_z,
                                           N_col_H = N_col_Hz, N_col_He1 = N_col_He1z, N_col_He2 = N_col_He2z,
                                           straight_through = true)
        rhs = primordial_rhs(ρz, Tz, xHp, xH2, xHep, xHepp, Ez_cr, b_z, pt_rhs;
                             X = Xz, Y = Yhez, d_over_h = dohz, hi = hi_z,
                             xDp, xHD, include_D = fl.inc_D,
                             N_H2_col = N_H2_z, dr = dr_z,
                             N_col_H = N_col_Hz, N_col_He1 = N_col_He1z, N_col_He2 = N_col_He2z,
                             cr_trip = cr_out, straight_through = true)
    end
    @inbounds begin
        out[1] = p_z; out[2] = u_z
        out[3] = (fm & 1) != 0 ? (-rhs.dx_Hp - rhs.dx_H2) : rhs.dx_Hp
        out[4] = rhs.dx_H2
        out[5] = rhs.dx_Hep
        out[6] = (fm & 2) != 0 ? (-rhs.dx_Hep - rhs.dx_Hepp) : rhs.dx_Hepp
        if fl.inc_D
            out[7] = (fm & 4) != 0 ? (-rhs.dx_Dp - rhs.dx_HD) : rhs.dx_Dp
            out[8] = rhs.dx_HD
        end
    end
    return out
end

const _EMPTY_F64_VEC = Float64[]
const _HESS_INPUTS_FROZEN = [Int[1:(n - 5); n] for n in 6:32]
const _HESS_INPUTS_ALL    = [collect(1:n) for n in 6:32]
@inline _get_hess_inputs(n_in::Int, freeze_nonlocal::Bool) =
    (6 <= n_in <= 32) ? (freeze_nonlocal ? @inbounds(_HESS_INPUTS_FROZEN[n_in - 5]) : @inbounds(_HESS_INPUTS_ALL[n_in - 5])) :
                        (freeze_nonlocal ? [1:(n_in - 5); n_in] : collect(1:n_in))

"""
Local input tuple `[ρ, T, x_1..x_ns, E_1..E_ng_eff, N_H2_col, N_out_H, N_out_He1, N_out_He2, dr]` of the
zone's linear-response map, the map itself (`_LRespLocal`) and its frozen extra inputs (Float64 `Y_nuc`,
part of the memoization key).
"""
function _lresp_setup(rho::T, Tgas::T, x_col::AbstractVector{T}, E_col::AbstractVector{T},
                      N_H2_k::T, N_out_H_k::T, N_out_He1_k::T, N_out_He2_k::T,
                      dr_k::T, cfg::TitanConfig, ng::Int, ns::Int, lrad::Bool,
                      Y_nuc::Union{Nothing,AbstractVector}) where {T<:Real}
    inc_D = cfg.microphysics.include_deuterium && ns >= 6
    fm = _lresp_flip_mask(x_col, ns, inc_D)
    ng_eff = max(ng, 1)
    edges  = cfg.radiation.edges_ev
    pt     = get_photo_table(ng_eff, edges)
    n_in = 2 + ns + ng_eff + 5
    zT   = zero(T)
    ins  = _get_ins_buf(T, n_in)
    @inbounds begin
        ins[1] = rho
        ins[2] = Tgas
        for s in 1:ns
            ins[2 + s] = x_col[s]
        end
        if (fm & 1) != 0
            ins[3] = _lr_compl(one(T) - x_col[1] - x_col[2])
        end
        if (fm & 2) != 0
            ins[6] = _lr_compl(one(T) - x_col[3] - x_col[4])
        end
        if (fm & 4) != 0
            ins[7] = _lr_compl(one(T) - x_col[5] - x_col[6])
        end
        for g in 1:ng_eff
            ins[2 + ns + g] = lrad ? E_col[g] : zT
        end
        ins[n_in - 4] = N_H2_k
        ins[n_in - 3] = N_out_H_k
        ins[n_in - 2] = N_out_He1_k
        ins[n_in - 1] = N_out_He2_k
        ins[n_in]     = dr_k
    end
    Yfro = if Y_nuc === nothing || isempty(Y_nuc)
        nothing
    elseif Y_nuc isa Vector{Float64}
        Y_nuc
    else
        eb = _get_ex_buf()
        resize!(eb, length(Y_nuc))
        @inbounds for i in eachindex(Y_nuc)
            eb[i] = Float64(pval(Y_nuc[i]))
        end
        eb
    end
    ex_key = if fm == 0
        Yfro === nothing ? _EMPTY_F64_VEC : Yfro
    else
        ek = _get_exkey_buf()
        if Yfro !== nothing
            append!(ek, Yfro)
        end
        push!(ek, -Float64(fm))
        ek
    end
    X, Y, d_over_h, _ = _chem_comp_from_nuc(Float64, Float64(pval(rho)), cfg, Yfro)
    CRT = ng <= CR_SUMMARY_MAXG ? CRTripletSummary{Float64} : CRTripletResult{Float64}
    f_local = _LRespLocal(cfg, X, Y, d_over_h, inc_D, lrad, ng_eff, ns, n_in, fm, edges, pt, Yfro,
                          Ref{Union{Nothing,CRT}}(nothing))
    return f_local, ins, ex_key
end

"""
Non-LTE coupled species linear-response zone thermodynamics `(Γ₁(ω), δ(ω), c_P(ω), P_tot, c_s)`
for `:primordial_coupled` mode via the exact nested-AD Dual lift of the Float64 response (`LinearResponse.lresp_eval_lifted`),
calling the EXACT SAME `_eval_eos_cr` (with unified CR atom) as the value path. `entry` is the zone's
exact memo of the Float64 base pass (value, response Jacobian, CR triplet, response Hessian).
"""
function _zone_conv_thermo_lresp_core(rho::T, Tgas::T, x_col::AbstractVector{T}, E_col::AbstractVector{T},
                                      N_H2_k::T, N_out_H_k::T, N_out_He1_k::T, N_out_He2_k::T,
                                      r_lo::T, r_hi::T, m_c::T, w_c::T,
                                      cfg::TitanConfig, ng::Int, ns::Int, sph::Bool, lrad::Bool,
                                      ext_halo::Union{Nothing,ExternalHalo};
                                      Y_nuc::Union{Nothing,AbstractVector} = nothing,
                                      entry::Union{Nothing,LRespEntry} = nothing,
                                      freeze_nonlocal::Bool = false,
                                      lresp_mode::Int = 0,
                                      rad_wt::T = (lrad ? one(T) : zero(T))) where {T<:Real}
    dr_k   = r_hi - r_lo
    f_local, ins, ex = _lresp_setup(rho, Tgas, x_col, E_col, N_H2_k, N_out_H_k, N_out_He1_k, N_out_He2_k,
                                    dr_k, cfg, ng, ns, lrad, Y_nuc)
    # Inputs n_in-4:n_in-1 are the column densities (N_H2, N_out_{H,He1,He2}); with `freeze_nonlocal` they are Float64 constants
    # of the Newton unknowns (see `_accum_h2_col!`, `accum_lyman_cols!`), so the response Hessian has no column for them.
    n_in   = length(ins)
    d_lr = if T <: ForwardDiff.Dual && Y_nuc !== nothing && length(Y_nuc) == NNUC_NS && !_const_in(Y_nuc)
        m_resp = 2 + ns
        v_base = Float64[pval(ins[l]) for l in 1:n_in]
        y_val, J_resp, _ = lresp_base!(entry, f_local, v_base, m_resp, ex, cfg)
        X_T, Y_T, doh_T, _ = _chem_comp_from_nuc(T, rho, cfg, Y_nuc)
        xDp_k = f_local.inc_D ? x_col[5] : zero(T)
        xHD_k = f_local.inc_D ? x_col[6] : zero(T)
        sp_T = species_densities(rho, X_T, Y_T, x_col[1], x_col[2], x_col[3], x_col[4];
                                 xDp = xDp_k, xHD = xHD_k, include_D = f_local.inc_D, d_over_h = doh_T, straight_through = true)
        NcH_T   = N_out_H_k   + sp_T.nH   * dr_k
        NcHe1_T = N_out_He1_k + sp_T.nHe  * dr_k
        NcHe2_T = N_out_He2_k + sp_T.nHep * dr_k
        p_raw, u_raw, _, _ = _eval_eos_cr(rho, Tgas, cfg; Y_nuc = Y_nuc, x_chem = x_col,
                                          E_g = lrad ? E_col : T[], dr = dr_k,
                                          N_col_H = NcH_T, N_col_He1 = NcHe1_T, N_col_He2 = NcHe2_T,
                                          straight_through = true, need_opac = false)
        p_D = T(y_val[1], ForwardDiff.partials(p_raw))
        u_D = T(y_val[2], ForwardDiff.partials(u_raw))
        zero_p = zero(ForwardDiff.partials(rho))
        if lresp_mode == 1
            dp_D1 = T[T(J_resp[1, j], zero_p) for j in 1:m_resp]
            du_D1 = T[T(J_resp[2, j], zero_p) for j in 1:m_resp]
            dS_D1 = Matrix{T}(undef, ns, m_resp)
            @inbounds for a in 1:ns, j in 1:m_resp
                dS_D1[a, j] = T(J_resp[2 + a, j], zero_p)
            end
            (; ρ = rho, T = Tgas, p = p_D, u = u_D, dp = dp_D1, du = du_D1, dS = dS_D1)
        else
            C_p = ForwardDiff.npartials(T)
            n_ext = n_in + NNUC_NS
            ins_ext = Vector{T}(undef, n_ext)
            @inbounds for l in 1:n_in; ins_ext[l] = ins[l]; end
            @inbounds for i in 1:NNUC_NS; ins_ext[n_in + i] = convert(T, Y_nuc[i]); end
            act = Int[]
            @inbounds for c in 1:C_p
                for l in 1:n_ext
                    if ForwardDiff.partials(ins_ext[l])[c] != 0.0
                        push!(act, c); break
                    end
                end
            end
            if isempty(act)
                dp_D0 = T[T(J_resp[1, j], zero_p) for j in 1:m_resp]
                du_D0 = T[T(J_resp[2, j], zero_p) for j in 1:m_resp]
                dS_D0 = Matrix{T}(undef, ns, m_resp)
                @inbounds for a in 1:ns, j in 1:m_resp
                    dS_D0[a, j] = T(J_resp[2 + a, j], zero_p)
                end
                (; ρ = rho, T = Tgas, p = p_D, u = u_D, dp = dp_D0, du = du_D0, dS = dS_D0)
            else
                v_ext = Float64[pval(ins_ext[l]) for l in 1:n_ext]
                Dir = Matrix{Float64}(undef, n_ext, length(act))
                @inbounds for (k_a, c) in enumerate(act), l in 1:n_ext
                    Dir[l, k_a] = ForwardDiff.partials(ins_ext[l])[c]
                end
                f_dyn = _LRespLocalDynY(cfg, f_local.inc_D, lrad, f_local.ng_eff, ns, n_in, f_local.flip_mask, f_local.edges, f_local.pt)
                dJ_act = lresp_dJ(f_dyn, v_ext, m_resp, Dir; ny = m_resp)
                dJ_full = zeros(Float64, m_resp, m_resp, C_p)
                @inbounds for (k_a, c) in enumerate(act), j in 1:m_resp, i in 1:m_resp
                    dJ_full[i, j, c] = dJ_act[i, j, k_a]
                end
                lift_d(i, j) = T(J_resp[i, j], ForwardDiff.Partials(ntuple(c -> @inbounds(dJ_full[i, j, c]), Val(C_p))))
                dp_D2 = T[lift_d(1, j) for j in 1:m_resp]
                du_D2 = T[lift_d(2, j) for j in 1:m_resp]
                dS_D2 = Matrix{T}(undef, ns, m_resp)
                @inbounds for a in 1:ns, j in 1:m_resp
                    dS_D2[a, j] = lift_d(2 + a, j)
                end
                (; ρ = rho, T = Tgas, p = p_D, u = u_D, dp = dp_D2, du = du_D2, dS = dS_D2)
            end
        end
    else
        hess_inputs = _get_hess_inputs(n_in, freeze_nonlocal)
        lresp_eval_lifted(f_local, ins, ns; entry, ex, owner = cfg, hess_inputs,
                          first_order_only = (lresp_mode == 1),
                          directional_only = (lresp_mode == 2))
    end
    th_fr  = lresp_frozen(d_lr; include_rad = lrad, rad_wt)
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

    th = lresp(d_lr, ω_k; include_rad = lrad, rad_wt)
    # Smooth C∞ thermodynamic-stability floor on parcel adiabatic index Γ₁ > 0.8 (well below H₂-dissociation and
    # pair-instability Γ₁ ≈ 1.15–1.33, < 5e-9 perturbation for Γ₁ ≥ 4/3): eliminates non-causal Γ₁ ≤ 0 / Γ₁_face = 0
    # buoyancy poles and c_s = 0 kinks on transient out-of-equilibrium shock/ionization trial iterates.
    dg1 = th.gam1 - 0.8
    gam1_pos = 0.8 + 0.5 * (dg1 + sqrt(dg1 * dg1 + 1.0e-8))
    cs = _sqrt_nn(gam1_pos * th.P / rho)
    return (gam1_pos, th.del, th.cp, th.P, cs)
end

function _zone_conv_thermo_lresp_sub(::Type{T}, ::Val{K}, mask::UInt64,
                                     rho::T, Tgas::T, x_col::AbstractVector{T}, E_col::AbstractVector{T},
                                     N_H2_k::T, N_out_H_k::T, N_out_He1_k::T, N_out_He2_k::T,
                                     r_lo::T, r_hi::T, m_c::T, w_c::T, rad_wt::T,
                                     cfg::TitanConfig, ng::Int, ns::Int, sph::Bool, lrad::Bool,
                                     ext_halo::Union{Nothing,ExternalHalo},
                                     Y_nuc, entry, freeze_nonlocal::Bool,
                                     lresp_mode::Int = 0) where {Tag,C,T<:ForwardDiff.Dual{Tag,Float64,C},K}
    Dsub = ForwardDiff.Dual{Tag,Float64,K}
    lanes, inv_map = _build_lane_maps(mask, Val(C), Val(K))
    x_s = Dsub[_proj_dual(Dsub, z, lanes) for z in x_col]
    E_s = lrad ? Dsub[_proj_dual(Dsub, z, lanes) for z in E_col] : Vector{Dsub}(undef, 0)
    Y_s = (Y_nuc === nothing || isempty(Y_nuc)) ? Y_nuc : _proj_any(Dsub, Y_nuc, lanes)
    g1s, dls, cps, Ps, css = _zone_conv_thermo_lresp_core(
        _proj_dual(Dsub, rho, lanes), _proj_dual(Dsub, Tgas, lanes), x_s, E_s,
        _proj_dual(Dsub, N_H2_k, lanes), _proj_dual(Dsub, N_out_H_k, lanes),
        _proj_dual(Dsub, N_out_He1_k, lanes), _proj_dual(Dsub, N_out_He2_k, lanes),
        _proj_dual(Dsub, r_lo, lanes), _proj_dual(Dsub, r_hi, lanes),
        _proj_dual(Dsub, m_c, lanes), _proj_dual(Dsub, w_c, lanes),
        cfg, ng, ns, sph, lrad, ext_halo; Y_nuc = Y_s, entry, freeze_nonlocal, lresp_mode,
        rad_wt = _proj_dual(Dsub, rad_wt, lanes)
    )
    return (_scat_dual(T, g1s, inv_map), _scat_dual(T, dls, inv_map), _scat_dual(T, cps, inv_map),
            _scat_dual(T, Ps, inv_map), _scat_dual(T, css, inv_map))
end

function _zone_conv_thermo_lresp(rho::T, Tgas::T, x_col::AbstractVector{T}, E_col::AbstractVector{T},
                                 N_H2_k::T, N_out_H_k::T, N_out_He1_k::T, N_out_He2_k::T,
                                 r_lo::T, r_hi::T, m_c::T, w_c::T,
                                 cfg::TitanConfig, ng::Int, ns::Int, sph::Bool, lrad::Bool,
                                 ext_halo::Union{Nothing,ExternalHalo};
                                 Y_nuc::Union{Nothing,AbstractVector} = nothing,
                                 entry::Union{Nothing,LRespEntry} = nothing,
                                 freeze_nonlocal::Bool = false,
                                 lresp_mode::Int = 0,
                                 rad_wt::T = (lrad ? one(T) : zero(T))) where {T<:Real}
    if (T <: ForwardDiff.Dual) && (ForwardDiff.valtype(T) === Float64) && (20 < ForwardDiff.npartials(T) <= 64)
        mask = _lane_mask(rho) | _lane_mask(Tgas) | _lane_mask(x_col) |
               (lrad ? (_lane_mask(E_col) | _lane_mask(rad_wt)) : UInt64(0)) |
               _lane_mask(N_H2_k) | _lane_mask(N_out_H_k) | _lane_mask(N_out_He1_k) | _lane_mask(N_out_He2_k) |
               _lane_mask(r_lo) | _lane_mask(r_hi) | _lane_mask(m_c) | _lane_mask(w_c) |
               _lane_mask(Y_nuc)
        n_act = count_ones(mask)
        if n_act == 0
            ckey = _get_key_buf()
            _key_push!(ckey, rho); _key_push!(ckey, Tgas); _key_push!(ckey, N_H2_k)
            _key_push!(ckey, N_out_H_k); _key_push!(ckey, N_out_He1_k); _key_push!(ckey, N_out_He2_k)
            _key_push!(ckey, r_lo); _key_push!(ckey, r_hi); _key_push!(ckey, m_c); _key_push!(ckey, w_c)
            _key_push!(ckey, x_col)
            if lrad
                _key_push!(ckey, E_col)
                _key_push!(ckey, rad_wt)
            end
            _key_push!(ckey, Y_nuc)
            if entry !== nothing && entry.conv_owner === cfg && entry.conv_key == ckey
                g1f, dlf, cpf, Pf, csf = entry.conv_val
            else
                ckey_saved = entry === nothing ? ckey : copy(ckey)
                xf = Float64[pval(z) for z in x_col]
                Ef = lrad ? Float64[pval(z) for z in E_col] : Float64[]
                Yf = (Y_nuc === nothing || isempty(Y_nuc)) ? nothing : Float64[pval(z) for z in Y_nuc]
                g1f, dlf, cpf, Pf, csf = _zone_conv_thermo_lresp_core(
                    Float64(pval(rho)), Float64(pval(Tgas)), xf, Ef,
                    Float64(pval(N_H2_k)), Float64(pval(N_out_H_k)), Float64(pval(N_out_He1_k)), Float64(pval(N_out_He2_k)),
                    Float64(pval(r_lo)), Float64(pval(r_hi)), Float64(pval(m_c)), Float64(pval(w_c)),
                    cfg, ng, ns, sph, lrad, ext_halo; Y_nuc = Yf, entry, rad_wt = Float64(pval(rad_wt))
                )
                if entry !== nothing && isfinite(g1f) && isfinite(dlf) && isfinite(cpf) && isfinite(Pf) && isfinite(csf)
                    entry.conv_key = ckey_saved; entry.conv_owner = cfg; entry.conv_val = (g1f, dlf, cpf, Pf, csf)
                end
            end
            if isfinite(g1f) && isfinite(dlf) && isfinite(cpf) && isfinite(Pf) && isfinite(csf)
                return (convert(T, g1f), convert(T, dlf), convert(T, cpf), convert(T, Pf), convert(T, csf))
            end
            nd = _nan_dual(T)
            return (nd, nd, nd, nd, nd)
        elseif n_act <= 3
            return _zone_conv_thermo_lresp_sub(T, Val(3), mask, rho, Tgas, x_col, E_col,
                                               N_H2_k, N_out_H_k, N_out_He1_k, N_out_He2_k,
                                               r_lo, r_hi, m_c, w_c, rad_wt, cfg, ng, ns, sph, lrad, ext_halo, Y_nuc, entry, freeze_nonlocal, lresp_mode)
        elseif n_act <= 20
            return _zone_conv_thermo_lresp_sub(T, Val(20), mask, rho, Tgas, x_col, E_col,
                                               N_H2_k, N_out_H_k, N_out_He1_k, N_out_He2_k,
                                               r_lo, r_hi, m_c, w_c, rad_wt, cfg, ng, ns, sph, lrad, ext_halo, Y_nuc, entry, freeze_nonlocal, lresp_mode)
        else
            rem_mask = mask
            sub1 = _peel_submask(rem_mask, 20)
            rem_mask ⊻= sub1
            g1a, dla, cpa, Pa, csa = _zone_conv_thermo_lresp_sub(T, Val(20), sub1, rho, Tgas, x_col, E_col,
                                                                 N_H2_k, N_out_H_k, N_out_He1_k, N_out_He2_k,
                                                                 r_lo, r_hi, m_c, w_c, rad_wt, cfg, ng, ns, sph, lrad, ext_halo, Y_nuc, entry, freeze_nonlocal, lresp_mode)
            while rem_mask != UInt64(0)
                sub = _peel_submask(rem_mask, 20)
                rem_mask ⊻= sub
                g1b, dlb, cpb, Pb, csb = _zone_conv_thermo_lresp_sub(T, Val(20), sub, rho, Tgas, x_col, E_col,
                                                                     N_H2_k, N_out_H_k, N_out_He1_k, N_out_He2_k,
                                                                     r_lo, r_hi, m_c, w_c, rad_wt, cfg, ng, ns, sph, lrad, ext_halo, Y_nuc, entry, freeze_nonlocal, lresp_mode)
                g1a = _merge_dual_sub(g1a, g1b, sub)
                dla = _merge_dual_sub(dla, dlb, sub)
                cpa = _merge_dual_sub(cpa, cpb, sub)
                Pa  = _merge_dual_sub(Pa,  Pb,  sub)
                csa = _merge_dual_sub(csa, csb, sub)
            end
            return (g1a, dla, cpa, Pa, csa)
        end
    end
    return _zone_conv_thermo_lresp_core(rho, Tgas, x_col, E_col, N_H2_k, N_out_H_k, N_out_He1_k, N_out_He2_k,
                                        r_lo, r_hi, m_c, w_c, cfg, ng, ns, sph, lrad, ext_halo; Y_nuc, entry, freeze_nonlocal, lresp_mode, rad_wt)
end

# ---- Active-lane Dual compression helpers (100% IEEE-754 bit-identical on 1st-order Dual{Tag,Float64,C}) ----
# Uses a register UInt64 bitmask (C <= 64) + compile-time unrolled tuple recursion (zero heap allocations).
@inline function _lane_mask(x::ForwardDiff.Dual{Tag,Float64,C})::UInt64 where {Tag,C}
    p = ForwardDiff.partials(x)
    m = UInt64(0)
    @inbounds for c in 1:C
        pc = p[c]
        (pc != 0.0 || !isfinite(pc)) && (m |= (UInt64(1) << (c - 1)))
    end
    return m
end
@inline _lane_mask(::Real)::UInt64 = UInt64(0)
@inline _lane_mask(::Nothing)::UInt64 = UInt64(0)
@inline function _lane_mask(v::AbstractArray)::UInt64
    m = UInt64(0)
    @inbounds for z in v
        m |= _lane_mask(z)
    end
    return m
end
@inline function _lane_mask(cr::CRTripletSummary)::UInt64
    m = UInt64(0)
    @inbounds for i in 1:CR_TRIPLET_SUM_LEN
        m |= _lane_mask(cr.buf[i])
    end
    return m
end
@inline function _lane_mask(a::CRAtomResult)::UInt64
    return _lane_mask(a.n_lev) | _lane_mask(a.n_tail) |
           _lane_mask(a.S_CR) | _lane_mask(a.α_CR_ne) |
           _lane_mask(a.S_eff) | _lane_mask(a.α_eff_ne) |
           _lane_mask(a.net_ion) | _lane_mask(a.Γ_1) |
           _lane_mask(a.α_tot) | _lane_mask(a.α_B) |
           _lane_mask(a.Λ_bb_g) | _lane_mask(a.Λ_bb_tot) | _lane_mask(a.Λ_rec) |
           _lane_mask(a.α_bf_net_g) | _lane_mask(a.α_E_sp_g) |
           _lane_mask(a.E_exc) | _lane_mask(a.P_ub) |
           _lane_mask(a.S1) | _lane_mask(a.Sp)
end
@inline _lane_mask(cr::CRTripletResult)::UInt64 = _lane_mask(cr.H) | _lane_mask(cr.He1) | _lane_mask(cr.He2)
@inline _lane_mask(nt::NamedTuple)::UInt64 = _lane_mask_tup(values(nt)...)
@inline _lane_mask(t::Tuple)::UInt64 = _lane_mask_tup(t...)
@inline _lane_mask(::Any)::UInt64 = UInt64(0)
@inline _lane_mask_tup()::UInt64 = UInt64(0)
@inline _lane_mask_tup(z, rest...)::UInt64 = _lane_mask(z) | _lane_mask_tup(rest...)

@inline function _proj_dual(::Type{ForwardDiff.Dual{Tag,Float64,K}},
                            x::ForwardDiff.Dual{Tag,Float64,C},
                            lanes::NTuple{K,Int}) where {Tag,C,K}
    p = ForwardDiff.partials(x)
    return ForwardDiff.Dual{Tag,Float64,K}(
        ForwardDiff.value(x),
        ForwardDiff.Partials{K,Float64}(ntuple(i -> (l = @inbounds(lanes[i]); l == 0 ? 0.0 : @inbounds(p[l])), Val(K)))
    )
end
@inline _proj_dual(::Type{Dsub}, x::AbstractFloat, ::NTuple{K,Int}) where {Dsub,K} = convert(Dsub, x)
@inline _proj_dual(::Type{Dsub}, ::Nothing, ::NTuple{K,Int}) where {Dsub,K} = nothing
@inline _proj_any(::Type{Dsub}, x::ForwardDiff.Dual, lanes::NTuple{K,Int}) where {Dsub,K} = _proj_dual(Dsub, x, lanes)
@inline _proj_any(::Type{Dsub}, x::AbstractFloat, ::NTuple{K,Int}) where {Dsub,K} = convert(Dsub, x)
@inline _proj_any(::Type{Dsub}, x::Number, ::NTuple{K,Int}) where {Dsub,K} = x
@inline _proj_any(::Type{Dsub}, ::Nothing, ::NTuple{K,Int}) where {Dsub,K} = nothing
@inline _proj_any(::Type{Dsub}, v::AbstractArray{<:Real}, lanes::NTuple{K,Int}) where {Dsub,K} =
    Dsub[_proj_any(Dsub, z, lanes) for z in v]
@inline function _proj_any(::Type{Dsub}, cr::CRTripletSummary, lanes::NTuple{K,Int}) where {Dsub,K}
    buf = _alloc_cr_sum_buf(Dsub)
    @inbounds for i in 1:CR_TRIPLET_SUM_LEN
        buf[i] = _proj_dual(Dsub, cr.buf[i], lanes)
    end
    return CRTripletSummary{Dsub}(cr.ng, buf)
end
function _proj_any(::Type{Dsub}, a::CRAtomResult, lanes::NTuple{K,Int}) where {Dsub,K}
    return CRAtomResult{Dsub}(
        Dsub[_proj_dual(Dsub, z, lanes) for z in a.n_lev], _proj_dual(Dsub, a.n_tail, lanes),
        _proj_dual(Dsub, a.S_CR, lanes), _proj_dual(Dsub, a.α_CR_ne, lanes),
        _proj_dual(Dsub, a.S_eff, lanes), _proj_dual(Dsub, a.α_eff_ne, lanes),
        _proj_dual(Dsub, a.net_ion, lanes), _proj_dual(Dsub, a.Γ_1, lanes),
        _proj_dual(Dsub, a.α_tot, lanes), _proj_dual(Dsub, a.α_B, lanes),
        Dsub[_proj_dual(Dsub, z, lanes) for z in a.Λ_bb_g], _proj_dual(Dsub, a.Λ_bb_tot, lanes), _proj_dual(Dsub, a.Λ_rec, lanes),
        Dsub[_proj_dual(Dsub, z, lanes) for z in a.α_bf_net_g], Dsub[_proj_dual(Dsub, z, lanes) for z in a.α_E_sp_g],
        _proj_dual(Dsub, a.E_exc, lanes), _proj_dual(Dsub, a.P_ub, lanes),
        _proj_dual(Dsub, a.S1, lanes), _proj_dual(Dsub, a.Sp, lanes),
    )
end
_proj_any(::Type{Dsub}, cr::CRTripletResult, lanes::NTuple{K,Int}) where {Dsub,K} =
    CRTripletResult{Dsub}(_proj_any(Dsub, cr.H, lanes), _proj_any(Dsub, cr.He1, lanes), _proj_any(Dsub, cr.He2, lanes), cr.models)
@inline _proj_any(::Type{Dsub}, nt::NamedTuple{Names}, lanes::NTuple{K,Int}) where {Dsub,Names,K} =
    NamedTuple{Names}(_proj_tup(Dsub, lanes, values(nt)...))
@inline _proj_any(::Type{Dsub}, t::Tuple, lanes::NTuple{K,Int}) where {Dsub,K} =
    _proj_tup(Dsub, lanes, t...)
@inline _proj_any(::Type{Dsub}, x, ::NTuple{K,Int}) where {Dsub,K} = x
@inline _proj_tup(::Type{Dsub}, ::NTuple{K,Int}) where {Dsub,K} = ()
@inline _proj_tup(::Type{Dsub}, lanes::NTuple{K,Int}, z, rest...) where {Dsub,K} =
    (_proj_any(Dsub, z, lanes), _proj_tup(Dsub, lanes, rest...)...)

@inline function _scat_dual(::Type{ForwardDiff.Dual{Tag,Float64,C}},
                            y::ForwardDiff.Dual{Tag,Float64,K},
                            inv_map::NTuple{C,Int}) where {Tag,C,K}
    val = ForwardDiff.value(y)
    py  = ForwardDiff.partials(y)
    z0  = isfinite(val) ? 0.0 : NaN
    return ForwardDiff.Dual{Tag,Float64,C}(
        val,
        ForwardDiff.Partials{C,Float64}(ntuple(c -> (idx = @inbounds(inv_map[c]); idx == 0 ? z0 : @inbounds(py[idx])), Val(C)))
    )
end
@inline _scat_any(::Type{T}, y::ForwardDiff.Dual, inv_map::NTuple{C,Int}) where {T,C} = _scat_dual(T, y, inv_map)
@inline _scat_any(::Type{T}, y::Number, ::NTuple{C,Int}) where {T,C} = y
@inline _scat_any(::Type{T}, ::Nothing, ::NTuple{C,Int}) where {T,C} = nothing
@inline _scat_any(::Type{T}, v::AbstractArray{<:Real}, inv_map::NTuple{C,Int}) where {T,C} =
    T[_scat_any(T, z, inv_map) for z in v]
@inline function _scat_any(::Type{T}, cr::CRTripletSummary, inv_map::NTuple{C,Int}) where {T,C}
    buf = _alloc_cr_sum_buf(T)
    @inbounds for i in 1:CR_TRIPLET_SUM_LEN
        buf[i] = _scat_dual(T, cr.buf[i], inv_map)
    end
    return CRTripletSummary{T}(cr.ng, buf)
end
function _scat_any(::Type{T}, a::CRAtomResult, inv_map::NTuple{C,Int}) where {T,C}
    return CRAtomResult{T}(
        T[_scat_dual(T, z, inv_map) for z in a.n_lev], _scat_dual(T, a.n_tail, inv_map),
        _scat_dual(T, a.S_CR, inv_map), _scat_dual(T, a.α_CR_ne, inv_map),
        _scat_dual(T, a.S_eff, inv_map), _scat_dual(T, a.α_eff_ne, inv_map),
        _scat_dual(T, a.net_ion, inv_map), _scat_dual(T, a.Γ_1, inv_map),
        _scat_dual(T, a.α_tot, inv_map), _scat_dual(T, a.α_B, inv_map),
        T[_scat_dual(T, z, inv_map) for z in a.Λ_bb_g], _scat_dual(T, a.Λ_bb_tot, inv_map), _scat_dual(T, a.Λ_rec, inv_map),
        T[_scat_dual(T, z, inv_map) for z in a.α_bf_net_g], T[_scat_dual(T, z, inv_map) for z in a.α_E_sp_g],
        _scat_dual(T, a.E_exc, inv_map), _scat_dual(T, a.P_ub, inv_map),
        _scat_dual(T, a.S1, inv_map), _scat_dual(T, a.Sp, inv_map),
    )
end
_scat_any(::Type{T}, cr::CRTripletResult, inv_map::NTuple{C,Int}) where {T,C} =
    CRTripletResult{T}(_scat_any(T, cr.H, inv_map), _scat_any(T, cr.He1, inv_map), _scat_any(T, cr.He2, inv_map), cr.models)
@inline _scat_any(::Type{T}, nt::NamedTuple{Names}, inv_map::NTuple{C,Int}) where {T,Names,C} =
    NamedTuple{Names}(_scat_tup(T, inv_map, values(nt)...))
@inline _scat_any(::Type{T}, t::Tuple, inv_map::NTuple{C,Int}) where {T,C} =
    _scat_tup(T, inv_map, t...)
@inline _scat_any(::Type{T}, y, ::NTuple{C,Int}) where {T,C} = y
@inline _scat_tup(::Type{T}, ::NTuple{C,Int}) where {T,C} = ()
@inline _scat_tup(::Type{T}, inv_map::NTuple{C,Int}, y, rest...) where {T,C} =
    (_scat_any(T, y, inv_map), _scat_tup(T, inv_map, rest...)...)

@inline _fin_dual(x::ForwardDiff.Dual) = isfinite(ForwardDiff.value(x)) && all(isfinite, ForwardDiff.partials(x).values)
@inline _fin_dual(x::Real) = isfinite(x)
@inline _fin_dual(::Nothing) = true
@inline _fin_any(x::Real) = _fin_dual(x)
@inline _fin_any(::Nothing) = true
@inline _fin_any(v::AbstractArray) = all(_fin_any, v)
@inline _fin_any(cr::CRTripletSummary) = all(_fin_dual, cr.buf)
@inline function _fin_any(a::CRAtomResult)
    return _fin_any(a.n_lev) && _fin_dual(a.n_tail) &&
           _fin_dual(a.S_CR) && _fin_dual(a.α_CR_ne) &&
           _fin_dual(a.S_eff) && _fin_dual(a.α_eff_ne) &&
           _fin_dual(a.net_ion) && _fin_dual(a.Γ_1) &&
           _fin_dual(a.α_tot) && _fin_dual(a.α_B) &&
           _fin_any(a.Λ_bb_g) && _fin_dual(a.Λ_bb_tot) && _fin_dual(a.Λ_rec) &&
           _fin_any(a.α_bf_net_g) && _fin_any(a.α_E_sp_g) &&
           _fin_dual(a.E_exc) && _fin_dual(a.P_ub) &&
           _fin_dual(a.S1) && _fin_dual(a.Sp)
end
@inline _fin_any(cr::CRTripletResult) = _fin_any(cr.H) && _fin_any(cr.He1) && _fin_any(cr.He2)
@inline _fin_any(nt::NamedTuple) = _fin_tup(values(nt)...)
@inline _fin_any(t::Tuple) = _fin_tup(t...)
@inline _fin_any(::Any) = true
@inline _fin_tup() = true
@inline _fin_tup(z, rest...) = _fin_any(z) && _fin_tup(rest...)

@inline function _build_lane_maps(mask::UInt64, ::Val{C}, ::Val{K}) where {C,K}
    lanes = ntuple(Val(K)) do i
        cnt = 0
        for c in 1:C
            if ((mask >> (c - 1)) & UInt64(1)) != 0
                cnt += 1
                cnt == i && return c
            end
        end
        return 0
    end
    inv_map = ntuple(Val(C)) do c
        ((mask >> (c - 1)) & UInt64(1)) == 0 && return 0
        low_mask = c == 64 ? ~UInt64(0) : ((UInt64(1) << c) - UInt64(1))
        return count_ones(mask & low_mask)
    end
    return lanes, inv_map
end

@inline _nan_dual(::Type{ForwardDiff.Dual{Tag,Float64,C}}) where {Tag,C} =
    ForwardDiff.Dual{Tag,Float64,C}(NaN, ForwardDiff.Partials{C,Float64}(ntuple(_ -> NaN, Val(C))))

@inline function _peel_submask(mask::UInt64, kmax::Int)::UInt64
    sub = UInt64(0)
    rem = mask
    for _ in 1:kmax
        rem == UInt64(0) && break
        lsb = rem & (UInt64(0) - rem)
        sub |= lsb
        rem ⊻= lsb
    end
    return sub
end

@inline function _merge_dual_sub(acc::ForwardDiff.Dual{Tag,Float64,C},
                                 cur::ForwardDiff.Dual{Tag,Float64,C},
                                 submask::UInt64) where {Tag,C}
    pa = ForwardDiff.partials(acc)
    pc = ForwardDiff.partials(cur)
    return ForwardDiff.Dual{Tag,Float64,C}(
        ForwardDiff.value(acc),
        ForwardDiff.Partials{C,Float64}(ntuple(c -> (((submask >> (c - 1)) & UInt64(1)) != 0 ? @inbounds(pc[c]) : @inbounds(pa[c])), Val(C)))
    )
end
@inline _merge_any_sub(acc::ForwardDiff.Dual, cur::ForwardDiff.Dual, submask::UInt64) = _merge_dual_sub(acc, cur, submask)
@inline _merge_any_sub(::Nothing, ::Nothing, ::UInt64) = nothing
@inline _merge_any_sub(acc::Number, ::Number, ::UInt64) = acc
@inline _merge_any_sub(acc::Vector{T}, cur::Vector{T}, submask::UInt64) where {T<:ForwardDiff.Dual} =
    T[_merge_dual_sub(acc[i], cur[i], submask) for i in eachindex(acc)]
@inline function _merge_any_sub(a::CRTripletSummary{T}, b::CRTripletSummary{T}, submask::UInt64) where {T<:ForwardDiff.Dual}
    @inbounds for i in 1:CR_TRIPLET_SUM_LEN
        a.buf[i] = _merge_dual_sub(a.buf[i], b.buf[i], submask)
    end
    return a
end
function _merge_any_sub(a::CRAtomResult{T}, b::CRAtomResult{T}, submask::UInt64) where {T<:ForwardDiff.Dual}
    return CRAtomResult{T}(
        _merge_any_sub(a.n_lev, b.n_lev, submask), _merge_dual_sub(a.n_tail, b.n_tail, submask),
        _merge_dual_sub(a.S_CR, b.S_CR, submask), _merge_dual_sub(a.α_CR_ne, b.α_CR_ne, submask),
        _merge_dual_sub(a.S_eff, b.S_eff, submask), _merge_dual_sub(a.α_eff_ne, b.α_eff_ne, submask),
        _merge_dual_sub(a.net_ion, b.net_ion, submask), _merge_dual_sub(a.Γ_1, b.Γ_1, submask),
        _merge_dual_sub(a.α_tot, b.α_tot, submask), _merge_dual_sub(a.α_B, b.α_B, submask),
        _merge_any_sub(a.Λ_bb_g, b.Λ_bb_g, submask), _merge_dual_sub(a.Λ_bb_tot, b.Λ_bb_tot, submask), _merge_dual_sub(a.Λ_rec, b.Λ_rec, submask),
        _merge_any_sub(a.α_bf_net_g, b.α_bf_net_g, submask), _merge_any_sub(a.α_E_sp_g, b.α_E_sp_g, submask),
        _merge_dual_sub(a.E_exc, b.E_exc, submask), _merge_dual_sub(a.P_ub, b.P_ub, submask),
        _merge_dual_sub(a.S1, b.S1, submask), _merge_dual_sub(a.Sp, b.Sp, submask),
    )
end
_merge_any_sub(a::CRTripletResult{T}, b::CRTripletResult{T}, submask::UInt64) where {T<:ForwardDiff.Dual} =
    CRTripletResult{T}(_merge_any_sub(a.H, b.H, submask), _merge_any_sub(a.He1, b.He1, submask),
                       _merge_any_sub(a.He2, b.He2, submask), a.models)

function _eval_eos_cr_sub(::Type{T}, ::Val{K}, mask::UInt64,
                          rho::T, Tgas::T, cfg::TitanConfig,
                          Y_nuc, x_chem, lte_tab, E_g, dr::T,
                          N_col_H, N_col_He1, N_col_He2, nuc_pre,
                          need_cr::Bool) where {Tag,C,T<:ForwardDiff.Dual{Tag,Float64,C},K}
    Dsub = ForwardDiff.Dual{Tag,Float64,K}
    lanes, inv_map = _build_lane_maps(mask, Val(C), Val(K))
    if !need_cr
        p_t, u_t, cs_t, _ = _eval_eos_cr_thermo(
            _proj_dual(Dsub, rho, lanes), _proj_dual(Dsub, Tgas, lanes), cfg;
            Y_nuc   = _proj_any(Dsub, Y_nuc, lanes),
            x_chem  = _proj_any(Dsub, x_chem, lanes),
            lte_tab = lte_tab,
            E_g     = _proj_any(Dsub, E_g, lanes),
            dr      = _proj_dual(Dsub, dr, lanes),
            N_col_H   = _proj_any(Dsub, N_col_H, lanes),
            N_col_He1 = _proj_any(Dsub, N_col_He1, lanes),
            N_col_He2 = _proj_any(Dsub, N_col_He2, lanes),
            nuc_pre   = nuc_pre,
        )
        return (_scat_dual(T, p_t, inv_map), _scat_dual(T, u_t, inv_map),
                _scat_dual(T, cs_t, inv_map), nothing)
    end
    p_s, u_s, cs_s, cr_s = _eval_eos_cr(
        _proj_dual(Dsub, rho, lanes), _proj_dual(Dsub, Tgas, lanes), cfg;
        Y_nuc   = _proj_any(Dsub, Y_nuc, lanes),
        x_chem  = _proj_any(Dsub, x_chem, lanes),
        lte_tab = lte_tab,
        E_g     = _proj_any(Dsub, E_g, lanes),
        dr      = _proj_dual(Dsub, dr, lanes),
        N_col_H   = _proj_any(Dsub, N_col_H, lanes),
        N_col_He1 = _proj_any(Dsub, N_col_He1, lanes),
        N_col_He2 = _proj_any(Dsub, N_col_He2, lanes),
        nuc_pre   = nuc_pre,
    )
    return (_scat_dual(T, p_s, inv_map), _scat_dual(T, u_s, inv_map),
            _scat_dual(T, cs_s, inv_map), _scat_any(T, cr_s, inv_map))
end

function _eval_eos_cr_compressed(rho::T, Tgas::T, cfg::TitanConfig,
                                 Y_nuc, x_chem, lte_tab::Union{Nothing,LTETable},
                                 E_g, dr::T,
                                 N_col_H::T, N_col_He1::T, N_col_He2::T,
                                 nuc_pre::Union{Nothing,EosLteNucPrecomp}, need_cr::Bool) where {T<:Real}
    if !(T <: ForwardDiff.Dual) || !(ForwardDiff.valtype(T) === Float64) ||
       ForwardDiff.npartials(T) <= 16 || ForwardDiff.npartials(T) > 64
        return _eval_eos_cr(rho, Tgas, cfg; Y_nuc, x_chem, lte_tab, E_g, dr, N_col_H, N_col_He1, N_col_He2, nuc_pre, need_opac = need_cr)
    end
    mask = _lane_mask(rho) | _lane_mask(Tgas) | _lane_mask(dr) |
           _lane_mask(x_chem) | _lane_mask(E_g) |
           _lane_mask(N_col_H) | _lane_mask(N_col_He1) | _lane_mask(N_col_He2)
    if Y_nuc !== nothing && length(Y_nuc) == NNUC_NS
        mask |= _lane_mask(Y_nuc)
    end
    n_act = count_ones(mask)
    if n_act == 0
        Yf = (Y_nuc === nothing || isempty(Y_nuc)) ? nothing : (Y_nuc isa Vector{Float64} ? Y_nuc : Float64[pval(z) for z in Y_nuc])
        xf = (x_chem === nothing || isempty(x_chem)) ? nothing : Float64[pval(z) for z in x_chem]
        Ef = (E_g === nothing || isempty(E_g)) ? nothing : Float64[pval(z) for z in E_g]
        p_f, u_f, cs_f, cr_f = _eval_eos_cr(
            Float64(pval(rho)), Float64(pval(Tgas)), cfg;
            Y_nuc = Yf, x_chem = xf, lte_tab, E_g = Ef, dr = Float64(pval(dr)),
            N_col_H = Float64(pval(N_col_H)), N_col_He1 = Float64(pval(N_col_He1)), N_col_He2 = Float64(pval(N_col_He2)),
            nuc_pre, need_opac = need_cr, count_dual = true,
        )
        if isfinite(p_f) && isfinite(u_f) && isfinite(cs_f) && (!need_cr || cr_f === nothing || _fin_any(cr_f))
            return (convert(T, p_f), convert(T, u_f), convert(T, cs_f), need_cr ? cr_f : nothing)
        end
        nd = _nan_dual(T)
        return (nd, nd, nd, nothing)
    elseif n_act == 1
        return _eval_eos_cr_sub(T, Val(1), mask, rho, Tgas, cfg, Y_nuc, x_chem, lte_tab, E_g, dr, N_col_H, N_col_He1, N_col_He2, nuc_pre, need_cr)
    elseif n_act <= 16
        return _eval_eos_cr_sub(T, Val(16), mask, rho, Tgas, cfg, Y_nuc, x_chem, lte_tab, E_g, dr, N_col_H, N_col_He1, N_col_He2, nuc_pre, need_cr)
    else
        rem_mask = mask
        sub1 = _peel_submask(rem_mask, 16)
        rem_mask ⊻= sub1
        pa, ua, csa, cra = _eval_eos_cr_sub(T, Val(16), sub1, rho, Tgas, cfg, Y_nuc, x_chem, lte_tab, E_g, dr, N_col_H, N_col_He1, N_col_He2, nuc_pre, need_cr)
        while rem_mask != UInt64(0)
            sub = _peel_submask(rem_mask, 16)
            rem_mask ⊻= sub
            pb, ub, csb, crb = _eval_eos_cr_sub(T, Val(16), sub, rho, Tgas, cfg, Y_nuc, x_chem, lte_tab, E_g, dr, N_col_H, N_col_He1, N_col_He2, nuc_pre, need_cr)
            pa  = _merge_dual_sub(pa,  pb,  sub)
            ua  = _merge_dual_sub(ua,  ub,  sub)
            csa = _merge_dual_sub(csa, csb, sub)
            cra = (cra === nothing || crb === nothing) ? nothing : _merge_any_sub(cra, crb, sub)
        end
        return (pa, ua, csa, cra)
    end
end

@inline function _tdc_face_geom_sup(r_j, drc, m_j, d_lo, d_hi, P_lo, P_hi, e_lo, e_hi,
                                    g1_lo, g1_hi, dl_lo, dl_hi,
                                    ext_halo::Union{Nothing,ExternalHalo}, cfg::TitanConfig, sph::Bool)
    rho_j  = 0.5 * (d_lo + d_hi)
    P_j    = 0.5 * (P_lo + P_hi)
    gam1_j = 0.5 * (g1_lo + g1_hi)
    del_j  = 0.5 * (dl_lo + dl_hi)
    m_gj   = ext_halo === nothing ? m_j : (m_j + halo_mass(ext_halo, r_j))
    g_raw  = grav_accel(r_j, m_gj, rho_j, P_j, 0.5 * (e_lo + e_hi), cfg.hydro.gravity, sph)
    if pval(g_raw) <= 0.0
        z = zero(g_raw)
        return (false, rho_j, P_j, g_raw, z, del_j, z)
    end
    HP_raw = P_j / (rho_j * g_raw)
    HP_j   = sph ? (HP_raw * r_j / (HP_raw + r_j)) : HP_raw
    ΔlnP    = _log_nn(P_hi / P_lo)
    Δlnρ    = _log_nn(d_hi / d_lo)
    ΔlnP_hs = drc / HP_j
    b_buoy_j = (Δlnρ - ΔlnP / gam1_j) / abs(ΔlnP_hs)
    return (true, rho_j, P_j, g_raw, HP_j, del_j, b_buoy_j)
end

const _SLOT_WROSS_BUF = [Dict{DataType,Any}() for _ in 1:TITAN_MAX_SLOTS]
@inline function _get_wross_buf(::Type{T}, ng::Int) where {T}
    s = titan_slot()
    d = s > 0 ? (@inbounds _SLOT_WROSS_BUF[s]) :
        get!(() -> Dict{DataType,Any}(), task_local_storage(), :titan_wross_buf)::Dict{DataType,Any}
    v = get(d, T, nothing)
    if v === nothing
        v = Vector{T}(undef, ng)
        d[T] = v
    else
        vb = v::Vector{T}
        length(vb) != ng && resize!(vb, ng)
        return vb
    end
    return v::Vector{T}
end

@noinline function _eval_tdc_block!(F_conv::Vector{T}, Q_gas::Vector{T}, R_tdc::Vector{T},
                                    D_if::Vector{T},
                                    rθ::Vector{T}, rcθ::Vector{T}, Azθ::Vector{T}, Aθ::Vector{T},
                                    mθ::Vector{T}, uθ::Vector{T}, dθ::Vector{T}, Tθ::Vector{T},
                                    pθ::Vector{T}, eθ::Vector{T},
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
                                    lresp_mode::Int = 0,
                                    N_out_H::Union{Nothing,Vector{T}} = nothing,
                                    N_out_He1::Union{Nothing,Vector{T}} = nothing,
                                    N_out_He2::Union{Nothing,Vector{T}} = nothing,
                                    F_out::Union{Nothing,AbstractVector{T}} = nothing,
                                    diag_out::Union{Nothing,AbstractDict{Symbol,Any}} = nothing,
                                    rws = nothing) where {T<:Real}
    nz = st.nz
    nb = nz + 1
    kapR_z = diag_out === nothing ? nothing : fill(NaN, nz)   # sink: Rosseland-mean extinction without conduction
    gam1_z = rws === nothing ? Vector{T}(undef, nz) : rws.gam1_z
    del_z  = rws === nothing ? Vector{T}(undef, nz) : rws.del_z
    cp_z   = rws === nothing ? Vector{T}(undef, nz) : rws.cp_z
    Ptot_z = rws === nothing ? Vector{T}(undef, nz) : rws.Ptot_z
    cs_z   = rws === nothing ? Vector{T}(undef, nz) : rws.cs_z
    kap_z  = rws === nothing ? Vector{T}(undef, nz) : rws.kap_z

    can_skip_dJ = (lresp_mode == 3) && (cfg.convection.fb_eps == 0.0) &&
                  (lcache !== nothing && lcache.f_pos_valid && length(lcache.f_pos) == nb)

    titan_pfor(nz) do k
        w_ross = (lrad && ng > 1) ? _get_wross_buf(T, ng) : _get_wross_buf(T, 0)
        Yk = size(Yθ, 1) == NNUC_NS ? view(Yθ, :, k) : (has_nuc ? view(st.Y_nuc, :, k) : nothing)
        if lrad
            if ng == 1
                kapR_k = chi_m[1, k]
                kapR_z === nothing || (kapR_z[k] = pval(kapR_k))
                kap_z[k] = lcond ? one(T) / (one(T) / kapR_k + inv_kappa_cond(kcond[k])) : kapR_k
            else
                # Exact multigroup Rosseland mean opacity across all ng groups (reduces to chi_m[1,k] for ng=1)
                planck_dB_group_fracs!(w_ross, Tθ[k], ng, cfg.radiation.edges_ev)
                inv_kR = zero(T)
                w_sum  = zero(T)
                for g in 1:ng
                    inv_kR += w_ross[g] / chi_m[g, k]
                    w_sum  += w_ross[g]
                end
                kapR_k = w_sum / inv_kR
                # The blob's thermal diffusion (TDC) is a diffusion-limit quantity: it carries the photon AND the
                # electron-conduction flux, 1/κ_tot = 1/κ_R,rad + 1/κ_cond (conduction is not in chi_m).
                kapR_z === nothing || (kapR_z[k] = pval(kapR_k))
                lcond && (inv_kR += w_sum * inv_kappa_cond(kcond[k]))
                kap_z[k] = w_sum / inv_kR
            end
        else
            χk, _, _ = eval_opacity(dθ[k], Tθ[k], cfg; Y_nuc = Yk)
            kapR_k = χk
            kap_z[k] = lcond ? one(T) / (one(T) / χk + inv_kappa_cond(kcond[k])) : χk
        end
        # Smooth C∞ optical-depth photon-trapping weight w_rad(τ) = τ² / (1 + τ²) across the parcel gas scale height
        # H_{P,gas} (Spiegel 1957, ApJ 126, 202; Mihalas & Mihalas 1984 §97): photons free-stream out of optically thin
        # displaced parcels (τ ≪ 1 => w_rad -> 0) and remain LTE-trapped inside optically thick interiors (τ ≫ 1 => w_rad -> 1).
        m_ck = 0.5 * (mθ[k] + mθ[k + 1])
        rad_wt_k = if lrad
            rc_k  = rcθ[k]
            m_gk  = ext_halo === nothing ? m_ck : (m_ck + halo_mass(ext_halo, rc_k))
            g_gk  = grav_accel(rc_k, m_gk, dθ[k], pθ[k], eθ[k], cfg.hydro.gravity, sph)
            hp_gk = if pval(g_gk) > 0.0
                hp_raw = pθ[k] / (dθ[k] * g_gk)
                sph ? (hp_raw * rc_k / (hp_raw + rc_k)) : hp_raw
            else
                rθ[k + 1] - rθ[k]
            end
            τ_rad_k = kapR_k * dθ[k] * hp_gk
            τ2_k    = τ_rad_k * τ_rad_k
            τ2_k / (one(T) + τ2_k)
        else
            zero(T)
        end
        if lchem
            Ek = view(Eθ, :, k)
            NoH   = N_out_H   === nothing ? zero(T) : N_out_H[k]
            NoHe1 = N_out_He1 === nothing ? zero(T) : N_out_He1[k]
            NoHe2 = N_out_He2 === nothing ? zero(T) : N_out_He2[k]
            mode_k = if can_skip_dJ &&
                        (k == 1  || (pval(wn[k]) == 0.0     && pval(w_old[k]) == 0.0     && pval(wθ[k]) == 0.0     && lcache.f_pos[k])) &&
                        (k == nz || (pval(wn[k + 1]) == 0.0 && pval(w_old[k + 1]) == 0.0 && pval(wθ[k + 1]) == 0.0 && lcache.f_pos[k + 1]))
                1
            elseif lresp_mode == 3
                2
            else
                lresp_mode
            end
            g1k, dk, cpk, Pk, csk = _zone_conv_thermo_lresp(
                dθ[k], Tθ[k], view(xθ, :, k), Ek, N_H2_col[k], NoH, NoHe1, NoHe2,
                rθ[k], rθ[k + 1], m_ck, 0.5 * (wθ[k] + wθ[k + 1]),
                cfg, ng, ns, sph, lrad, ext_halo; Y_nuc = Yk,
                entry = lcache === nothing ? nothing : lcache.entries[k], freeze_nonlocal, lresp_mode = mode_k,
                rad_wt = rad_wt_k,
            )
        else
            pre_k = nuc_pre_θ === nothing ? nothing : nuc_pre_θ[k]
            g1k, dk, cpk, Pk, csk = _zone_conv_thermo(dθ[k], Tθ[k], cfg, Yk, lte_tab, lrad; nuc_pre = pre_k, rad_wt = rad_wt_k)
        end
        gam1_z[k] = g1k
        del_z[k]  = dk
        cp_z[k]   = cpk
        Ptot_z[k] = Pk
        cs_z[k]   = csk
    end

    a_if       = rws === nothing ? zeros(T, nb) : (fill!(rws.a_if, zero(T)); rws.a_if)
    U_if       = rws === nothing ? zeros(T, nb) : (fill!(rws.U_if, zero(T)); rws.U_if)
    sup_if     = rws === nothing ? zeros(T, nb) : (fill!(rws.sup_if, zero(T)); rws.sup_if)
    ell_if     = rws === nothing ? zeros(T, nb) : (fill!(rws.ell_if, zero(T)); rws.ell_if)
    eps_if     = rws === nothing ? zeros(T, nb) : (fill!(rws.eps_if, zero(T)); rws.eps_if)
    inv_cs2_if = rws === nothing ? zeros(T, nb) : (fill!(rws.inv_cs2_if, zero(T)); rws.inv_cs2_if)
    has_g      = rws === nothing ? fill(false, nb) : (fill!(rws.has_g_tdc, false); rws.has_g_tdc)
    fill!(D_if, zero(T))

    @inbounds for j in 2:nz
        T_j   = 0.5 * (Tθ[j - 1] + Tθ[j])
        cp_j  = 0.5 * (cp_z[j - 1] + cp_z[j])
        kap_j = 0.5 * (kap_z[j - 1] + kap_z[j])
        cs_j  = 0.5 * (cs_z[j - 1] + cs_z[j])

        has_gj, rho_j, _, g_raw, HP_j, _, b_buoy_j = _tdc_face_geom_sup(
            rθ[j], rcθ[j] - rcθ[j - 1], mθ[j], dθ[j - 1], dθ[j],
            Ptot_z[j - 1], Ptot_z[j], eθ[j - 1], eθ[j],
            gam1_z[j - 1], gam1_z[j], del_z[j - 1], del_z[j], ext_halo, cfg, sph)
        if !has_gj
            # Zero gravity: convection cannot drive buoyancy; R_tdc[j] = wn[j], D_if[j] = 0
            F_conv[j] = zero(T)
            D_if[j]   = zero(T)
            continue
        end
        has_g[j] = true
        ell_j  = cfg.convection.alpha_mlt * HP_j
        ell_if[j] = ell_j

        # Smooth C∞ positive thermal heat capacity floor `c_{V,ideal} = 1.5 P_gas / (ρ T)` for radiative eddy damping
        # and enthalpy transport: exact to `< 7e-4` in ideal gas and `< 1e-10` in radiation/ionization zones, while
        # preventing `c_P ≤ 0` poles or radiative anti-damping (`U < 0`) in non-LTE chemically cooling zones.
        p_gas_j  = 0.5 * (pθ[j - 1] + pθ[j])
        cp_flr_j = 1.5 * p_gas_j / (rho_j * T_j)
        cp_eps2  = (0.05 * cp_flr_j)^2
        dcp_j    = cp_j - cp_flr_j
        cp_rad_j = cp_flr_j + 0.5 * (dcp_j + sqrt(dcp_j * dcp_j + cp_eps2))

        a0_j, U0_j = tdc_a0_u(ell_j, g_raw, HP_j, cp_rad_j, rho_j, kap_j, T_j)
        a_if[j]       = a0_j
        U_if[j]       = U0_j
        sup_if[j]     = b_buoy_j
        eps_if[j]     = cfg.convection.fb_eps * cs_j
        inv_cs2_if[j] = (dθ[j - 1] + dθ[j]) / (pθ[j - 1] + pθ[j])

        dl_lo    = del_z[j - 1]
        dl_hi    = del_z[j]
        qh_lo    = cp_z[j - 1] * (dl_lo / (dl_lo * dl_lo + 1.0e-12))
        qh_hi    = cp_z[j]     * (dl_hi / (dl_hi * dl_hi + 1.0e-12))
        dqh_j    = 0.5 * (qh_lo + qh_hi) - cp_flr_j
        qh_j     = cp_flr_j + 0.5 * (dqh_j + sqrt(dqh_j * dqh_j + cp_eps2))

        pT_lo    = dθ[j - 1] * Tθ[j - 1]
        pT_hi    = dθ[j]     * Tθ[j]
        T_flux_j = (2.0 * pT_lo * pT_hi) / ((pT_lo + pT_hi) * rho_j)
        F_conv[j] = tdc_flux(wθ[j], a0_j, U0_j, b_buoy_j, ell_j, rho_j, qh_j, T_flux_j, HP_j, tdc_par)
        # Smooth C¹ non-negative turbulent diffusivity D_if = (α_D / 3) ℓ w_+ [cm² s⁻¹] (identically 0 with 0 slope for wθ <= 0)
        w_pos   = pval(wθ[j]) <= 0.0 ? zero(T) : (wθ[j] * wθ[j]) / sqrt(wθ[j] * wθ[j] + (1.0e-5 * cs_j)^2)
        D_if[j] = (tdc_par.α_D / 3.0) * ell_j * w_pos
    end

    ell_z = rws === nothing ? Vector{T}(undef, nz) : rws.ell_z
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

    dVdt = rws === nothing ? Vector{T}(undef, nz) : rws.dVdt_tdc
    @inbounds for k in 1:nz
        dVdt[k] = Aθ[k + 1] * uθ[k + 1] - Aθ[k] * uθ[k]
    end
    G_tdc = TDCGeom(nz, rθ, Azθ, dmn, dm_old, dmdt, dVdt)
    B_tdc = TDCBack(a_if, U_if, sup_if, ell_if, dθ, ell_z, inv_cs2_if)
    F_tdc = rws === nothing ? Vector{T}(undef, nb) : rws.F_tdc
    tdc_F!(F_tdc, wn, w_old, G_tdc, B_tdc, dt, tdc_par)
    if lcache !== nothing && length(lcache.f_pos) == nb && (T === Float64 || !lcache.f_pos_valid)
        lcache.f_pos[1]  = true
        lcache.f_pos[nb] = true
        @inbounds for j in 2:nz
            lcache.f_pos[j] = !has_g[j] || (pval(F_tdc[j]) > 0.0)
        end
        lcache.f_pos_valid = true
    end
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
                        X::Float64, freeze_nonlocal::Bool;
                        Y_nuc::Union{Nothing,AbstractMatrix} = nothing) where {T<:Real}
    nz = length(dθ)
    has_y = Y_nuc !== nothing && size(Y_nuc, 1) == NNUC_NS
    if freeze_nonlocal
        acc_f = 0.0
        @inbounds for k in nz:-1:1
            X_kf = has_y ? (NUC_AA[I_P] * value(Y_nuc[I_P, k]) + NUC_AA[I_D] * value(Y_nuc[I_D, k])) : X
            nH2_k = 0.5 * (value(dθ[k]) * X_kf / M_H) * value(xθ[I_H2, k])
            acc_f += nH2_k * (value(rθ[k + 1]) - value(rθ[k]))
            N_H2_col[k] = T(acc_f)
        end
    else
        acc = zero(T)
        @inbounds for k in nz:-1:1
            X_k = has_y ? convert(T, NUC_AA[I_P] * Y_nuc[I_P, k] + NUC_AA[I_D] * Y_nuc[I_D, k]) : convert(T, X)
            nH2_k = 0.5 * (dθ[k] * X_k / M_H) * xθ[I_H2, k]
            acc += nH2_k * (rθ[k + 1] - rθ[k])
            N_H2_col[k] = acc
        end
    end
    return nothing
end

function _eval_chem_rad_zone(::Type{S}, d_k::S, T_k::S, dr_k::S,
                             E_k::AbstractVector{S}, x_k::AbstractVector{S},
                             X_k::S, Y_k::S, N_H2_k::S,
                             NcH_k, NcHe1_k, NcHe2_k, cr_k, Y_nuc_k,
                             cfg::TitanConfig, inc_D::Bool,
                             ng::Int, ns::Int, ng_eff::Int, lrad::Bool, use_mg_opac::Bool,
                             edges_ev::Vector{Float64}, ot, pt) where {S<:Real}
    b_g    = Vector{S}(undef, ng_eff)
    E_col  = Vector{S}(undef, ng_eff)
    χ_col  = Vector{S}(undef, ng_eff)
    κP_c   = Vector{S}(undef, ng_eff)
    κE_c   = Vector{S}(undef, ng_eff)
    em_c   = Vector{S}(undef, ng_eff)
    sigS_c = Vector{S}(undef, ng_eff)
    planck_group_fracs!(b_g, T_k, ng_eff, edges_ev)
    if lrad
        @inbounds for g in 1:ng
            E_col[g] = E_k[g]
        end
    else
        E_col[1] = zero(S)
    end
    xHp_k   = x_k[I_HP]
    xH2_k   = x_k[I_H2]
    xHep_k  = x_k[I_HEP]
    xHepp_k = x_k[I_HEPP]
    xDp_k   = inc_D ? x_k[I_DP] : zero(S)
    xHD_k   = inc_D ? x_k[I_HD] : zero(S)

    _, _, doh_k, _ = _chem_comp_from_nuc(S, d_k, cfg, Y_nuc_k)
    sp = species_densities(d_k, X_k, Y_k, xHp_k, xH2_k, xHep_k, xHepp_k;
                           xDp = xDp_k, xHD = xHD_k, include_D = inc_D, d_over_h = doh_k)
    mcomp = _coupled_metal_comp(d_k, cfg, Y_nuc_k)
    if mcomp !== nothing
        hi = metal_ions_fixed_hhe(d_k, T_k, sp.nH2, sp.nH, sp.nHp, sp.nHe, sp.nHep, sp.nHepp, sp.ne, mcomp;
                                  par = DEFAULT_HSPAR, mode = cfg.microphysics.metal_eos_mode)
        ne_tot = sp.ne + hi.ne_I
        n_I_op = hi.n_I
        n_z2_I = (pval(hi.n_I_ion) > 1.0e-100 && pval(hi.S53_I) > 1.0e-100) ?
                 ((hi.S53_I^1.2) / (hi.n_I_ion^0.2)) : zero(S)
    else
        hi = empty_heavy_ions(S)
        ne_tot = sp.ne
        n_I_op = zero(S)
        n_z2_I = zero(S)
    end
    E_rhs  = lrad ? E_col : S[]
    pt_rhs = lrad ? pt : nothing
    cr_S   = (cr_k !== nothing && !(S === Float64)) ? _lift_const_if_f64(S, cr_k) : cr_k
    rhs = primordial_rhs(d_k, T_k, xHp_k, xH2_k, xHep_k, xHepp_k,
                         E_rhs, b_g, pt_rhs;
                         X = X_k, Y = Y_k, d_over_h = doh_k, hi = hi,
                         xDp = xDp_k, xHD = xHD_k, include_D = inc_D,
                         N_H2_col = N_H2_k, dr = dr_k,
                         N_col_H = NcH_k, N_col_He1 = NcHe1_k, N_col_He2 = NcHe2_k,
                         cr_trip = cr_S)
    dx_out = Vector{S}(undef, ns)
    dx_out[I_HP]   = rhs.dx_Hp
    dx_out[I_H2]   = rhs.dx_H2
    dx_out[I_HEP]  = rhs.dx_Hep
    dx_out[I_HEPP] = rhs.dx_Hepp
    if inc_D
        dx_out[I_DP] = rhs.dx_Dp
        dx_out[I_HD] = rhs.dx_HD
    end
    if use_mg_opac
        eval_multigroup_opacity!(χ_col, κP_c, κE_c, em_c,
                                 d_k, T_k, E_col, b_g,
                                 sp.nH, sp.nHp, sp.nH2, sp.nHe, sp.nHep, sp.nHepp,
                                 ne_tot, rhs.nHm, ot;
                                 X = X_k, Y = Y_k, n_I = n_I_op, n_z2_I = n_z2_I,
                                 N_H2_col = N_H2_k,
                                 lnK_Hm1 = rhs.lnK_Hm1,
                                 cr_trip = rhs.cr_trip,
                                 sig_s_out = sigS_c)
    end
    E_ir = lrad ? E_col[pt.g_ir] : zero(S); b_ir = b_g[pt.g_ir]
    Λ_ir = h2_cooling_analytic(T_k, sp.nH, sp.nH2, sp.nHe, sp.nHp, ne_tot, E_ir, b_ir)
    if inc_D
        Λ_ir += hd_cooling(T_k, sp.nH, sp.nH2, sp.nHD, E_ir, b_ir)
    end
    Λ_out = zeros(S, ng_eff)
    Λ_out[pt.g_ir] += Λ_ir
    cr_t = rhs.cr_trip
    if lrad
        @inbounds for g in 1:ng_eff
            Λ_out[g] += cr_t.H.Λ_bb_g[g] + cr_t.He1.Λ_bb_g[g] + cr_t.He2.Λ_bb_g[g]
        end
    else
        Λ_out[1] += cr_t.H.Λ_bb_tot + cr_t.He1.Λ_bb_tot + cr_t.He2.Λ_bb_tot +
                    cr_t.H.Λ_rec + cr_t.He1.Λ_rec + cr_t.He2.Λ_rec
    end
    return (dx_out, Λ_out, sp.nH, χ_col, κP_c, κE_c, em_c, sigS_c,
            Float64(pval(sp.nH_tot)), Float64(pval(ne_tot)), Float64(pval(rhs.nHm)))
end

@inline _lift_const_if_f64(::Type{S}, cr) where {S} = (cr.H.E_exc isa Float64) ? _lift_const(S, cr) : cr

function _eval_chem_rad_zone_sub(::Type{T}, ::Val{K}, mask::UInt64,
                                 d_k::T, T_k::T, dr_k::T, E_k, x_k, X_k::T, Y_k::T, N_H2_k::T,
                                 NcH_k, NcHe1_k, NcHe2_k, cr_k, Y_nuc_k,
                                 cfg::TitanConfig, inc_D::Bool,
                                 ng::Int, ns::Int, ng_eff::Int, lrad::Bool, use_mg_opac::Bool,
                                 edges_ev::Vector{Float64}, ot, pt) where {Tag,C,T<:ForwardDiff.Dual{Tag,Float64,C},K}
    Dsub = ForwardDiff.Dual{Tag,Float64,K}
    lanes, inv_map = _build_lane_maps(mask, Val(C), Val(K))
    cr_sub = cr_k === nothing ? nothing :
             (cr_k.H.E_exc isa Float64 ? _lift_const(Dsub, cr_k) : _proj_any(Dsub, cr_k, lanes))
    Y_sub = (Y_nuc_k === nothing || isempty(Y_nuc_k)) ? nothing : _proj_any(Dsub, Y_nuc_k, lanes)
    res = _eval_chem_rad_zone(
        Dsub, _proj_dual(Dsub, d_k, lanes), _proj_dual(Dsub, T_k, lanes), _proj_dual(Dsub, dr_k, lanes),
        _proj_any(Dsub, E_k, lanes), _proj_any(Dsub, x_k, lanes),
        _proj_dual(Dsub, X_k, lanes), _proj_dual(Dsub, Y_k, lanes), _proj_dual(Dsub, N_H2_k, lanes),
        _proj_any(Dsub, NcH_k, lanes), _proj_any(Dsub, NcHe1_k, lanes), _proj_any(Dsub, NcHe2_k, lanes),
        cr_sub, Y_sub, cfg, inc_D, ng, ns, ng_eff, lrad, use_mg_opac, edges_ev, ot, pt
    )
    dx_s, Λ_s, nH_s, χ_s, κP_s, κE_s, em_s, sigS_s, nHt_f, ne_f, nHm_f = res
    return (_scat_any(T, dx_s, inv_map), _scat_any(T, Λ_s, inv_map), _scat_dual(T, nH_s, inv_map),
            use_mg_opac ? _scat_any(T, χ_s, inv_map) : Vector{T}(undef, 0),
            use_mg_opac ? _scat_any(T, κP_s, inv_map) : Vector{T}(undef, 0),
            use_mg_opac ? _scat_any(T, κE_s, inv_map) : Vector{T}(undef, 0),
            use_mg_opac ? _scat_any(T, em_s, inv_map) : Vector{T}(undef, 0),
            use_mg_opac ? _scat_any(T, sigS_s, inv_map) : Vector{T}(undef, 0),
            nHt_f, ne_f, nHm_f)
end

@noinline function _eval_chem_rad_block!(dx_dt::Matrix{T}, Λ_line::Matrix{T}, nH_z::Vector{T},
                                         N_H2_col::Vector{T},
                                         chi_m::Matrix{T}, kap_P::Matrix{T}, kap_E::Matrix{T},
                                         emiss::Matrix{T}, sig_s_m::Matrix{T},
                                         X_z::Vector{T}, Y_z::Vector{T},
                                         rθ::Vector{T}, dθ::Vector{T}, Tθ::Vector{T},
                                         Eθ::Matrix{T}, xθ::Matrix{T},
                                         cfg::TitanConfig, ng::Int, ns::Int, lrad::Bool;
                                         Yθ::Union{Nothing,AbstractMatrix} = nothing,
                                         freeze_nonlocal::Bool = false,
                                         cr_trips_in = nothing,
                                         N_col_H::Union{Nothing,Vector{T}} = nothing,
                                         N_col_He1::Union{Nothing,Vector{T}} = nothing,
                                         N_col_He2::Union{Nothing,Vector{T}} = nothing,
                                         lcache::Union{Nothing,LRespCache} = nothing,
                                         diag_out::Union{Nothing,AbstractDict{Symbol,Any}} = nothing) where {T<:Real}
    nz = length(dθ)
    nHm_s = diag_out === nothing ? nothing : zeros(Float64, nz)    # sink arrays (write-only)
    nHt_s = diag_out === nothing ? nothing : zeros(Float64, nz)
    ne_s  = diag_out === nothing ? nothing : zeros(Float64, nz)
    inc_D = cfg.microphysics.include_deuterium && ns >= 6
    ot = get_opacity_table(max(ng, 1), cfg.radiation.edges_ev)
    pt = ot.pt
    use_mg_opac = lrad && (cfg.microphysics.opacity == :multigroup_primordial)
    ng_eff = max(ng, 1)
    edges_ev = cfg.radiation.edges_ev
    has_y = Yθ !== nothing && size(Yθ, 1) == NNUC_NS
    is_band_dual = (T <: ForwardDiff.Dual) && (ForwardDiff.valtype(T) === Float64) &&
                   (18 < ForwardDiff.npartials(T) <= 64)

    titan_pfor(nz) do k
        dr_k    = rθ[k + 1] - rθ[k]
        E_k     = view(Eθ, :, k)
        x_k     = view(xθ, :, k)
        Y_nuc_k = has_y ? view(Yθ, :, k) : nothing
        cr_k    = cr_trips_in === nothing ? nothing : cr_trips_in[k]
        NcH_k   = N_col_H   === nothing ? nothing : N_col_H[k]
        NcHe1_k = N_col_He1 === nothing ? nothing : N_col_He1[k]
        NcHe2_k = N_col_He2 === nothing ? nothing : N_col_He2[k]

        if is_band_dual
            mask = _lane_mask(dθ[k]) | _lane_mask(Tθ[k]) | _lane_mask(dr_k) |
                   _lane_mask(N_H2_col[k]) | _lane_mask(X_z[k]) | _lane_mask(Y_z[k]) |
                   _lane_mask(Y_nuc_k) |
                   (lrad ? _lane_mask(E_k) : UInt64(0)) | _lane_mask(x_k) |
                   _lane_mask(NcH_k) | _lane_mask(NcHe1_k) | _lane_mask(NcHe2_k)
            if cr_k !== nothing && !(cr_k.H.E_exc isa Float64)
                mask |= _lane_mask(cr_k)
            end
            n_act = count_ones(mask)
            if n_act == 0
                ent = lcache === nothing ? nothing : lcache.entries[k]
                ckey = _get_key_buf()
                _key_push!(ckey, dθ[k]); _key_push!(ckey, Tθ[k]); _key_push!(ckey, dr_k)
                _key_push!(ckey, N_H2_col[k]); _key_push!(ckey, X_z[k]); _key_push!(ckey, Y_z[k])
                _key_push!(ckey, Y_nuc_k)
                lrad && _key_push!(ckey, E_k); _key_push!(ckey, x_k)
                _key_push!(ckey, NcH_k); _key_push!(ckey, NcHe1_k); _key_push!(ckey, NcHe2_k)
                hit = (ent !== nothing && ent.chem_owner === cfg && ent.chem_key == ckey && ent.chem_val !== nothing)
                cval = if hit
                    ent.chem_val::Tuple{Vector{Float64},Vector{Float64},Float64,Vector{Float64},Vector{Float64},Vector{Float64},Vector{Float64},Vector{Float64},Float64,Float64,Float64}
                else
                    ckey_saved = ent === nothing ? ckey : copy(ckey)
                    cr_f = cr_k === nothing ? nothing : (cr_k.H.E_exc isa Float64 ? cr_k : _strip_dual(cr_k))
                    Ef = lrad ? Float64[pval(z) for z in E_k] : Float64[]
                    xf = Float64[pval(z) for z in x_k]
                    Yf = Y_nuc_k === nothing ? nothing : Float64[pval(z) for z in Y_nuc_k]
                    cv = _eval_chem_rad_zone(
                        Float64, Float64(pval(dθ[k])), Float64(pval(Tθ[k])), Float64(pval(dr_k)),
                        Ef, xf, Float64(pval(X_z[k])), Float64(pval(Y_z[k])), Float64(pval(N_H2_col[k])),
                        NcH_k === nothing ? nothing : Float64(pval(NcH_k)),
                        NcHe1_k === nothing ? nothing : Float64(pval(NcHe1_k)),
                        NcHe2_k === nothing ? nothing : Float64(pval(NcHe2_k)),
                        cr_f, Yf, cfg, inc_D, ng, ns, ng_eff, lrad, use_mg_opac, edges_ev, ot, pt
                    )
                    if ent !== nothing && all(isfinite, cv[1]) && all(isfinite, cv[2]) && (!use_mg_opac || all(isfinite, cv[4]))
                        ent.chem_key = ckey_saved; ent.chem_owner = cfg; ent.chem_val = cv
                    end
                    cv
                end
                dx_f, Λ_f, nH_f, χ_f, κP_f, κE_f, em_f, sigS_f, nHt_f, ne_f, nHm_f = cval
                @inbounds for s in 1:ns; dx_dt[s, k] = convert(T, dx_f[s]); end
                @inbounds for g in 1:ng_eff; Λ_line[g, k] = convert(T, Λ_f[g]); end
                nH_z[k] = convert(T, nH_f)
                if use_mg_opac
                    @inbounds for g in 1:ng
                        chi_m[g, k] = convert(T, χ_f[g]); kap_P[g, k] = convert(T, κP_f[g])
                        kap_E[g, k] = convert(T, κE_f[g]); emiss[g, k] = convert(T, em_f[g])
                        sig_s_m[g, k] = convert(T, sigS_f[g])
                    end
                end
                if nHm_s !== nothing
                    nHt_s[k] = nHt_f; ne_s[k] = ne_f; nHm_s[k] = nHm_f
                end
                return nothing
            elseif n_act == 1
                res = _eval_chem_rad_zone_sub(T, Val(1), mask, dθ[k], Tθ[k], dr_k, E_k, x_k, X_z[k], Y_z[k], N_H2_col[k],
                                              NcH_k, NcHe1_k, NcHe2_k, cr_k, Y_nuc_k, cfg, inc_D, ng, ns, ng_eff, lrad, use_mg_opac, edges_ev, ot, pt)
            elseif n_act <= 18
                res = _eval_chem_rad_zone_sub(T, Val(18), mask, dθ[k], Tθ[k], dr_k, E_k, x_k, X_z[k], Y_z[k], N_H2_col[k],
                                              NcH_k, NcHe1_k, NcHe2_k, cr_k, Y_nuc_k, cfg, inc_D, ng, ns, ng_eff, lrad, use_mg_opac, edges_ev, ot, pt)
            else
                rem_mask = mask
                sub1 = _peel_submask(rem_mask, 18)
                rem_mask ⊻= sub1
                dxa, Λa, nHa, χa, κPa, κEa, ema, sigSa, nHt_a, ne_a, nHm_a = _eval_chem_rad_zone_sub(
                    T, Val(18), sub1, dθ[k], Tθ[k], dr_k, E_k, x_k, X_z[k], Y_z[k], N_H2_col[k],
                    NcH_k, NcHe1_k, NcHe2_k, cr_k, Y_nuc_k, cfg, inc_D, ng, ns, ng_eff, lrad, use_mg_opac, edges_ev, ot, pt)
                while rem_mask != UInt64(0)
                    sub = _peel_submask(rem_mask, 18)
                    rem_mask ⊻= sub
                    dxb, Λb, nHb, χb, κPb, κEb, emb, sigSb, _, _, _ = _eval_chem_rad_zone_sub(
                        T, Val(18), sub, dθ[k], Tθ[k], dr_k, E_k, x_k, X_z[k], Y_z[k], N_H2_col[k],
                        NcH_k, NcHe1_k, NcHe2_k, cr_k, Y_nuc_k, cfg, inc_D, ng, ns, ng_eff, lrad, use_mg_opac, edges_ev, ot, pt)
                    dxa   = _merge_any_sub(dxa,   dxb,   sub)
                    Λa    = _merge_any_sub(Λa,    Λb,    sub)
                    nHa   = _merge_dual_sub(nHa,  nHb,   sub)
                    if use_mg_opac
                        χa    = _merge_any_sub(χa,    χb,    sub)
                        κPa   = _merge_any_sub(κPa,   κPb,   sub)
                        κEa   = _merge_any_sub(κEa,   κEb,   sub)
                        ema   = _merge_any_sub(ema,   emb,   sub)
                        sigSa = _merge_any_sub(sigSa, sigSb, sub)
                    end
                end
                res = (dxa, Λa, nHa, χa, κPa, κEa, ema, sigSa, nHt_a, ne_a, nHm_a)
            end
        else
            res = _eval_chem_rad_zone(T, dθ[k], Tθ[k], dr_k, E_k, x_k, X_z[k], Y_z[k], N_H2_col[k],
                                      NcH_k, NcHe1_k, NcHe2_k, cr_k, Y_nuc_k, cfg, inc_D, ng, ns, ng_eff, lrad, use_mg_opac, edges_ev, ot, pt)
        end
        dx_o, Λ_o, nH_o, χ_o, κP_o, κE_o, em_o, sigS_o, nHt_f, ne_f, nHm_f = res
        @inbounds for s in 1:ns; dx_dt[s, k] = dx_o[s]; end
        @inbounds for g in 1:ng_eff; Λ_line[g, k] = Λ_o[g]; end
        nH_z[k] = nH_o
        if use_mg_opac
            @inbounds for g in 1:ng
                chi_m[g, k] = χ_o[g]; kap_P[g, k] = κP_o[g]
                kap_E[g, k] = κE_o[g]; emiss[g, k] = em_o[g]
                sig_s_m[g, k] = sigS_o[g]
            end
        end
        if nHm_s !== nothing
            nHt_s[k] = nHt_f; ne_s[k] = ne_f; nHm_s[k] = nHm_f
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

struct _ResidWS{T,CR}
    rn::Vector{T}; mn::Vector{T}; un::Vector{T}; wn::Vector{T}
    dn::Vector{T}; Tn::Vector{T}
    En::Matrix{T}; Fn::Matrix{T}; xn::Matrix{T}; Yn::Matrix{T}
    rθ::Vector{T}; uθ::Vector{T}; mθ::Vector{T}; wθ::Vector{T}
    Aθ::Vector{T}; ug::Vector{T}; ur::Vector{T}
    dVn::Vector{T}; dVθ::Vector{T}; dmn::Vector{T}; dmθ::Vector{T}
    rcθ::Vector{T}; Azθ::Vector{T}; dθ::Vector{T}; Tθ::Vector{T}
    Eθ::Matrix{T}; xθ::Matrix{T}; Yθ::Matrix{T}
    pn::Vector{T}; en::Vector{T}; pθ::Vector{T}; eθ::Vector{T}
    csθ::Vector{T}; Ptθ::Vector{T}
    cr_trips::Vector{CR}
    cr_bufs::Vector{Vector{T}}
    N_col_H_n::Vector{T}; N_col_He1_n::Vector{T}; N_col_He2_n::Vector{T}
    N_col_H_θ::Vector{T}; N_col_He1_θ::Vector{T}; N_col_He2_θ::Vector{T}
    N_out_H_θ::Vector{T}; N_out_He1_θ::Vector{T}; N_out_He2_θ::Vector{T}
    N_H2_col::Vector{T}
    qf_av::Vector{T}; r3z::Vector{T}; av_heat::Vector{T}
    dmdt::Vector{T}; e_face::Vector{T}; dm_z::Vector{T}; u_z::Vector{T}
    Fθ::Matrix{T}; chi_m::Matrix{T}; kap_P::Matrix{T}; kap_E::Matrix{T}
    emiss::Matrix{T}; sig_s_m::Matrix{T}
    kcond::Vector{T}; X_z::Vector{T}; Y_z::Vector{T}
    f_edd::Matrix{T}; h_edd::Matrix{T}; avchi::Matrix{T}; chi_mom::Matrix{T}; g_out::Vector{T}
    dx_dt::Matrix{T}; Λ_line::Matrix{T}; nH_z::Vector{T}
    Ydot_z::Matrix{T}; eps_n_z::Vector{T}
    F_conv::Vector{T}; Q_gas::Vector{T}; R_tdc::Vector{T}; D_if::Vector{T}; C_mix::Vector{T}; F_cond::Vector{T}
    gam1_z::Vector{T}; del_z::Vector{T}; cp_z::Vector{T}; Ptot_z::Vector{T}; cs_z::Vector{T}; kap_z::Vector{T}
    ell_z::Vector{T}; dVdt_tdc::Vector{T}
    a_if::Vector{T}; U_if::Vector{T}; sup_if::Vector{T}; ell_if::Vector{T}; eps_if::Vector{T}; inv_cs2_if::Vector{T}; F_tdc::Vector{T}
    has_g_tdc::Vector{Bool}
    row_z::Vector{T}; row_f1::Vector{T}; row_f2::Vector{T}
end

function _ResidWS(::Type{T}, nz::Int, ng::Int, ns::Int, ny_eff::Int) where {T}
    nb = nz + 1
    CR = ng <= CR_SUMMARY_MAXG ? Union{CRTripletSummary{T},CRTripletSummary{Float64},Nothing} :
                                 Union{CRTripletResult{T},CRTripletResult{Float64},Nothing}
    return _ResidWS{T,CR}(
        Vector{T}(undef, nb), Vector{T}(undef, nb), Vector{T}(undef, nb), Vector{T}(undef, nb),
        Vector{T}(undef, nz), Vector{T}(undef, nz),
        Matrix{T}(undef, ng, nz), Matrix{T}(undef, ng, nb), Matrix{T}(undef, ns, nz), Matrix{T}(undef, ny_eff, nz),
        Vector{T}(undef, nb), Vector{T}(undef, nb), Vector{T}(undef, nb), Vector{T}(undef, nb),
        Vector{T}(undef, nb), Vector{T}(undef, nb), Vector{T}(undef, nb),
        Vector{T}(undef, nz), Vector{T}(undef, nz), Vector{T}(undef, nz), Vector{T}(undef, nz),
        Vector{T}(undef, nz), Vector{T}(undef, nz), Vector{T}(undef, nz), Vector{T}(undef, nz),
        Matrix{T}(undef, ng, nz), Matrix{T}(undef, ns, nz), Matrix{T}(undef, ny_eff, nz),
        Vector{T}(undef, nz), Vector{T}(undef, nz), Vector{T}(undef, nz), Vector{T}(undef, nz),
        Vector{T}(undef, nz), Vector{T}(undef, nz),
        Vector{CR}(undef, nz),
        [Vector{T}(undef, CR_TRIPLET_SUM_LEN) for _ in 1:nz],
        Vector{T}(undef, nz), Vector{T}(undef, nz), Vector{T}(undef, nz),
        Vector{T}(undef, nz), Vector{T}(undef, nz), Vector{T}(undef, nz),
        Vector{T}(undef, nz), Vector{T}(undef, nz), Vector{T}(undef, nz),
        Vector{T}(undef, nz),
        Vector{T}(undef, nz), Vector{T}(undef, nz), Vector{T}(undef, nz),
        Vector{T}(undef, nb), Vector{T}(undef, nb), Vector{T}(undef, nz), Vector{T}(undef, nz),
        Matrix{T}(undef, ng, nb), Matrix{T}(undef, ng, nz), Matrix{T}(undef, ng, nz), Matrix{T}(undef, ng, nz),
        Matrix{T}(undef, ng, nz), Matrix{T}(undef, ng, nz),
        Vector{T}(undef, nz), Vector{T}(undef, nz), Vector{T}(undef, nz),
        Matrix{T}(undef, ng, nz), Matrix{T}(undef, ng, nb), Matrix{T}(undef, ng, nb), Matrix{T}(undef, ng, nb), Vector{T}(undef, ng),
        Matrix{T}(undef, ns, nz), Matrix{T}(undef, max(ng, 1), nz), Vector{T}(undef, nz),
        Matrix{T}(undef, ny_eff, nz), Vector{T}(undef, nz),
        Vector{T}(undef, nb), Vector{T}(undef, nz), Vector{T}(undef, nb), Vector{T}(undef, nb), Vector{T}(undef, nb), Vector{T}(undef, nb),
        Vector{T}(undef, nz), Vector{T}(undef, nz), Vector{T}(undef, nz), Vector{T}(undef, nz), Vector{T}(undef, nz), Vector{T}(undef, nz),
        Vector{T}(undef, nz), Vector{T}(undef, nz),
        Vector{T}(undef, nb), Vector{T}(undef, nb), Vector{T}(undef, nb), Vector{T}(undef, nb), Vector{T}(undef, nb), Vector{T}(undef, nb), Vector{T}(undef, nb),
        Vector{Bool}(undef, nb),
        Vector{T}(undef, nz), Vector{T}(undef, nb), Vector{T}(undef, nb),
    )
end

const _SLOT_RESID_WS = [Dict{Tuple{DataType,Int,Int,Int,Int},Any}() for _ in 1:TITAN_MAX_SLOTS]

function _resid_ws(::Type{T}, nz::Int, ng::Int, ns::Int, ny_eff::Int) where {T}
    s = titan_slot()
    d = s > 0 ? (@inbounds _SLOT_RESID_WS[s]) :
        get!(() -> Dict{Tuple{DataType,Int,Int,Int,Int},Any}(), task_local_storage(), :titan_resid_ws)::Dict{Tuple{DataType,Int,Int,Int,Int},Any}
    key = (T, nz, ng, ns, ny_eff)
    ws = get(d, key, nothing)
    if ws === nothing
        ws = _ResidWS(T, nz, ng, ns, ny_eff)
        d[key] = ws
    end
    CR = ng <= CR_SUMMARY_MAXG ? Union{CRTripletSummary{T},CRTripletSummary{Float64},Nothing} :
                                 Union{CRTripletResult{T},CRTripletResult{Float64},Nothing}
    return ws::_ResidWS{T,CR}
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
                   lresp_mode::Int = 0,
                   eos_nuc_pre = nothing,
                   tdc_F_out::Union{Nothing,AbstractVector{T}} = nothing,   # tdc_F_out: receives the TDC operator F_tdc (nb), for the FB-row merit scale
                   diag_out::Union{Nothing,AbstractDict{Symbol,Any}} = nothing) where {T<:Real}   # diag_out: write-only diagnostic sink (see `_sink!`)
    lcache_in::Union{Nothing,LRespCache} = eos_nuc_pre isa LRespCache ? eos_nuc_pre : nothing
    nuc_pre_in::Union{Nothing,Tuple{Vector{EosLteNucPrecomp},Vector{EosLteNucPrecomp}}} =
        eos_nuc_pre isa Tuple{Vector{EosLteNucPrecomp},Vector{EosLteNucPrecomp}} ? eos_nuc_pre : nothing
    return _residual_core!(R, δ, st, old, sc, cfg, bc, L, dt, θ,
                           u_grid_prescribed, freeze_nonlocal, lresp_mode, lcache_in, nuc_pre_in, tdc_F_out, diag_out)
end

@noinline function _residual_core!(R::AbstractVector{T}, δ::AbstractVector{T},
                                   st::SimState, old::OldStageData, sc::NewtonScales,
                                   cfg::TitanConfig, bc::BoundarySpec, L::EqLayout,
                                   dt::Float64, θ::Float64,
                                   u_grid_prescribed::Union{Nothing,Vector{Float64}},
                                   freeze_nonlocal::Bool,
                                   lresp_mode::Int,
                                   lcache_in::Union{Nothing,LRespCache},
                                   nuc_pre_in::Union{Nothing,Tuple{Vector{EosLteNucPrecomp},Vector{EosLteNucPrecomp}}},
                                   tdc_F_out::Union{Nothing,AbstractVector{T}},
                                   diag_out::Union{Nothing,AbstractDict{Symbol,Any}}) where {T<:Real}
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
    rws = _resid_ws(T, nz, ng, ns, has_nuc ? NNUC_NS : 0)

    # --- 1. Unpack trial state (positive-by-construction ρ, T, E_g, x_chem, Y_nuc) ---
    rn = rws.rn; mn = rws.mn; un = rws.un; wn = rws.wn
    dn = rws.dn; Tn = rws.Tn
    En = rws.En; Fn = rws.Fn; xn = rws.xn; Yn = rws.Yn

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
            elseif has_nuc
                for i in 1:NNUC_NS
                    Yn[i, j] = T(st.Y_nuc[i, j])
                end
            end
        end
    end

    # --- 2. Time-centred (θ-weighted) geometry, kinematics & EOS ---
    rθ = rws.rθ; uθ = rws.uθ; mθ = rws.mθ; wθ = rws.wθ
    Aθ = rws.Aθ; ug = rws.ug; ur = rws.ur
    @inbounds for j in 1:nb
        rθ[j] = θ * rn[j] + (1.0 - θ) * old.r[j]
        uθ[j] = θ * un[j] + (1.0 - θ) * old.u[j]
        mθ[j] = θ * mn[j] + (1.0 - θ) * old.m[j]
        wθ[j] = ltdc ? (θ * wn[j] + (1.0 - θ) * old.w[j]) : zero(T)
        Aθ[j] = face_area(rθ[j], sph)
        ug[j] = (rn[j] - old.r[j]) / dt
        ur[j] = uθ[j] - ug[j]
    end

    dVn = rws.dVn; dVθ = rws.dVθ; dmn = rws.dmn; dmθ = rws.dmθ
    rcθ = rws.rcθ; Azθ = rws.Azθ; dθ = rws.dθ; Tθ = rws.Tθ
    Eθ  = rws.Eθ;  xθ  = rws.xθ;  Yθ = rws.Yθ
    pn  = rws.pn;  en  = rws.en;  pθ = rws.pθ;  eθ = rws.eθ
    csθ = rws.csθ; Ptθ = rws.Ptθ
    fill!(Ptθ, zero(T))
    tdc_par = _tdc_par(cfg)
    reuse_cr = lchem
    reuse_cr && fill!(rws.cr_trips, nothing)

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
        elseif has_nuc
            for i in 1:NNUC_NS
                Yθ[i, k] = T(st.Y_nuc[i, k])
            end
        end
    end

    # Outward cumulative Lyman-line columns N_col_s[k] = Σ_{m≥k} n_s[m] Δr[m] (matching N_H2_col!)
    # Use concrete `rws.N_col_*` / `rws.N_out_*` arrays directly (avoiding multi-arg Union{Nothing,Vector} dynamic dispatch).
    if lchem
        X_p = cfg.microphysics.x_primordial
        Y_p = cfg.microphysics.y_primordial
        if θ == 1.0
            accum_lyman_cols!(rws.N_col_H_n, rws.N_col_He1_n, rws.N_col_He2_n,
                              rws.N_out_H_θ, rws.N_out_He1_θ, rws.N_out_He2_θ,
                              rn, dn, xn, X_p, Y_p, inc_D, freeze_nonlocal;
                              Y_nuc = has_nuc ? Yn : nothing)
        else
            accum_lyman_cols!(rws.N_col_H_n, rws.N_col_He1_n, rws.N_col_He2_n,
                              nothing, nothing, nothing,
                              rn, dn, xn, X_p, Y_p, inc_D, freeze_nonlocal;
                              Y_nuc = has_nuc ? Yn : nothing)
            accum_lyman_cols!(rws.N_col_H_θ, rws.N_col_He1_θ, rws.N_col_He2_θ,
                              rws.N_out_H_θ, rws.N_out_He1_θ, rws.N_out_He2_θ,
                              rθ, dθ, xθ, X_p, Y_p, inc_D, freeze_nonlocal;
                              Y_nuc = has_nuc ? Yθ : nothing)
        end
    else
        fill!(rws.N_col_H_n, zero(T))
        fill!(rws.N_col_He1_n, zero(T))
        fill!(rws.N_col_He2_n, zero(T))
        if θ != 1.0
            fill!(rws.N_col_H_θ, zero(T))
            fill!(rws.N_col_He1_θ, zero(T))
            fill!(rws.N_col_He2_θ, zero(T))
        end
        fill!(rws.N_out_H_θ, zero(T))
        fill!(rws.N_out_He1_θ, zero(T))
        fill!(rws.N_out_He2_θ, zero(T))
    end
    N_col_H_θ_vec   = θ == 1.0 ? rws.N_col_H_n   : rws.N_col_H_θ
    N_col_He1_θ_vec = θ == 1.0 ? rws.N_col_He1_n : rws.N_col_He1_θ
    N_col_He2_θ_vec = θ == 1.0 ? rws.N_col_He2_n : rws.N_col_He2_θ

    N_H2_col = rws.N_H2_col
    fill!(N_H2_col, zero(T))
    lchem && _accum_h2_col!(N_H2_col, rθ, dθ, xθ, cfg.microphysics.x_primordial, freeze_nonlocal;
                            Y_nuc = has_nuc ? Yθ : nothing)
    # Per-zone exact memo of the Float64 linear-response base pass (shared by the zone EOS and the TDC block;
    # persistent across residual!/jv_ad!/assemble_band! calls when supplied through `eos_nuc_pre`)
    lcache = (ltdc && lchem) ? (lcache_in !== nothing ? lcache_in : LRespCache(nz)) : nothing
    merge_f64 = lcache !== nothing && T === Float64 && cfg.microphysics.eos != :ideal
    dual_skip = lcache !== nothing && T !== Float64 && cfg.microphysics.eos != :ideal
    nmemo = lcache !== nothing && θ != 1.0 && cfg.microphysics.eos != :ideal   # n-state (p, e) memo (the θ-state is the base entry)

    titan_pfor(nz) do k
        Ynk = view(Yn, :, k)
        Yθk = view(Yθ, :, k)
        xnk = view(xn, :, k)
        xθk = view(xθ, :, k)
        Enk = view(En, :, k)
        Eθk = view(Eθ, :, k)
        pre_nk = nuc_pre_in !== nothing ? nuc_pre_in[1][k] : nothing
        pre_θk = nuc_pre_in !== nothing ? nuc_pre_in[2][k] : nothing
        CRT_F64 = ng <= CR_SUMMARY_MAXG ? CRTripletSummary{Float64} : CRTripletResult{Float64}
        CRT_T   = ng <= CR_SUMMARY_MAXG ? CRTripletSummary{T}       : CRTripletResult{T}
        p_m = zero(T); u_m = zero(T); cs_m = zero(T); cs_c = zero(T); cs_n = zero(T)
        cr_m::Union{Nothing,CRT_F64} = nothing
        cr_c::Union{Nothing,CRT_F64} = nothing
        cr_k::Union{Nothing,CRT_T,CRT_F64} = nothing
        # Float64 coupled zone: the θ-state EOS value, CR triplet and the TDC response base are ONE evaluation
        # (same function, same inputs: ρ, T, x, E_g, dr, N_col_*, frozen Y_nuc) from the linear-response Dual pass.
        if merge_f64
            f_loc, ins_k, ex_k = _lresp_setup(dθ[k], Tθ[k], xθk, Eθk, N_H2_col[k],
                                              rws.N_out_H_θ[k], rws.N_out_He1_θ[k], rws.N_out_He2_θ[k],
                                              rθ[k + 1] - rθ[k], cfg, ng, ns, lrad, Yθk)
            v_k = _get_key_buf()
            _key_push!(v_k, ins_k)
            y_k, _, cr_m_raw = lresp_base!(lcache.entries[k], f_loc, v_k, 2 + ns, ex_k, cfg)
            cr_m = cr_m_raw::Union{Nothing,CRT_F64}
            p_m = convert(T, y_k[1]); u_m = convert(T, y_k[2])
            cs_m = convert(T, sqrt(max((5.0 / 3.0) * p_m / dθ[k], zero(p_m / dθ[k]))))
        end
        # Dual pass whose zone inputs ALL have zero partials (e.g. the other colours of `assemble_band!`): the zone's
        # EOS outputs are constants, equal to the memoized Float64 base of the same inputs (exact, partials = 0).
        skip_dual = false
        ent_θ = nothing
        if dual_skip
            dr_θk = rθ[k + 1] - rθ[k]
            if _no_partials(dθ[k]) && _no_partials(Tθ[k]) && _const_in(xθk) && (!lrad || _const_in(Eθk)) &&
               _no_partials(N_H2_col[k]) && _no_partials(rws.N_out_H_θ[k]) && _no_partials(rws.N_out_He1_θ[k]) &&
               _no_partials(rws.N_out_He2_θ[k]) && _no_partials(dr_θk) && _const_in(Yθk)
                inc_D_lr = cfg.microphysics.include_deuterium && ns >= 6
                fm_lr = _lresp_flip_mask(xθk, ns, inc_D_lr)
                v_k = _get_key_buf()
                _key_push!(v_k, dθ[k]); _key_push!(v_k, Tθ[k]); _key_push!(v_k, xθk)
                (fm_lr & 1) != 0 && (v_k[3] = max(1.0 - pval(xθk[1]) - pval(xθk[2]), 0.0))
                (fm_lr & 2) != 0 && (v_k[6] = max(1.0 - pval(xθk[3]) - pval(xθk[4]), 0.0))
                (fm_lr & 4) != 0 && (v_k[7] = max(1.0 - pval(xθk[5]) - pval(xθk[6]), 0.0))
                ng_eff_lr = max(ng, 1)
                if lrad
                    _key_push!(v_k, Eθk)
                else
                    for _ in 1:ng_eff_lr; push!(v_k, 0.0); end
                end
                _key_push!(v_k, N_H2_col[k]); _key_push!(v_k, rws.N_out_H_θ[k])
                _key_push!(v_k, rws.N_out_He1_θ[k]); _key_push!(v_k, rws.N_out_He2_θ[k]); _key_push!(v_k, dr_θk)
                ex_k = if isempty(Yθk) && fm_lr == 0
                    _EMPTY_F64_VEC
                else
                    eb = _get_exkey_buf()
                    !isempty(Yθk) && _key_push!(eb, Yθk)
                    fm_lr != 0 && push!(eb, -Float64(fm_lr))
                    eb
                end
                ent_θ = lresp_lookup(lcache.entries[k], v_k, ex_k, cfg)
            end
        end
        if ent_θ !== nothing
            p_c = ent_θ.y[1]; u_c = ent_θ.y[2]
            cs_c = convert(T, sqrt(max((5.0 / 3.0) * p_c / pval(dθ[k]), zero(p_c))))
            cr_c = ent_θ.aux::Union{Nothing,CRT_F64}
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
                nkey = _get_key_buf()
                _key_push!(nkey, dn[k]); _key_push!(nkey, Tn[k]); _key_push!(nkey, xnk); _key_push!(nkey, Enk)
                _key_push!(nkey, rws.N_col_H_n[k]); _key_push!(nkey, rws.N_col_He1_n[k]); _key_push!(nkey, rws.N_col_He2_n[k])
                _key_push!(nkey, rn[k + 1] - rn[k]); _key_push!(nkey, Ynk)
                if dual_skip && _const_in(dn[k]) && _const_in(Tn[k]) && _const_in(xnk) && _const_in(Enk) &&
                   _const_in(rws.N_col_H_n[k]) && _const_in(rws.N_col_He1_n[k]) && _const_in(rws.N_col_He2_n[k]) &&
                   _const_in(rn[k + 1] - rn[k]) && _const_in(Ynk)
                    pe_n = lresp_nlookup(lcache.entries[k], nkey, cfg)
                end
            end
            if pe_n !== nothing
                pn[k] = convert(T, pe_n[1]); en[k] = convert(T, pe_n[2])
            else
                nkey_saved = nmemo ? copy(nkey) : nothing
                pn[k], en[k], cs_n, cr_k = _eval_eos_cr_compressed(
                    dn[k], Tn[k], cfg, Ynk, xnk, lte_tab,
                    Enk, rn[k + 1] - rn[k],
                    rws.N_col_H_n[k], rws.N_col_He1_n[k], rws.N_col_He2_n[k],
                    pre_nk, (θ == 1.0 && reuse_cr)
                )
                nmemo && lresp_nstore!(lcache.entries[k], nkey_saved, Float64(pval(pn[k])), Float64(pval(en[k])), cfg)
            end
        end
        pθ[k] = θ * pn[k] + (1.0 - θ) * old.p_gas[k]
        eθ[k] = θ * en[k] + (1.0 - θ) * old.e_int[k]
        if θ == 1.0
            csθ[k] = cs_n
            if reuse_cr
                if cr_k isa CRTripletSummary{T} && T !== Float64
                    zb = rws.cr_bufs[k]
                    copyto!(zb, cr_k.buf)
                    rws.cr_trips[k] = CRTripletSummary{T}(cr_k.ng, zb)
                else
                    rws.cr_trips[k] = cr_k
                end
            end
        elseif merge_f64
            csθ[k] = cs_m
            reuse_cr && (rws.cr_trips[k] = cr_m)
        elseif ent_θ !== nothing
            csθ[k] = cs_c
            reuse_cr && (rws.cr_trips[k] = cr_c)
        else
            _, _, csθ[k], cr_θ = _eval_eos_cr_compressed(
                dθ[k], Tθ[k], cfg, Yθk, xθk, lte_tab,
                Eθk, rθ[k + 1] - rθ[k],
                N_col_H_θ_vec[k], N_col_He1_θ_vec[k], N_col_He2_θ_vec[k],
                pre_θk, reuse_cr
            )
            if reuse_cr
                if cr_θ isa CRTripletSummary{T} && T !== Float64
                    zb = rws.cr_bufs[k]
                    copyto!(zb, cr_θ.buf)
                    rws.cr_trips[k] = CRTripletSummary{T}(cr_θ.ng, zb)
                else
                    rws.cr_trips[k] = cr_θ
                end
            end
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
    qf_av   = rws.qf_av
    av_act  = (T === Float64 && AV_ACTIVE_LOG[] !== nothing) ? Vector{Bool}(undef, nz) : nothing
    r3z     = rws.r3z
    av_heat = rws.av_heat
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
    dmdt   = rws.dmdt
    e_face = rws.e_face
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
        Y_out  = bc.Y_outer !== nothing ? bc.Y_outer : (lnuc ? view(old.Y_nuc, :, nz) : (has_nuc ? view(st.Y_nuc, :, nz) : nothing))
        x_out  = bc.x_outer !== nothing ? bc.x_outer : (lchem ? view(old.x_chem, :, nz) : nothing)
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

    dm_z = rws.dm_z
    u_z  = rws.u_z
    @inbounds for k in 1:nz
        dm_z[k] = 0.5 * (dmdt[k] + dmdt[k + 1])
        if value(dm_z[k]) >= 0.0
            if k > 1
                gl_u = 2.0 * (uθ[k] - uθ[k - 1]) / (rθ[k] - rθ[k - 1])
                gr_u = (uθ[k + 1] - uθ[k]) / (rcθ[k] - rθ[k])
                su = value(gl_u) * value(gr_u) > 0.0 ? (gl_u * gr_u / (gl_u + gr_u)) : zero(gl_u)
                u_z[k] = uθ[k] + su * (rcθ[k] - rθ[k])
            else
                u_z[k] = uθ[k]
            end
        else
            if k < nz
                gl_u = (uθ[k + 1] - uθ[k]) / (rθ[k + 1] - rcθ[k])
                gr_u = 2.0 * (uθ[k + 2] - uθ[k + 1]) / (rθ[k + 2] - rθ[k + 1])
                su = value(gl_u) * value(gr_u) > 0.0 ? (gl_u * gr_u / (gl_u + gr_u)) : zero(gl_u)
                u_z[k] = uθ[k + 1] - su * (rθ[k + 1] - rcθ[k])
            else
                u_z[k] = uθ[k + 1]
            end
        end
    end

    # --- 5. Radiation opacities, primordial kinetics, nuclear burning, Bézier VEF ---
    Fθ      = rws.Fθ
    chi_m   = rws.chi_m
    kap_P   = rws.kap_P
    kap_E   = rws.kap_E
    emiss   = rws.emiss
    sig_s_m = rws.sig_s_m
    fill!(sig_s_m, zero(T))
    # Electron conduction is a gas-energy heat flux of the conduction model itself, the Cassisi et al. (2007) table (the only
    # model; `kappa_cond_comp`: zero below its edges, typed trial failure above), independent of the radiative opacity model.
    lcond   = true
    lcond && load_stellar_table()    # warm default table lock-free before threaded zone loop
    kcond   = rws.kcond              # Cassisi (2007) electron-conduction opacity [cm² g⁻¹]
    fill!(kcond, zero(T))
    X_z     = rws.X_z                # composition moments (comp_moments: the same source as `eval_opacity`)
    Y_z     = rws.Y_z
    titan_pfor(nz) do k
        Yck = view(Yθ, :, k)
        _, z2y_c, X_c, Y_c = comp_moments(T, cfg, Yck)
        X_z[k] = X_c; Y_z[k] = Y_c
        if lcond
            if T <: ForwardDiff.Dual && _no_partials(dθ[k]) && _no_partials(Tθ[k]) && _no_partials(X_c) && _no_partials(Y_c) && _no_partials(z2y_c)
                kcond[k] = convert(T, kappa_cond_comp(pval(dθ[k]), pval(Tθ[k]), pval(X_c), pval(Y_c), pval(z2y_c)))
            else
                kcond[k] = kappa_cond_comp(dθ[k], Tθ[k], X_c, Y_c, z2y_c)
            end
        end
    end
    f_edd   = rws.f_edd
    h_edd   = rws.h_edd
    avchi   = rws.avchi
    chi_mom = rws.chi_mom
    g_out   = rws.g_out
    E_cmb   = Vector{Float64}(undef, ng)
    E_in_rad = Vector{Float64}(undef, ng)

    if lrad
        @inbounds for j in 1:nb, g in 1:ng
            Fθ[g, j] = θ * Fn[g, j] + (1.0 - θ) * old.F[g, j]
        end
    end

    dx_dt    = rws.dx_dt
    Λ_line   = rws.Λ_line
    nH_z     = rws.nH_z
    fill!(Λ_line, zero(T))
    fill!(nH_z, zero(T))
    if lchem
        _eval_chem_rad_block!(dx_dt, Λ_line, nH_z, N_H2_col, chi_m, kap_P, kap_E, emiss, sig_s_m, X_z, Y_z,
                              rθ, dθ, Tθ, Eθ, xθ, cfg, ng, ns, lrad;
                              Yθ = has_nuc ? Yθ : nothing,
                              freeze_nonlocal, cr_trips_in = reuse_cr ? rws.cr_trips : nothing,
                              N_col_H = N_col_H_θ_vec, N_col_He1 = N_col_He1_θ_vec, N_col_He2 = N_col_He2_θ_vec,
                              lcache, diag_out)
    end

    # Single-pass implicit nuclear rates (feeds BOTH Y_nuc Newton rows AND src_nuc in gas energy row!)
    Ydot_z  = rws.Ydot_z
    eps_n_z = rws.eps_n_z
    fill!(eps_n_z, zero(T))
    proc_z  = diag_out === nothing ? nothing : zeros(Float64, 9, nz)   # sink: ε_nuc by process (NucNet `proc_out`)
    if lnuc
        titan_pfor(nz) do k
            if pval(Tθ[k]) < 1.0e5
                @inbounds for i in 1:ny
                    Ydot_z[i, k] = zero(T)
                end
                eps_n_z[k] = zero(T)
                return
            end
            Yθk = view(Yθ, :, k)
            if T <: ForwardDiff.Dual && proc_z === nothing && _no_partials(dθ[k]) && _no_partials(Tθ[k]) && _const_in(Yθk)
                ent = lcache === nothing ? nothing : lcache.entries[k]
                nuckey = _get_key_buf()
                _key_push!(nuckey, dθ[k]); _key_push!(nuckey, Tθ[k]); _key_push!(nuckey, Yθk)
                if ent !== nothing && ent.nuc_owner === cfg && ent.nuc_key == nuckey && ent.nuc_val !== nothing
                    Yd_f, ep_f = ent.nuc_val::Tuple{Vector{Float64},Float64}
                else
                    nuckey_saved = ent === nothing ? nuckey : copy(nuckey)
                    Yd_f = Vector{Float64}(undef, ny)
                    Yf = Float64[pval(y) for y in Yθk]
                    ep_f, _ = network_rates!(Yd_f, Float64(pval(dθ[k])), Float64(pval(Tθ[k])), Yf)
                    if ent !== nothing && isfinite(ep_f) && all(isfinite, Yd_f)
                        ent.nuc_key = nuckey_saved; ent.nuc_owner = cfg; ent.nuc_val = (Yd_f, ep_f)
                    end
                end
                @inbounds for i in 1:ny; Ydot_z[i, k] = convert(T, Yd_f[i]); end
                eps_n_z[k] = convert(T, ep_f)
            else
                εk, _ = network_rates!(view(Ydot_z, :, k), dθ[k], Tθ[k], Yθk;
                                       proc_out = proc_z === nothing ? nothing : view(proc_z, :, k))
                eps_n_z[k] = εk
            end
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
                Yk = view(Yθ, :, k)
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

        if freeze_nonlocal
            r_f = Float64[value(rθ[j]) for j in 1:nb]
            chi_vf_m = Matrix{Float64}(undef, nz, ng)
            sf_gf_m  = Matrix{Float64}(undef, nz, ng)
            @inbounds for g in 1:ng, k in 1:nz
                χk = value(chi_m[g, k])
                chi_vf_m[k, g] = value(dθ[k]) * χk
                sig_s = value(sig_s_m[g, k])
                sf_gf_m[k, g] = vef_source(value(emiss[g, k]), value(kap_P[g, k]), sig_s, value(Eθ[g, k]), value(dθ[k]), value(Tθ[k]))
            end
            vkey = (r_f, chi_vf_m, sf_gf_m, copy(E_cmb), copy(E_in_rad), bc.rad_inner == :reflect, sph)
            f_ef, h_ef, g_of = if lcache !== nothing && lcache.vef_key !== nothing &&
                                  (lcache.vef_key::typeof(vkey)) == vkey && lcache.vef_val !== nothing
                lcache.vef_val::Tuple{Matrix{Float64},Matrix{Float64},Vector{Float64}}
            else
                f_new = Matrix{Float64}(undef, ng, nz)
                h_new = Matrix{Float64}(undef, ng, nb)
                g_new = Vector{Float64}(undef, ng)
                titan_pfor(ng) do g
                    f_colf = Vector{Float64}(undef, nz)
                    h_colf = Vector{Float64}(undef, nb)
                    I_out_f = E_cmb[g] * C_LIGHT / (4.0 * π)
                    I_in_f  = E_in_rad[g] * C_LIGHT / (4.0 * π)
                    res_vef = bezier_eddfac!(f_colf, h_colf, r_f, view(chi_vf_m, :, g), view(sf_gf_m, :, g);
                                             I_in = I_in_f, I_out = I_out_f,
                                             inner_reflect = (bc.rad_inner == :reflect),
                                             spherical = sph)
                    g_new[g] = res_vef.g_out
                    @inbounds for k in 1:nz; f_new[g, k] = f_colf[k]; end
                    @inbounds for j in 1:nb; h_new[g, j] = h_colf[j]; end
                end
                if lcache !== nothing && all(isfinite, f_new) && all(isfinite, h_new) && all(isfinite, g_new)
                    lcache.vef_key = vkey
                    lcache.vef_val = (f_new, h_new, g_new)
                end
                (f_new, h_new, g_new)
            end
            @inbounds for g in 1:ng
                g_out[g] = T(g_of[g])
                for k in 1:nz; f_edd[g, k] = T(f_ef[g, k]); end
                for j in 1:nb; h_edd[g, j] = T(h_ef[g, j]); end
            end
        else
            titan_pfor(ng) do g
                chi_vol = Vector{T}(undef, nz)
                sf_g    = Vector{T}(undef, nz)
                f_col   = Vector{T}(undef, nz)
                h_col   = Vector{T}(undef, nb)
                I_out_f = E_cmb[g] * C_LIGHT / (4.0 * π)
                I_in_f  = E_in_rad[g] * C_LIGHT / (4.0 * π)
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
                @inbounds for k in 1:nz; f_edd[g, k] = f_col[k]; end
                @inbounds for j in 1:nb; h_edd[g, j] = h_col[j]; end
            end
        end
        @inbounds for g in 1:ng
            avchi[g, 1]   = chi_m[g, 1]
            avchi[g, nb]  = chi_m[g, nz]
            chi_mom[g, 1]  = avchi[g, 1]
            chi_mom[g, nb] = avchi[g, nb]
            for j in 2:nz
                avchi[g, j] = interface_chi(chi_m[g, j - 1], chi_m[g, j],
                                            dmθ[j - 1], dmθ[j], Aθ[j], cfg.radiation.slab_flux)
                chi_mom[g, j] = avchi[g, j]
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
    F_conv = rws.F_conv; fill!(F_conv, zero(T))
    Q_gas  = rws.Q_gas;  fill!(Q_gas,  zero(T))
    R_tdc  = rws.R_tdc;  fill!(R_tdc,  zero(T))
    D_if   = rws.D_if;   fill!(D_if,   zero(T))
    if ltdc
        nuc_pre_θ = nuc_pre_in !== nothing ? nuc_pre_in[2] : nothing
        _eval_tdc_block!(F_conv, Q_gas, R_tdc, D_if,
                         rθ, rcθ, Azθ, Aθ, mθ, uθ, dθ, Tθ, pθ, eθ,
                         dmn, old.dm, dmdt, wn, wθ, old.w, Ptθ,
                         chi_m, kcond, lcond, Eθ, xθ, Yθ, N_H2_col,
                         st, cfg, lte_tab, tdc_par, dt, ng, ns, lnuc ? ny : 0,
                         sph, lrad, lchem, has_nuc, bc.ext_halo;
                         nuc_pre_θ = nuc_pre_θ, lcache = lcache, freeze_nonlocal, lresp_mode,
                         N_out_H = rws.N_out_H_θ, N_out_He1 = rws.N_out_He1_θ, N_out_He2 = rws.N_out_He2_θ,
                         F_out = tdc_F_out, diag_out, rws)
        _sink!(diag_out, :F_conv, F_conv); _sink!(diag_out, :Q_gas, Q_gas); _sink!(diag_out, :D_if, D_if)
    elseif diag_out !== nothing
        # Populate `:kapR` diagnostic sink even when `convection.enabled = false` so ExplorerFrame optical-depth/photosphere fields work
        kapR_diag = fill(NaN, nz)
        if lrad
            if ng == 1
                @inbounds for k in 1:nz; kapR_diag[k] = Float64(pval(chi_m[1, k])); end
            else
                w_ross_d = Vector{Float64}(undef, ng)
                @inbounds for k in 1:nz
                    planck_dB_group_fracs!(w_ross_d, Float64(pval(Tθ[k])), ng, cfg.radiation.edges_ev)
                    inv_kR = 0.0; w_sum = 0.0
                    for g in 1:ng
                        inv_kR += w_ross_d[g] / Float64(pval(chi_m[g, k]))
                        w_sum  += w_ross_d[g]
                    end
                    kapR_diag[k] = w_sum / inv_kR
                end
            end
        else
            @inbounds for k in 1:nz
                Yk = lnuc ? view(Yθ, :, k) : (has_nuc ? view(st.Y_nuc, :, k) : nothing)
                χk, _, _ = eval_opacity(dθ[k], Tθ[k], cfg; Y_nuc = Yk)
                kapR_diag[k] = Float64(pval(χk))
            end
        end
        _sink!(diag_out, :kapR, kapR_diag)
    end

    # Precompute interface turbulent mixing conductance C_mix[j] = A_j * ρ_j * D_if[j] / Δr_c [g s⁻¹]
    C_mix = rws.C_mix; fill!(C_mix, zero(T))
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
        elseif cfg.mesh.mode in (:prescribed, :adaptive)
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
    F_cond = rws.F_cond; fill!(F_cond, zero(T))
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

        # In optically thick LTE zones (`sc.rad_therm[k] == true`), row `L.it` represents total
        # matter + radiation thermal energy `R_gas + ∑_g R_{E_g}`, cancelling `-rad_xch + ∑_g xch_g ≡ 0`
        # analytically before Float64 addition so `Δm c_V T / dt` retains full 53-bit mantissa precision
        # even when `|∂rad_xch/∂T| / (Δm c_V T / dt) > 10¹⁶` on KH / nuclear evolution timescales.
        use_rad_therm = lrad && k <= length(sc.rad_therm) && sc.rad_therm[k]
        rad_xch = zero(T)
        if lrad
            if !use_rad_therm
                for g in 1:ng
                    rad_xch += (C_LIGHT * kap_E[g, k] * Eθ[g, k] - emiss[g, k]) * dmθ[k] -
                               Λ_line[g, k] * dVθ[k]
                end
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
        Eg_row  = rws.row_z
        E_adv_f = rws.row_f1
        qs_f    = rws.row_f2
        for g in 1:ng
            ie = idx_E(L, g)
            iF = idx_F(L, g)
            @inbounds for k in 1:nz
                Eg_row[k] = Eθ[g, k]
            end
            @inbounds for j in 2:nz
                qs_f[j] = vefq(f_edd[g, j - 1], f_edd[g, j], rθ[j - 1], rθ[j], rθ[j + 1], sph)
            end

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

            # Compatible interior interface radiation pressure fE_face[j] conjugate to R_mom_rad's
            # A_j * (qs * f_j E_j - f_{j-1} E_{j-1} / qs) + M_j * avchi_j * F_j / c:
            # eliminates parasitic neighbor-zone E_{j±1} leakage in wk = div(A u fE) + u·(χ F / c)
            # across graded spherical radiation shocks (making diffusion-limit P_rad dV/dt strictly
            # zone-local and positivity-preserving) while telescoping identically in EnergyLedger.
            @inbounds for k in 1:nz
                off = (k - 1) * neqn
                fE_lo = if k == 1
                    f_edd[g, 1] * Eθ[g, 1]
                else
                    (dmθ[k] * (f_edd[g, k - 1] * Eθ[g, k - 1] / qs_f[k]) +
                     dmθ[k - 1] * (qs_f[k] * f_edd[g, k] * Eθ[g, k])) / (dmθ[k - 1] + dmθ[k])
                end
                fE_hi = if k == nz
                    f_edd[g, nz] * Eθ[g, nz]
                else
                    kp = k + 1
                    (dmθ[kp] * (f_edd[g, k] * Eθ[g, k] / qs_f[kp]) +
                     dmθ[k] * (qs_f[kp] * f_edd[g, kp] * Eθ[g, kp])) / (dmθ[k] + dmθ[kp])
                end

                wk = Aθ[k + 1] * uθ[k + 1] * fE_hi - Aθ[k] * uθ[k] * fE_lo
                if k > 1
                    wk += 0.5 * dmθ[k] * uθ[k] * chi_mom[g, k] * Fθ[g, k] / C_LIGHT
                end
                if k < nz || bc.outer_kind in (:free, :constant_p)
                    wk += 0.5 * dmθ[k] * uθ[k + 1] * chi_mom[g, k + 1] * Fθ[g, k + 1] / C_LIGHT
                end

                xch_g = (C_LIGHT * kap_E[g, k] * Eθ[g, k] - emiss[g, k]) * dmθ[k] -
                        Λ_line[g, k] * dVθ[k]

                rad_tr_g = (En[g, k] * dVn[k] - old.E_vol[g, k]) / dt +
                           (Aθ[k + 1] * Fθ[g, k + 1] - Aθ[k] * Fθ[g, k]) +
                           (E_adv_f[k + 1] - E_adv_f[k]) +
                           wk

                R[off + ie] = rad_tr_g + xch_g
                if k <= length(sc.rad_therm) && sc.rad_therm[k]
                    R[off + L.it] += rad_tr_g
                end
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

                qs = qs_f[j]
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
        xs_row = rws.row_z
        xf_row = rws.row_f1
        fm_row = rws.row_f2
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
            xf_row[nb] = (bc.outer_kind == :inflow && value(ur[nb]) < 0.0 && bc.x_outer !== nothing && s <= length(bc.x_outer)) ?
                         T(bc.x_outer[s]) : xs_row[nz]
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
        Ys_row = rws.row_z
        Yf_row = rws.row_f1
        fm_row = rws.row_f2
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
            Yf_row[nb] = (bc.outer_kind == :inflow && value(ur[nb]) < 0.0 && bc.Y_outer !== nothing && i <= length(bc.Y_outer)) ?
                         T(bc.Y_outer[i]) : Ys_row[nz]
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
        @inbounds for i in 1:ny
            for k in 1:nz
                Ys_row[k] = Yθ_loc[i, k]
            end
            Yf_row[1] = Ys_row[1]
            fm_row[1] = 0.0
            for j in 2:nz
                Yf_row[j] = is_lag ? 0.0 : vanleer_face(Ys_row, rθ, rcθ, ur[j], j, nz)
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

    # Precompute fixed transport tridiagonal coefficients (`sub_s`, `diag_s`, `sup_s`)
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
    J_nuc = zeros(Float64, ny, ny)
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
                for j in 1:ny
                    for i in 1:ny
                        A_k[i, j] -= fac_n * ForwardDiff.partials(Yd_du[i], j)
                    end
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
