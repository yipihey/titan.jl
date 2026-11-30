"""
Clean implicit 1D ALE radiation-hydrodynamics residual evaluator for Titan.jl v2.

Phase 2 capabilities wired cleanly with zero global state and zero ENV switches:
- Strictly positive unknowns `(ρ, T, E_g)` via exponential / `posmap` coordinates.
- Unified EOS dispatch (`:ideal` or `:free_energy` via `FreeEnergyEOS` + `LteCache`),
  supporting arbitrary primordial `(X, Y)` and full 19-isotope `NucNet` cores (`e±` pairs!).
- Opacity dispatch (`:constant`, `:powerlaw`, `:high_t`, `:stellar_z0`).
- Implicit nuclear heating (`NucNet.eps_nuc`) and Itoh+96 thermal neutrino cooling (`Neutrinos.eps_nu`).
- Implicit Time-Dependent Convection (`TDC`) with `C∞` smoothed Fischer–Burmeister
  complementarity, `FreeEnergyEOS` linear-response thermodynamics, turbulent pressure `P_turb`,
  convective enthalpy flux `F_conv`, and exact telescoping gas–turbulence exchange `Q_gas`.
- Compatible internal-energy gas row (`ECOMPAT`) + lab-frame radiation energy rows
  in ALL radiation groups `g = 1 .. ngroups`, guaranteeing machine-precision total
  energy conservation.
"""
module Residuals

using ForwardDiff: value
using ..Constants: C_LIGHT, K_BOLTZ, M_H, M_HE, A_RAD, SIGMA_SB, N_AVOG
using ..Config: TitanConfig
using ..State: SimState, SimWorkspace
using ..MeshMotion: is_spherical, face_area, zone_volume, vanleer_face, upwind_face
using ..Gravity: grav_accel
using ..BezierVEF: bezier_eddfac!
using ..MultigroupRad: planck_group_fracs!, vefq, interface_chi, flux_tie_weight
using ..FermiDirac: pval, electron_pe_derivs
using ..FreeEnergyEOS: eos_full_ion_nuc, thermo_from_up
using ..LteCache: LTETable, get_lte_table, lte_eos, lte_eos_table_derivs
using ..NucNet: NS as NNUC_NS, ZZ as NUC_ZZ, AA as NUC_AA, I_P, I_HE4,
                ye_of, z2y_of, eps_nuc
using ..Neutrinos: eps_nu
using ..HighTOpacity: high_t_kappas, stellar_z0_kappas
using ..TDC: TDCPar, TDCGeom, TDCBack, fb_smooth, blob_sup, tdc_ay, tdc_flux,
             tdc_pturb, tdc_F!, tdc_exchange, tdc_gas_exchange
using ..LinearResponse: fe_conv_thermo

"""Explicit boundary-condition specification (no global COMMON BC flags)."""
Base.@kwdef struct BoundarySpec
    inner_kind::Symbol   = :wall      # :wall, :piston, :inflow
    outer_kind::Symbol   = :wall      # :wall, :free, :inflow, :constant_p
    u_inner::Float64     = 0.0        # piston / inflow velocity at j = 1 [cm s⁻¹]
    u_outer::Float64     = 0.0        # inflow velocity at j = nz + 1 [cm s⁻¹]
    rho_outer::Float64   = 0.0        # inflow density at outer boundary [g cm⁻³]
    T_outer::Float64     = 0.0        # inflow temperature at outer boundary [K]
    p_outer::Float64     = 0.0        # external pressure for :free / :constant_p
    rad_inner::Symbol    = :reflect   # :reflect (F = 0) or :incident
    rad_outer::Symbol    = :cmb       # :cmb (F = c g_out (E - E_cmb)), :reflect (F = 0), :marshak
    T_rad_inner::Float64 = 0.0        # incident temperature at inner boundary if :incident
    T_rad_outer::Float64 = -1.0       # if < 0, uses cfg.radiation.t_cmb
end

"""Equation index layout within each block `b ∈ 1 .. nz + 1`."""
struct EqLayout
    neqn::Int
    ng::Int
    ir::Int
    im::Int
    iu::Int
    id::Int
    it::Int
    iE0::Int   # group g energy is iE0 + 2g - 1
    iF0::Int   # group g flux   is iF0 + 2g
    iw::Int    # TDC turbulent velocity w (0 if convection disabled)
end

function EqLayout(cfg::TitanConfig)
    ng = cfg.radiation.enabled ? cfg.radiation.ngroups : 0
    n  = 5 + 2 * ng
    iw = 0
    if cfg.convection.enabled
        n += 1
        iw = n
    end
    return EqLayout(n, ng, 1, 2, 3, 4, 5, 5, 5, iw)
end

@inline idx_E(L::EqLayout, g::Int) = L.iE0 + 2 * g - 1
@inline idx_F(L::EqLayout, g::Int) = L.iE0 + 2 * g

"""Dimensionless column scales for the Newton correction vector `δ` (length `neqn * (nz + 1)`)."""
struct NewtonScales
    s_r::Vector{Float64}
    s_m::Vector{Float64}
    s_u::Vector{Float64}
    s_F::Matrix{Float64}
    s_w::Vector{Float64}
end

# --- Unified EOS & Opacity dispatch ---------------------------------------------------------------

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

@inline _smoother5(x) = (x = clamp(x, zero(x), one(x)); x * x * x * (10.0 - 15.0 * x + 6.0 * x * x))

@inline function _use_nuc_full_ion(Y_col::Union{Nothing,AbstractVector}, cfg::TitanConfig)
    Y_col === nothing && return false
    length(Y_col) == NNUC_NS || return false
    Xh = NUC_AA[I_P] * Y_col[I_P] + NUC_AA[2] * Y_col[2]
    Xhe = NUC_AA[I_HE4] * Y_col[I_HE4] + NUC_AA[3] * Y_col[3]
    # Use direct eos_full_ion_nuc whenever heavy metals Z > 1e-4 are present
    return (1.0 - Xh - Xhe) > 1e-4
end

"""
Unified EOS returning `(p [dyn cm⁻²], e_int [erg g⁻¹], cs_est [cm s⁻¹])`.
Dispatches cleanly between `:ideal` and `:free_energy` (`FreeEnergyEOS` + `LteCache`).
"""
function eval_eos(rho, Tgas, cfg::TitanConfig;
                  Y_nuc::Union{Nothing,AbstractVector} = nothing,
                  lte_tab::Union{Nothing,LTETable} = nothing)
    if cfg.microphysics.eos == :ideal
        return ideal_eos(rho, Tgas, cfg)
    end
    # :free_energy
    has_nuc = Y_nuc !== nothing && length(Y_nuc) == NNUC_NS
    if has_nuc && _use_nuc_full_ion(Y_nuc, cfg)
        u, p = eos_full_ion_nuc(rho, Tgas, Y_nuc, NUC_ZZ, NUC_AA)
        cs = sqrt(max((5.0 / 3.0) * p / rho, 1e-20))
        return (p, u, cs)
    end
    tab = lte_tab === nothing ? get_lte_table(cfg.microphysics.x_primordial, cfg.microphysics.y_primordial, 0.0) : lte_tab
    if has_nuc
        lT  = log10(Tgas)
        lTv = pval(lT)
        if lTv >= 6.1
            u, p = eos_full_ion_nuc(rho, Tgas, Y_nuc, NUC_ZZ, NUC_AA)
        elseif lTv <= 5.7
            u, p = lte_eos(tab, rho, Tgas)
        else
            w = _smoother5((lT - 5.7) / 0.4)
            u1, p1 = lte_eos(tab, rho, Tgas)
            u2, p2 = eos_full_ion_nuc(rho, Tgas, Y_nuc, NUC_ZZ, NUC_AA)
            u = (1.0 - w) * u1 + w * u2
            p = (1.0 - w) * p1 + w * p2
        end
    else
        u, p = lte_eos(tab, rho, Tgas)
    end
    cs = sqrt(max((5.0 / 3.0) * p / rho, 1e-20))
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

"""Constant/power-law mass opacity `(chi_R, kappa_P, kappa_E)` [cm² g⁻¹] (kept for Phase 1 compatibility)."""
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
        # If heavy-element core (Z > 1e-3), use analytic arbitrary-composition high_t_kappas
        if (1.0 - X - Yhe) > 1e-3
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
    # Skip building H/He table if every zone is a pure metal core
    if st.nnuc == NNUC_NS && _use_nuc_full_ion(view(st.Y_nuc, :, 1), cfg)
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
        _, _, cs[k] = eval_eos(st.rho[k], st.T[k], cfg; Y_nuc = Yk, lte_tab)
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
        for g in 1:ng
            Eg_j = j == 1 ? st.E[g, 1] : (j == nz + 1 ? st.E[g, nz] : 0.5 * (st.E[g, j - 1] + st.E[g, j]))
            s_F[g, j] = max(abs(st.F[g, j]), C_LIGHT * max(Eg_j, 1e-40))
        end
    end
    return NewtonScales(s_r, s_m, s_u, s_F, s_w)
end

"""C² strictly positive map: `1 + δ + 0.5 δ (δ / (1 + δ))` for `δ ≥ 0`, `exp(δ)` for `δ < 0`."""
@inline posmap(δ) = value(δ) >= 0.0 ? (one(δ) + δ + 0.5 * δ * (δ / (one(δ) + δ))) : exp(δ)

"""Apply dimensionless Newton step `α * δ` to `st` in place (positivity-preserving by construction)."""
function apply_update!(st::SimState, δ::AbstractVector{Float64}, sc::NewtonScales,
                       L::EqLayout; α::Float64 = 1.0)
    nz   = st.nz
    ng   = L.ng
    neqn = L.neqn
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
                st.E[g, j] *= posmap(α * δ[off + idx_E(L, g)])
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
    P_turb::Vector{Float64}        # old turbulent pressure per zone
    E_vol::Matrix{Float64}         # conserved old radiation energy (E_g dV)*
    F::Matrix{Float64}
    rho::Vector{Float64}
    T::Vector{Float64}
    E::Matrix{Float64}
    kstar::Vector{Float64}         # TR-BDF2 BDF2 kinetic-energy compatibility correction [erg]
end

function build_old_stage(st::SimState, cfg::TitanConfig; kstar::Vector{Float64} = zeros(Float64, st.nz))
    nz  = st.nz
    ng  = st.ngroups
    sph = is_spherical(cfg.mesh)
    lte_tab = _lte_tab_for(cfg, st)
    par = _tdc_par(cfg)

    dV     = Vector{Float64}(undef, nz)
    dm     = Vector{Float64}(undef, nz)
    e_int  = Vector{Float64}(undef, nz)
    P_turb = zeros(Float64, nz)
    E_vol  = Matrix{Float64}(undef, ng, nz)
    for k in 1:nz
        dV[k] = zone_volume(st.r[k], st.r[k + 1], sph)
        dm[k] = st.rho[k] * dV[k]
        Yk = st.nnuc == NNUC_NS ? view(st.Y_nuc, :, k) : nothing
        _, e_int[k], _ = eval_eos(st.rho[k], st.T[k], cfg; Y_nuc = Yk, lte_tab)
        if cfg.convection.enabled
            P_turb[k] = tdc_pturb(st.w[k], st.w[k + 1], st.rho[k], par)
        end
        for g in 1:ng
            E_vol[g, k] = st.E[g, k] * dV[k]
        end
    end
    return OldStageData(
        copy(st.r), copy(st.m), copy(st.u), copy(st.w),
        dV, dm, e_int, P_turb, E_vol, copy(st.F),
        copy(st.rho), copy(st.T), copy(st.E),
        copy(kstar),
    )
end

"""Compute zone thermodynamic derivatives `(Γ₁, δ, c_P, P_tot, c_s)` 100% analytically (zero FD, zero nested AD)."""
function _zone_conv_thermo(rho, Tgas, cfg::TitanConfig, Yk, lte_tab::Union{Nothing,LTETable}, lrad::Bool)
    if cfg.microphysics.eos == :ideal
        p, e, _ = ideal_eos(rho, Tgas, cfg)
        dP_dρ = p / rho
        dP_dT = p / Tgas
        de_dρ = zero(p / rho)
        de_dT = e / Tgas
    elseif lte_tab !== nothing && !(Yk !== nothing && _use_nuc_full_ion(Yk, cfg)) &&
           pval(log10(Tgas)) <= 6.25 && pval(log10(rho)) <= 1.45
        e, p, de_dρ, de_dT, dP_dρ, dP_dT = lte_eos_table_derivs(lte_tab, rho, Tgas)
    else
        # Exact analytical fully-ionized ions + relativistic Fermi–Dirac e± pairs (zero FD, zero nested AD!)
        Ye, _, X, Yhe = comp_moments(cfg, Yk)
        ν_ion = if Yk !== nothing && length(Yk) == NNUC_NS
            s = zero(Float64)
            @inbounds for i in 1:NNUC_NS; s += Yk[i]; end
            s * N_AVOG
        else
            X / M_H + Yhe / M_HE
        end
        ν_e = Ye * N_AVOG
        ne  = rho * ν_e
        kT  = K_BOLTZ * Tgas
        Pe, Ee, dPe_dne, dPe_dT, dEe_dne, dEe_dT = electron_pe_derivs(ne, Tgas; pairs = true)
        p     = rho * ν_ion * kT + Pe
        e     = 1.5 * ν_ion * kT + Ee / rho
        dP_dρ = ν_ion * kT + ν_e * dPe_dne
        dP_dT = rho * ν_ion * K_BOLTZ + dPe_dT
        de_dρ = (ν_e * dEe_dne - Ee / rho) / rho
        de_dT = 1.5 * ν_ion * K_BOLTZ + dEe_dT / rho
    end
    P_tot = lrad ? (p + A_RAD * Tgas^4 / 3.0) : p
    PT    = lrad ? (dP_dT + (4.0 / 3.0) * A_RAD * Tgas^3) : dP_dT
    eρ    = lrad ? (de_dρ - A_RAD * Tgas^4 / (rho * rho)) : de_dρ
    eT    = lrad ? (de_dT + 4.0 * A_RAD * Tgas^3 / rho) : de_dT
    χρ  = rho * dP_dρ / P_tot
    χT  = Tgas * PT / P_tot
    δ   = χT / χρ
    cP  = eT - (eρ - P_tot / (rho * rho)) * PT / dP_dρ
    ∇ad = (P_tot * δ) / (Tgas * rho * cP)
    α   = 1.0 / χρ
    Γ1  = 1.0 / (α - δ * ∇ad)
    cs  = sqrt(max(Γ1 * P_tot / rho, zero(P_tot / rho)))
    return (Γ1, δ, cP, P_tot, cs)
end

@noinline function _eval_tdc_block!(F_conv::Vector{T}, Q_gas::Vector{T}, R_tdc::Vector{T},
                                    rθ::Vector{T}, rcθ::Vector{T}, Azθ::Vector{T}, Aθ::Vector{T},
                                    mθ::Vector{T}, uθ::Vector{T}, dθ::Vector{T}, Tθ::Vector{T}, eθ::Vector{T},
                                    dmn::Vector{T}, dm_old::Vector{Float64}, dmdt::Vector{T},
                                    wn::Vector{T}, wθ::Vector{T}, w_old::Vector{Float64}, Ptθ::Vector{T},
                                    chi_m::Matrix{T}, st::SimState, cfg::TitanConfig,
                                    lte_tab::Union{Nothing,LTETable}, tdc_par::TDCPar,
                                    dt::Float64, sph::Bool, lrad::Bool, has_nuc::Bool) where {T<:Real}
    nz = st.nz
    nb = nz + 1
    gam1_z = Vector{T}(undef, nz)
    del_z  = Vector{T}(undef, nz)
    cp_z   = Vector{T}(undef, nz)
    Ptot_z = Vector{T}(undef, nz)
    cs_z   = Vector{T}(undef, nz)
    kap_z  = Vector{T}(undef, nz)
    @inbounds for k in 1:nz
        Yk = has_nuc ? view(st.Y_nuc, :, k) : nothing
        g1k, dk, cpk, Pk, csk = _zone_conv_thermo(dθ[k], Tθ[k], cfg, Yk, lte_tab, lrad)
        gam1_z[k] = g1k
        del_z[k]  = dk
        cp_z[k]   = cpk
        Ptot_z[k] = Pk
        cs_z[k]   = csk
        if lrad
            kap_z[k] = chi_m[1, k]
        else
            χk, _, _ = eval_opacity(dθ[k], Tθ[k], cfg; Y_nuc = Yk)
            kap_z[k] = χk
        end
    end

    a_if   = zeros(T, nb)
    U_if   = zeros(T, nb)
    sup_if = zeros(T, nb)
    ell_if = zeros(T, nb)
    eps_if = zeros(T, nb)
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

        g_raw  = grav_accel(rθ[j], mθ[j], rho_j, P_j, 0.5 * (eθ[j - 1] + eθ[j]), cfg.hydro.gravity, sph)
        g_eff  = sqrt(g_raw * g_raw + 1e-20)
        HP_raw = P_j / (rho_j * g_eff)
        HP_j   = sph ? (HP_raw * rθ[j] / (HP_raw + rθ[j])) : HP_raw
        ell_j  = cfg.convection.alpha_mlt * HP_j
        ell_if[j] = ell_j

        ΔlnP    = log(Ptot_z[j] / Ptot_z[j - 1])
        Δlnρ    = log(dθ[j] / dθ[j - 1])
        ΔlnP_hs = max(drc / HP_j, 1e-12)
        sup_j, _ = blob_sup(ΔlnP, Δlnρ, gam1_j, del_j, ΔlnP_hs)
        a_j, U_j = tdc_ay(ell_j, g_eff, del_j, HP_j, cp_j, rho_j, kap_j, T_j)
        a_if[j]   = a_j
        U_if[j]   = U_j
        sup_if[j] = sup_j
        eps_if[j] = cfg.convection.fb_eps * cs_j
        F_conv[j] = tdc_flux(wθ[j], a_j, U_j, sup_j, ell_j, rho_j, cp_j, T_j, HP_j, tdc_par)
    end

    ell_z = Vector{T}(undef, nz)
    @inbounds for k in 1:nz
        if k == 1
            ell_z[k] = nz >= 2 ? ell_if[2] : (rθ[2] - rθ[1])
        elseif k == nz
            ell_z[k] = ell_if[nz]
        else
            ell_z[k] = 0.5 * (ell_if[k] + ell_if[k + 1])
        end
    end

    dVdt  = [Aθ[k + 1] * uθ[k + 1] - Aθ[k] * uθ[k] for k in 1:nz]
    G_tdc = TDCGeom(nz, rθ, Azθ, dmn, dm_old, dmdt, dVdt)
    B_tdc = TDCBack(a_if, U_if, sup_if, ell_if, dθ, ell_z)
    F_tdc = Vector{T}(undef, nb)
    tdc_F!(F_tdc, wn, w_old, G_tdc, B_tdc, dt, tdc_par)
    R_tdc[1]  = wn[1]
    R_tdc[nb] = wn[nb]
    @inbounds for j in 2:nz
        R_tdc[j] = fb_smooth(wn[j], F_tdc[j], eps_if[j])
    end
    Q_tdc, _ = tdc_exchange(wn, w_old, G_tdc, B_tdc, dt, tdc_par; Ptc = Ptθ)
    Q_gas .= tdc_gas_exchange(Q_tdc)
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
                   u_grid_prescribed::Union{Nothing,Vector{Float64}} = nothing) where {T<:Real}
    nz   = st.nz
    nb   = nz + 1
    ng   = L.ng
    neqn = L.neqn
    sph  = is_spherical(cfg.mesh)
    lrad = cfg.radiation.enabled && ng > 0
    ltdc = cfg.convection.enabled && L.iw > 0
    lte_tab = _lte_tab_for(cfg, st)
    has_nuc = st.nnuc == NNUC_NS

    # --- 1. Unpack trial state (strictly positive ρ, T, E_g) ---
    rn  = Vector{T}(undef, nb)
    mn  = Vector{T}(undef, nb)
    un  = Vector{T}(undef, nb)
    wn  = Vector{T}(undef, nb)
    dn  = Vector{T}(undef, nz)
    Tn  = Vector{T}(undef, nz)
    En  = Matrix{T}(undef, ng, nz)
    Fn  = Matrix{T}(undef, ng, nb)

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
    pn  = Vector{T}(undef, nz)
    en  = Vector{T}(undef, nz)
    pθ  = Vector{T}(undef, nz)
    eθ  = Vector{T}(undef, nz)
    csθ = Vector{T}(undef, nz)
    Ptθ = zeros(T, nz)
    tdc_par = _tdc_par(cfg)

    @inbounds for k in 1:nz
        dVn[k] = zone_volume(rn[k], rn[k + 1], sph)
        dVθ[k] = zone_volume(rθ[k], rθ[k + 1], sph)
        dmn[k] = dn[k] * dVn[k]
        dmθ[k] = θ * dmn[k] + (1.0 - θ) * old.dm[k]
        rcθ[k] = 0.5 * (rθ[k] + rθ[k + 1])
        Azθ[k] = face_area(rcθ[k], sph)
        dθ[k]  = θ * dn[k] + (1.0 - θ) * old.rho[k]
        Tθ[k]  = θ * Tn[k] + (1.0 - θ) * old.T[k]
        Yk = has_nuc ? view(st.Y_nuc, :, k) : nothing
        pn[k], en[k], _ = eval_eos(dn[k], Tn[k], cfg; Y_nuc = Yk, lte_tab)
        po, _, _        = eval_eos(old.rho[k], old.T[k], cfg; Y_nuc = Yk, lte_tab)
        pθ[k]           = θ * pn[k] + (1.0 - θ) * po
        eθ[k]           = θ * en[k] + (1.0 - θ) * old.e_int[k]
        _, _, csθ[k]    = eval_eos(dθ[k], Tθ[k], cfg; Y_nuc = Yk, lte_tab)
        if ltdc
            Pt_n   = tdc_pturb(wn[k], wn[k + 1], dn[k], tdc_par)
            Ptθ[k] = θ * Pt_n + (1.0 - θ) * old.P_turb[k]
        end
    end

    # --- 3. Artificial viscosity (von Neumann-Richtmyer, AV_TENSION=false, Second-Law exact) ---
    q_av = Vector{T}(undef, nz)
    cq = cfg.hydro.av_coeff
    cl = cfg.hydro.av_linear
    @inbounds for k in 1:nz
        div_u = Aθ[k + 1] * uθ[k + 1] - Aθ[k] * uθ[k]
        du    = uθ[k + 1] - uθ[k]
        if value(div_u) < 0.0 && value(du) < 0.0
            comp = -du
            q_av[k] = dθ[k] * (cq * comp * comp + cl * csθ[k] * comp)
        else
            q_av[k] = zero(T)
        end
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
        Y_out  = has_nuc ? view(st.Y_nuc, :, nz) : nothing
        _, e_in, _ = eval_eos(rho_in, bc.T_outer, cfg; Y_nuc = Y_out, lte_tab)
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

    # Zone-centred mass flux & 2nd-order van Leer upwinded velocity for momentum advection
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

    # --- 5. Radiation opacities, single Float/Dual Bézier VEF & interface closures ---
    Eθ    = Matrix{T}(undef, ng, nz)
    Fθ    = Matrix{T}(undef, ng, nb)
    chi_m = Matrix{T}(undef, ng, nz)
    kap_P = Matrix{T}(undef, ng, nz)
    kap_E = Matrix{T}(undef, ng, nz)
    emiss = Matrix{T}(undef, ng, nz)
    f_edd = Matrix{T}(undef, ng, nz)
    h_edd = Matrix{T}(undef, ng, nb)
    avchi = Matrix{T}(undef, ng, nb)
    g_out = Vector{T}(undef, ng)
    E_cmb = Vector{Float64}(undef, ng)
    E_in_rad = Vector{Float64}(undef, ng)

    if lrad
        E_RAD_FLOOR = 1e-200
        T_cmb = bc.T_rad_outer >= 0.0 ? bc.T_rad_outer : cfg.radiation.t_cmb
        b_cmb = Vector{Float64}(undef, ng)
        planck_group_fracs!(b_cmb, max(T_cmb, 1e-30), ng, cfg.radiation.edges_ev)
        b_in = Vector{Float64}(undef, ng)
        planck_group_fracs!(b_in, max(bc.T_rad_inner, 1e-30), ng, cfg.radiation.edges_ev)
        for g in 1:ng
            E_cmb[g]    = max(T_cmb > 0.0 ? A_RAD * T_cmb^4 * b_cmb[g] : 0.0, E_RAD_FLOOR)
            E_in_rad[g] = max(bc.T_rad_inner > 0.0 ? A_RAD * bc.T_rad_inner^4 * b_in[g] : 0.0, E_RAD_FLOOR)
        end

        b_g = Vector{T}(undef, ng)
        @inbounds for k in 1:nz
            planck_group_fracs!(b_g, Tθ[k], ng, cfg.radiation.edges_ev)
            Yk = has_nuc ? view(st.Y_nuc, :, k) : nothing
            χk, κPk, κEk = eval_opacity(dθ[k], Tθ[k], cfg; Y_nuc = Yk)
            Btot4pi = 4.0 * SIGMA_SB * Tθ[k]^4
            for g in 1:ng
                Eθ[g, k]    = θ * En[g, k] + (1.0 - θ) * old.E[g, k]
                chi_m[g, k] = χk
                kap_P[g, k] = κPk
                kap_E[g, k] = κEk
                emiss[g, k] = κPk * b_g[g] * Btot4pi + C_LIGHT * κEk * E_RAD_FLOOR
            end
        end
        @inbounds for j in 1:nb, g in 1:ng
            Fθ[g, j] = θ * Fn[g, j] + (1.0 - θ) * old.F[g, j]
        end

        chi_vol = Vector{T}(undef, nz)
        sf_g    = Vector{T}(undef, nz)
        f_col   = Vector{T}(undef, nz)
        h_col   = Vector{T}(undef, nb)
        for g in 1:ng
            @inbounds for k in 1:nz
                chi_vol[k] = dθ[k] * chi_m[g, k]
                sig_s = max(chi_m[g, k] - kap_P[g, k], zero(T))
                sf_g[k] = (emiss[g, k] + sig_s * C_LIGHT * Eθ[g, k]) / (4.0 * π * chi_m[g, k])
            end
            I_out_g = T(E_cmb[g] * C_LIGHT / (4.0 * π))
            I_in_g  = T(E_in_rad[g] * C_LIGHT / (4.0 * π))
            res_vef = bezier_eddfac!(f_col, h_col, rθ, chi_vol, sf_g;
                                     I_in = I_in_g, I_out = I_out_g,
                                     inner_reflect = (bc.rad_inner == :reflect),
                                     spherical = sph)
            g_out[g] = res_vef.g_out
            @inbounds for k in 1:nz
                f_edd[g, k] = f_col[k]
            end
            @inbounds for j in 1:nb
                h_edd[g, j] = h_col[j]
            end
            @inbounds begin
                avchi[g, 1]  = chi_m[g, 1]
                avchi[g, nb] = chi_m[g, nz]
                for j in 2:nz
                    avchi[g, j] = interface_chi(chi_m[g, j - 1], chi_m[g, j],
                                                dmθ[j - 1], dmθ[j], Aθ[j], cfg.radiation.slab_flux)
                end
            end
        end
    end

    # --- 5b. TDC Convection background, convective flux, exchange & smoothed FB rows ---
    F_conv = zeros(T, nb)
    Q_gas  = zeros(T, nz)
    R_tdc  = zeros(T, nb)
    if ltdc
        _eval_tdc_block!(F_conv, Q_gas, R_tdc, rθ, rcθ, Azθ, Aθ, mθ, uθ, dθ, Tθ, eθ,
                         dmn, old.dm, dmdt, wn, wθ, old.w, Ptθ, chi_m,
                         st, cfg, lte_tab, tdc_par, dt, sph, lrad, has_nuc)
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
        g_j = grav_accel(rθ[j], mθ[j], rho_f, P_tot, e_tot, cfg.hydro.gravity, sph)

        rad_frc = zero(T)
        if lrad
            for g in 1:ng
                rad_frc += avchi[g, j] * Fθ[g, j] / C_LIGHT
            end
        end

        p_eff_lo = pθ[j - 1] + Ptθ[j - 1]
        p_eff_hi = pθ[j]     + Ptθ[j]
        av_frc   = Aθ[j] * (q_av[j] - q_av[j - 1])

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
            g_b  = grav_accel(rθ[nb], mθ[nb], dθ[nz], pθ[nz] + Ptθ[nz], eθ[nz], cfg.hydro.gravity, sph)
            rad_frc = zero(T)
            if lrad
                for g in 1:ng
                    rad_frc += avchi[g, nb] * Fθ[g, nb] / C_LIGHT
                end
            end
            av_b = -Aθ[nb] * q_av[nz]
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
                rad_xch += (C_LIGHT * kap_E[g, k] * Eθ[g, k] - emiss[g, k]) * dmθ[k]
            end
        end

        # Implicit nuclear heating and thermal neutrino cooling
        src_nuc = zero(T)
        if cfg.microphysics.include_nucnet && has_nuc
            src_nuc = eps_nuc(dθ[k], Tθ[k], view(st.Y_nuc, :, k)) * dmθ[k]
        end
        src_nu = zero(T)
        if cfg.microphysics.include_neutrinos
            Yk = has_nuc ? view(st.Y_nuc, :, k) : nothing
            Ye_k, z2y_k, _, _ = comp_moments(cfg, Yk)
            src_nu = eps_nu(dθ[k], Tθ[k], Ye_k, z2y_k) * dmθ[k]
        end

        # Convective enthalpy flux divergence & exact telescoping turbulent-gas exchange
        conv_div = ltdc ? (Aθ[k + 1] * F_conv[k + 1] - Aθ[k] * F_conv[k]) : zero(T)
        turb_xch = ltdc ? Q_gas[k] : zero(T)

        R[off + L.it] = (mn_k * en[k] - mo_k * old.e_int[k]) / dt +
                        (dmdt[k + 1] * e_face[k + 1] - dmdt[k] * e_face[k]) +
                        (pθ[k] + q_av[k]) * (Aθ[k + 1] * uθ[k + 1] - Aθ[k] * uθ[k]) +
                        e_kin_t + e_kin_adv + old.kstar[k] / dt +
                        conv_div - turb_xch -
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
                    wk += 0.5 * dmθ[k] * uθ[k] * avchi[g, k] * Fθ[g, k] / C_LIGHT
                end
                if k < nz || bc.outer_kind in (:free, :constant_p)
                    wk += 0.5 * dmθ[k] * uθ[k + 1] * avchi[g, k + 1] * Fθ[g, k + 1] / C_LIGHT
                end

                xch_g = (C_LIGHT * kap_E[g, k] * Eθ[g, k] - emiss[g, k]) * dmθ[k]

                R[off + ie] = (En[g, k] * dVn[k] - old.E_vol[g, k]) / dt +
                              (Aθ[k + 1] * Fθ[g, k + 1] - Aθ[k] * Fθ[g, k]) +
                              (E_adv_f[k + 1] - E_adv_f[k]) +
                              wk + xch_g
            end
            R[(nb - 1) * neqn + ie] = δ[(nb - 1) * neqn + ie]

            if bc.rad_inner == :reflect || cfg.mesh.regular_centre
                R[iF] = Fn[g, 1]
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
                    E_up = value(h_edd[g, j]) >= 0.0 ? (Eθ[g, j - 1] - E_cmb[g]) : (Eθ[g, j] - E_cmb[g])
                    R_tie = Aθ[j] * (Fθ[g, j] / C_LIGHT - h_edd[g, j] * E_up)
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

    # 6g. TDC TURBULENT VELOCITY ROW (IW) for j = 1..nb
    if ltdc
        @inbounds for j in 1:nb
            off = (j - 1) * neqn
            R[off + L.iw] = R_tdc[j]
        end
    end

    return R
end

export BoundarySpec, EqLayout, idx_E, idx_F, NewtonScales, compute_scales, apply_update!,
       ideal_eos, eval_eos, comp_moments, phase1_opacity, eval_opacity,
       OldStageData, build_old_stage, residual!

end # module Residuals
