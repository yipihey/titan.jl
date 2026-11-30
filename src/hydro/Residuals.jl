"""
Clean implicit 1D ALE radiation-hydrodynamics residual evaluator for Titan.jl v2.

Features:
- Zero global state, zero Fortran ghost zones, zero ENV switches.
- Strictly positive unknowns `(ρ, T, E_g)` via exponential update coordinates `exp(δ)`.
- Δt-independent radiation flux scaling `s_F = max(|F|, c * E_face)`.
- Compatible internal-energy gas row (`ECOMPAT`) + lab-frame radiation energy rows
  in ALL radiation groups `g = 1 .. ngroups`, guaranteeing machine-precision total
  energy conservation.
- Single generic `Float64` / `ForwardDiff.Dual` Bézier VEF formal solution.
"""
module Residuals

using ForwardDiff: value
using ..Constants: C_LIGHT, K_BOLTZ, M_H, A_RAD, SIGMA_SB
using ..Config: TitanConfig
using ..State: SimState, SimWorkspace
using ..MeshMotion: is_spherical, face_area, zone_volume, vanleer_face, upwind_face
using ..Gravity: grav_accel
using ..BezierVEF: bezier_eddfac!
using ..MultigroupRad: planck_group_fracs!, vefq, interface_chi, flux_tie_weight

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
    iF0::Int   # group g flux   is iE0 + 2g
end

function EqLayout(cfg::TitanConfig)
    ng = cfg.radiation.enabled ? cfg.radiation.ngroups : 0
    neqn = 5 + 2 * ng
    return EqLayout(neqn, ng, 1, 2, 3, 4, 5, 5, 5)
end

@inline idx_E(L::EqLayout, g::Int) = L.iE0 + 2 * g - 1
@inline idx_F(L::EqLayout, g::Int) = L.iE0 + 2 * g

"""Dimensionless column scales for the Newton correction vector `δ` (length `neqn * (nz + 1)`)."""
struct NewtonScales
    s_r::Vector{Float64}
    s_m::Vector{Float64}
    s_u::Vector{Float64}
    s_F::Matrix{Float64}
end

function compute_scales(st::SimState, cfg::TitanConfig)
    nz = st.nz
    ng = st.ngroups
    s_r = Vector{Float64}(undef, nz + 1)
    s_m = Vector{Float64}(undef, nz + 1)
    s_u = Vector{Float64}(undef, nz + 1)
    s_F = Matrix{Float64}(undef, ng, nz + 1)

    r_span = max(st.r[nz + 1] - st.r[1], 1e-30)
    m_tot  = max(st.m[nz + 1] - st.m[1], 1e-30)

    # Ideal-gas sound speed estimate for velocity scaling
    γ = cfg.microphysics.gamma_ideal
    μ = cfg.microphysics.mu_ideal
    cs = Vector{Float64}(undef, nz)
    for k in 1:nz
        cs[k] = sqrt(max(γ * K_BOLTZ * st.T[k] / (μ * M_H), 1e-20))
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
        cs_j = j == 1 ? cs[1] : (j == nz + 1 ? cs[nz] : max(cs[j - 1], cs[j]))
        s_u[j] = max(abs(st.u[j]), cs_j, 1e-10)
        for g in 1:ng
            Eg_j = j == 1 ? st.E[g, 1] : (j == nz + 1 ? st.E[g, nz] : 0.5 * (st.E[g, j - 1] + st.E[g, j]))
            # Δt-independent radiation flux scale!
            s_F[g, j] = max(abs(st.F[g, j]), C_LIGHT * max(Eg_j, 1e-40))
        end
    end
    return NewtonScales(s_r, s_m, s_u, s_F)
end

"""C² strictly positive map: `1 + δ + 0.5 δ (δ / (1 + δ))` for `δ ≥ 0` (C² exact with `exp(δ)` at `δ = 0`,
overflow-free and asymptotically linear `~1.5 δ` for large positive Wien-tail jumps),
`exp(δ)` for `δ < 0` (strictly positive everywhere)."""
@inline posmap(δ) = value(δ) >= 0.0 ? (one(δ) + δ + 0.5 * δ * (δ / (one(δ) + δ))) : exp(δ)

"""Apply dimensionless Newton step `α * δ` to `st` in place (positivity-preserving by construction)."""
function apply_update!(st::SimState, δ::AbstractVector{Float64}, sc::NewtonScales,
                       L::EqLayout; α::Float64 = 1.0)
    nz = st.nz
    ng = L.ng
    neqn = L.neqn
    @inbounds for j in 1:(nz + 1)
        off = (j - 1) * neqn
        st.r[j] += α * sc.s_r[j] * δ[off + L.ir]
        st.m[j] += α * sc.s_m[j] * δ[off + L.im]
        st.u[j] += α * sc.s_u[j] * δ[off + L.iu]
        for g in 1:ng
            st.F[g, j] += α * sc.s_F[g, j] * δ[off + idx_F(L, g)]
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

"""Constant/power-law mass opacity `(chi_R, kappa_P, kappa_E)` [cm² g⁻¹] for Phase 1 RHD."""
@inline function phase1_opacity(rho, Tgas, cfg::TitanConfig)
    if cfg.microphysics.opacity == :constant
        χ = cfg.microphysics.kappa_const
        f_scat = cfg.microphysics.kappa_scat_frac
        κ = χ * (1.0 - f_scat)
        return (χ * one(rho), κ * one(rho), κ * one(rho))
    elseif cfg.microphysics.opacity == :powerlaw
        # Kramers-like power law fallback for testing
        κ = cfg.microphysics.kappa_const * rho * Tgas^(-3.5)
        return (κ, κ, κ)
    else
        χ = cfg.microphysics.kappa_const
        return (χ * one(rho), χ * one(rho), χ * one(rho))
    end
end

"""Old-state conserved quantities passed into `residual!` (supports both BE/θ and TR-BDF2 BDF2 stage)."""
struct OldStageData
    r::Vector{Float64}
    m::Vector{Float64}
    u::Vector{Float64}
    dV::Vector{Float64}
    dm::Vector{Float64}            # conserved old zone mass (ρ dV)*
    e_int::Vector{Float64}         # conserved old specific gas energy e*
    E_vol::Matrix{Float64}         # conserved old radiation energy (E_g dV)*
    F::Matrix{Float64}
    rho::Vector{Float64}
    T::Vector{Float64}
    E::Matrix{Float64}
    kstar::Vector{Float64}         # TR-BDF2 BDF2 kinetic-energy compatibility correction [erg]
end

function build_old_stage(st::SimState, cfg::TitanConfig; kstar::Vector{Float64} = zeros(Float64, st.nz))
    nz = st.nz
    ng = st.ngroups
    sph = is_spherical(cfg.mesh)
    dV = Vector{Float64}(undef, nz)
    dm = Vector{Float64}(undef, nz)
    e_int = Vector{Float64}(undef, nz)
    E_vol = Matrix{Float64}(undef, ng, nz)
    for k in 1:nz
        dV[k] = zone_volume(st.r[k], st.r[k + 1], sph)
        dm[k] = st.rho[k] * dV[k]
        _, e_int[k], _ = ideal_eos(st.rho[k], st.T[k], cfg)
        for g in 1:ng
            E_vol[g, k] = st.E[g, k] * dV[k]
        end
    end
    return OldStageData(
        copy(st.r), copy(st.m), copy(st.u),
        dV, dm, e_int, E_vol, copy(st.F),
        copy(st.rho), copy(st.T), copy(st.E),
        copy(kstar),
    )
end

"""
Evaluate the full implicit residual `R` (length `neqn * (nz + 1)`) at `state ⊕ δ` for
a θ-step of duration `dt` from `old::OldStageData`.

Generic over `T <: Real` (`Float64` or `ForwardDiff.Dual`) — used directly for both
residual evaluation, colored pentadiagonal Jacobian assembly, and matrix-free `J·v`.
"""
function residual!(R::AbstractVector{T}, δ::AbstractVector{T},
                   st::SimState, old::OldStageData, sc::NewtonScales,
                   cfg::TitanConfig, bc::BoundarySpec, L::EqLayout,
                   dt::Float64, θ::Float64;
                   u_grid_prescribed::Union{Nothing,Vector{Float64}} = nothing) where {T<:Real}
    nz = st.nz
    nb = nz + 1
    ng = L.ng
    neqn = L.neqn
    sph = is_spherical(cfg.mesh)
    lrad = cfg.radiation.enabled && ng > 0

    # --- 1. Unpack trial state (strictly positive ρ, T, E_g via exp(δ)) ---
    rn  = Vector{T}(undef, nb)
    mn  = Vector{T}(undef, nb)
    un  = Vector{T}(undef, nb)
    dn  = Vector{T}(undef, nz)
    Tn  = Vector{T}(undef, nz)
    En  = Matrix{T}(undef, ng, nz)
    Fn  = Matrix{T}(undef, ng, nb)

    @inbounds for j in 1:nb
        off = (j - 1) * neqn
        rn[j] = st.r[j] + sc.s_r[j] * δ[off + L.ir]
        mn[j] = st.m[j] + sc.s_m[j] * δ[off + L.im]
        un[j] = st.u[j] + sc.s_u[j] * δ[off + L.iu]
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

    # --- 2. Time-centred (θ-weighted) geometry & kinematics ---
    rθ = Vector{T}(undef, nb)
    uθ = Vector{T}(undef, nb)
    mθ = Vector{T}(undef, nb)
    Aθ = Vector{T}(undef, nb)
    ug = Vector{T}(undef, nb)
    ur = Vector{T}(undef, nb)
    @inbounds for j in 1:nb
        rθ[j] = θ * rn[j] + (1.0 - θ) * old.r[j]
        uθ[j] = θ * un[j] + (1.0 - θ) * old.u[j]
        mθ[j] = θ * mn[j] + (1.0 - θ) * old.m[j]
        Aθ[j] = face_area(rθ[j], sph)
        ug[j] = (rn[j] - old.r[j]) / dt
        ur[j] = uθ[j] - ug[j]
    end

    dVn = Vector{T}(undef, nz)
    dVθ = Vector{T}(undef, nz)
    dmn = Vector{T}(undef, nz)
    dmθ = Vector{T}(undef, nz)
    rcθ = Vector{T}(undef, nz)
    dθ  = Vector{T}(undef, nz)
    Tθ  = Vector{T}(undef, nz)
    pn  = Vector{T}(undef, nz)
    en  = Vector{T}(undef, nz)
    pθ  = Vector{T}(undef, nz)
    eθ  = Vector{T}(undef, nz)
    csθ = Vector{T}(undef, nz)

    @inbounds for k in 1:nz
        dVn[k] = zone_volume(rn[k], rn[k + 1], sph)
        dVθ[k] = zone_volume(rθ[k], rθ[k + 1], sph)
        dmn[k] = dn[k] * dVn[k]
        dmθ[k] = θ * dmn[k] + (1.0 - θ) * old.dm[k]
        rcθ[k] = 0.5 * (rθ[k] + rθ[k + 1])
        dθ[k]  = θ * dn[k] + (1.0 - θ) * old.rho[k]
        Tθ[k]  = θ * Tn[k] + (1.0 - θ) * old.T[k]
        pn[k], en[k], _      = ideal_eos(dn[k], Tn[k], cfg)
        po, _, _             = ideal_eos(old.rho[k], old.T[k], cfg)
        pθ[k]                = θ * pn[k] + (1.0 - θ) * po
        eθ[k]                = θ * en[k] + (1.0 - θ) * old.e_int[k]
        _, _, csθ[k]         = ideal_eos(dθ[k], Tθ[k], cfg)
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
    # Inner boundary mass & energy flux
    if bc.inner_kind in (:wall, :piston)
        dmdt[1] = zero(T)
        e_face[1] = eθ[1]
    else
        dmdt[1] = zero(T)
        e_face[1] = eθ[1]
    end
    # Interior interfaces j = 2..nz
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
    # Outer boundary mass & energy flux
    if bc.outer_kind == :inflow
        # Prescribed inflow (rho_outer, T_outer, u_outer)
        rho_in = bc.rho_outer
        _, e_in, _ = ideal_eos(rho_in, bc.T_outer, cfg)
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
            # Upwind interface is j = k; reconstruct from j = k to zone centre rcθ[k]
            if k > 1
                dm_u = (uθ[k] - uθ[k - 1]) / (rθ[k] - rθ[k - 1])
                dp_u = (uθ[k + 1] - uθ[k]) / (rθ[k + 1] - rθ[k])
                su = value(dm_u) * value(dp_u) > 0.0 ? (2.0 * dm_u * dp_u / (dm_u + dp_u)) : zero(dm_u)
                u_z[k] = uθ[k] + su * (rcθ[k] - rθ[k])
            else
                u_z[k] = uθ[k]
            end
        else
            # Upwind interface is j = k + 1; reconstruct from j = k + 1 to zone centre rcθ[k]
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
    chi_m = Matrix{T}(undef, ng, nz) # mass opacity [cm² g⁻¹]
    kap_P = Matrix{T}(undef, ng, nz) # mass absorption [cm² g⁻¹]
    kap_E = Matrix{T}(undef, ng, nz) # mass energy-mean absorption [cm² g⁻¹]
    emiss = Matrix{T}(undef, ng, nz) # 4π κ_P b_g(T) B(T) [erg g⁻¹ s⁻¹] (per unit mass)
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
            χk, κPk, κEk = phase1_opacity(dθ[k], Tθ[k], cfg)
            Btot4pi = 4.0 * SIGMA_SB * Tθ[k]^4 # = c * a_rad * T^4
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

        # Single Float/Dual Bézier VEF per group
        chi_vol = Vector{T}(undef, nz)
        sf_g    = Vector{T}(undef, nz)
        f_col   = Vector{T}(undef, nz)
        h_col   = Vector{T}(undef, nb)
        for g in 1:ng
            @inbounds for k in 1:nz
                chi_vol[k] = dθ[k] * chi_m[g, k]
                sig_s = max(chi_m[g, k] - kap_P[g, k], zero(T))
                # Source function S_g = (κ_P b_g B + σ_s J_g) / χ_g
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
            # Interface effective opacities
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
            # Default fallback to Eulerian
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
    # Inner boundary j = 1
    @inbounds begin
        if bc.inner_kind == :wall || cfg.mesh.regular_centre
            R[L.iu] = un[1]
        elseif bc.inner_kind == :piston
            R[L.iu] = un[1] - bc.u_inner
        else
            R[L.iu] = un[1] - bc.u_inner
        end
    end
    # Interior interfaces j = 2..nz
    @inbounds for j in 2:nz
        off = (j - 1) * neqn
        Mj_n = 0.5 * (dmn[j - 1] + dmn[j])
        Mj_o = 0.5 * (old.dm[j - 1] + old.dm[j])
        Mj_θ = 0.5 * (dmθ[j - 1] + dmθ[j])

        # Gravity (Newtonian or TOV/1PN)
        rho_f = 0.5 * (dθ[j - 1] + dθ[j])
        P_tot = 0.5 * (pθ[j - 1] + pθ[j])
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

        # Radiation force: - ∑_g (avchi_g F_g / c) * M_j
        rad_frc = zero(T)
        if lrad
            for g in 1:ng
                rad_frc += avchi[g, j] * Fθ[g, j] / C_LIGHT
            end
        end

        # Artificial viscosity force: isotropic A_j * (q_j - q_{j-1}), exact adjoint to
        # q_k * (A_{k+1} u_{k+1} - A_k u_k) in gas energy (Second Law + energy conservation exact)
        av_frc = Aθ[j] * (q_av[j] - q_av[j - 1])

        w_mom = if cfg.hydro.hydrostatic
            Aθ[j] * (pθ[j] - pθ[j - 1]) + g_j * Mj_θ - rad_frc * Mj_θ
        else
            (Mj_n * un[j] - Mj_o * old.u[j]) / dt +
            (dm_z[j] * u_z[j] - dm_z[j - 1] * u_z[j - 1]) +
            Aθ[j] * (pθ[j] - pθ[j - 1]) +
            av_frc +
            g_j * Mj_θ -
            rad_frc * Mj_θ
        end
        if cfg.hydro.hydrostatic
            # Hydrostatic balance sets r_j; u_j row enforces grid velocity definition
            R[off + L.ir] = w_mom
            R[off + L.iu] = (rn[j] - old.r[j]) / dt - uθ[j]
        else
            R[off + L.iu] = w_mom
        end
    end
    # Outer boundary j = nb
    @inbounds begin
        off_b = (nb - 1) * neqn
        if bc.outer_kind == :wall
            R[off_b + L.iu] = un[nb]
        elseif bc.outer_kind == :inflow
            R[off_b + L.iu] = un[nb] - bc.u_outer
        elseif bc.outer_kind in (:free, :constant_p)
            # Half-zone momentum balance at free surface with external pressure p_outer
            Mb_n = 0.5 * dmn[nz]
            Mb_o = 0.5 * old.dm[nz]
            Mb_θ = 0.5 * dmθ[nz]
            g_b  = grav_accel(rθ[nb], mθ[nb], dθ[nz], pθ[nz], eθ[nz], cfg.hydro.gravity, sph)
            rad_frc = zero(T)
            if lrad
                for g in 1:ng
                    rad_frc += avchi[g, nb] * Fθ[g, nb] / C_LIGHT
                end
            end
            av_b = -Aθ[nb] * q_av[nz]
            w_b = if cfg.hydro.hydrostatic
                Aθ[nb] * (bc.p_outer - pθ[nz]) + g_b * Mb_θ - rad_frc * Mb_θ
            else
                (Mb_n * un[nb] - Mb_o * old.u[nb]) / dt -
                dm_z[nz] * u_z[nz] +
                Aθ[nb] * (bc.p_outer - pθ[nz]) +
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

    # 6e. COMPATIBLE INTERNAL-ENERGY GAS ROW (IT) for k = 1..nz (identity at nb)
    @inbounds for k in 1:nz
        off = (k - 1) * neqn
        mn_k = dmn[k]
        mo_k = old.dm[k]

        # Exact kinetic-energy compatibility terms (telescopes with ∑ uθ_j * R_{u,j} to 1e-16!)
        # For fixed-velocity boundaries (j=1 wall/piston or j=nb wall/inflow), u_j has no momentum row,
        # so the compatibility term only includes interior momentum nodes (and j=nb if free surface).
        c_lo = (k > 1) ? 1.0 : 0.0
        c_hi = (k < nz || bc.outer_kind in (:free, :constant_p)) ? 1.0 : 0.0
        du2_active = c_lo * (un[k] - old.u[k])^2 + c_hi * (un[k + 1] - old.u[k + 1])^2

        # Time-discretization KE compatibility
        e_kin_t = cfg.hydro.hydrostatic ? zero(T) :
            (-(2.0 * θ - 1.0) * 0.125 * (mn_k + mo_k) +
             (θ^2 - θ + 0.5) * 0.25 * (mn_k - mo_k)) * du2_active / dt

        # Momentum-advection KE compatibility + sub-zone KE flux ksflux (ECOMPAT exact Eulerian shock heating)
        e_kin_adv = if cfg.hydro.hydrostatic || cfg.mesh.mode == :lagrangian
            zero(T)
        else
            ks_lo = (k > 1)  ? (let up = value(dmdt[k])     >= 0.0 ? k - 1 : k;     dmdt[k]     * 0.125 * (uθ[up + 1] - uθ[up])^2 end) : zero(T)
            ks_hi = (k < nz) ? (let up = value(dmdt[k + 1]) >= 0.0 ? k     : k + 1; dmdt[k + 1] * 0.125 * (uθ[up + 1] - uθ[up])^2 end) : zero(T)
            -dm_z[k] * (uθ[k + 1] - uθ[k]) * (0.5 * (uθ[k] + uθ[k + 1]) - u_z[k]) + (ks_hi - ks_lo)
        end

        # Radiation-gas energy exchange: - ∑_g (c κ_E E_g - emiss_g) * dm_θ
        rad_xch = zero(T)
        if lrad
            for g in 1:ng
                rad_xch += (C_LIGHT * kap_E[g, k] * Eθ[g, k] - emiss[g, k]) * dmθ[k]
            end
        end

        R[off + L.it] = (mn_k * en[k] - mo_k * old.e_int[k]) / dt +
                        (dmdt[k + 1] * e_face[k + 1] - dmdt[k] * e_face[k]) +
                        (pθ[k] + q_av[k]) * (Aθ[k + 1] * uθ[k + 1] - Aθ[k] * uθ[k]) +
                        e_kin_t + e_kin_adv + old.kstar[k] / dt -
                        rad_xch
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

            # Radiation energy density face advection (E_g / ρ) * dmdt = E_g * A * u_rel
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

            # Lab-frame radiation energy row for zone k = 1..nz
            @inbounds for k in 1:nz
                off = (k - 1) * neqn
                fE_lo = k == 1  ? f_edd[g, 1] * Eθ[g, 1]   : 0.5 * (f_edd[g, k - 1] * Eθ[g, k - 1] + f_edd[g, k] * Eθ[g, k])
                fE_hi = k == nz ? f_edd[g, nz] * Eθ[g, nz] : 0.5 * (f_edd[g, k] * Eθ[g, k] + f_edd[g, k + 1] * Eθ[g, k + 1])

                # Lab-frame work term wk:
                # 1) flux of radiation enthalpy/pressure work A_{k+1} u_{k+1} (fE)_{k+1/2} - A_k u_k (fE)_{k-1/2}
                # 2) exact negative of radiation force work on gas in momentum row:
                #    + 0.5 dm_k * (u_k * avchi_k * F_k / c + u_{k+1} * avchi_{k+1} * F_{k+1} / c)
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

            # Radiation momentum row for interface j = 1..nb
            # Inner boundary j = 1
            if bc.rad_inner == :reflect || cfg.mesh.regular_centre
                R[iF] = Fn[g, 1]
            else
                # Marshak inner incident boundary: F = -0.5 c (E - E_in)
                R[iF] = Fn[g, 1] + 0.5 * C_LIGHT * (En[g, 1] - E_in_rad[g])
            end

            # Interior interfaces j = 2..nz
            @inbounds for j in 2:nz
                off = (j - 1) * neqn
                Mj_n = 0.5 * (dmn[j - 1] + dmn[j])
                Mj_o = 0.5 * (old.dm[j - 1] + old.dm[j])
                Mj_θ = 0.5 * (dmθ[j - 1] + dmθ[j])
                rho_f_n = 0.5 * (dn[j - 1] + dn[j])
                rho_f_o = 0.5 * (old.rho[j - 1] + old.rho[j])

                qs = vefq(f_edd[g, j - 1], f_edd[g, j], rθ[j - 1], rθ[j], rθ[j + 1], sph)
                # Standard two-moment radiation momentum equation (normalized to flux-force units):
                # (1/c²) ∂(M_j F / ρ)/∂t + A_j (q_s f_j E_j - f_{j-1} E_{j-1} / q_s) + M_j avchi_j F_j / c = 0
                R_mom_rad = ((Mj_n * Fn[g, j] / rho_f_n) - (Mj_o * old.F[g, j] / rho_f_o)) / (C_LIGHT * C_LIGHT * dt) +
                            Aθ[j] * (qs * f_edd[g, j] * Eθ[g, j] - f_edd[g, j - 1] * Eθ[g, j - 1] / qs) +
                            Mj_θ * avchi[g, j] * Fθ[g, j] / C_LIGHT

                # Smooth thin-zone flux tie (FLUXTIE): blends cleanly to F_j = c * h_j * E_upwind
                tau_pair = 0.5 * (dθ[j - 1] * chi_m[g, j - 1] * (rθ[j] - rθ[j - 1]) +
                                  dθ[j]     * chi_m[g, j]     * (rθ[j + 1] - rθ[j]))
                wt = flux_tie_weight(tau_pair, cfg.radiation.flux_tie_lo, cfg.radiation.flux_tie_hi)
                if value(wt) > 0.0
                    # Upwind excess flux tie: A_j F_j / c = A_j h_j (E - E_cmb)
                    E_up = value(h_edd[g, j]) >= 0.0 ? (Eθ[g, j - 1] - E_cmb[g]) : (Eθ[g, j] - E_cmb[g])
                    R_tie = Aθ[j] * (Fθ[g, j] / C_LIGHT - h_edd[g, j] * E_up)
                    R[off + iF] = (1.0 - wt) * R_mom_rad + wt * R_tie
                else
                    R[off + iF] = R_mom_rad
                end
            end

            # Outer boundary j = nb
            off_b = (nb - 1) * neqn
            if bc.rad_outer == :reflect
                R[off_b + iF] = Fn[g, nb]
            elseif bc.rad_outer == :marshak
                R[off_b + iF] = Fn[g, nb] - 0.5 * C_LIGHT * (En[g, nz] - E_cmb[g])
            else
                # Exact Bézier VEF outer boundary condition: F_g = c * g_out * (E_g - E_cmb_g)
                R[off_b + iF] = Fn[g, nb] - C_LIGHT * g_out[g] * (En[g, nz] - E_cmb[g])
            end
        end
    end

    return R
end

export BoundarySpec, EqLayout, idx_E, idx_F, NewtonScales, compute_scales, apply_update!,
       ideal_eos, phase1_opacity, OldStageData, build_old_stage, residual!

end # module Residuals
