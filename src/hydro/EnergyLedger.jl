"""
Exact discrete total-energy ledger (`ETOTMON`) for Titan.jl v2.

Computes gas internal energy, nodal kinetic energy, multigroup radiation energy,
and exact `gravface` gravitational potential energy, and checks step conservation
against boundary mechanical, advective, and radiative fluxes.
"""
module EnergyLedger

using ..Constants: G_NEWTON
using ..Config: TitanConfig
using ..State: SimState
using ..MeshMotion: is_spherical, face_area, zone_volume
using ..Residuals: ideal_eos, BoundarySpec

struct EnergySnapshot
    E_int::Float64
    E_kin::Float64
    E_rad::Float64
    E_grav::Float64
    E_tot::Float64
end

"""Compute discrete total energy components [erg] (or [erg cm⁻²] in planar geometry)."""
function energy_snapshot(st::SimState, cfg::TitanConfig)
    nz = st.nz
    ng = st.ngroups
    sph = is_spherical(cfg.mesh)
    dV = [zone_volume(st.r[k], st.r[k + 1], sph) for k in 1:nz]
    dm = [st.rho[k] * dV[k] for k in 1:nz]

    E_int = 0.0
    E_rad = 0.0
    for k in 1:nz
        _, ek, _ = ideal_eos(st.rho[k], st.T[k], cfg)
        E_int += dm[k] * ek
        for g in 1:ng
            E_rad += st.E[g, k] * dV[k]
        end
    end

    # Nodal kinetic energy matching momentum control volumes M_j = 0.5*(dm_{j-1} + dm_j)
    E_kin = 0.0
    for j in 2:nz
        Mj = 0.5 * (dm[j - 1] + dm[j])
        E_kin += 0.5 * Mj * st.u[j]^2
    end
    # Half-zone endpoints
    E_kin += 0.25 * dm[1] * st.u[1]^2 + 0.25 * dm[nz] * st.u[nz + 1]^2

    # Exact node-mass gravitational binding energy: -∑_j G m_j M_j / r_j
    E_grav = 0.0
    if sph && cfg.hydro.gravity != :none
        for j in 2:nz
            Mj = 0.5 * (dm[j - 1] + dm[j])
            st.r[j] > 0.0 && (E_grav -= G_NEWTON * st.m[j] * Mj / st.r[j])
        end
        if st.r[nz + 1] > 0.0
            E_grav -= G_NEWTON * st.m[nz + 1] * (0.5 * dm[nz]) / st.r[nz + 1]
        end
    end

    return EnergySnapshot(E_int, E_kin, E_rad, E_grav, E_int + E_kin + E_rad + E_grav)
end

struct LedgerReport
    dE_tot::Float64
    flux_work::Float64
    imbalance::Float64
    rel_imbalance::Float64
end

"""
Check total energy conservation over a single step of duration `dt` from `st_old` to `st_new`.
`θ` is the time-centring used in the step (`0.5` for TR, `1.0` for BE).
"""
function check_step_energy(st_old::SimState, st_new::SimState, cfg::TitanConfig,
                           bc::BoundarySpec, dt::Float64, θ::Float64)
    s0 = energy_snapshot(st_old, cfg)
    s1 = energy_snapshot(st_new, cfg)
    dE = s1.E_tot - s0.E_tot

    nz = st_new.nz
    ng = st_new.ngroups
    sph = is_spherical(cfg.mesh)

    # Boundary power (positive leaving domain):
    # 1. Mechanical work at moving boundaries (piston at j=1, free surface at j=nz+1)
    r1 = θ * st_new.r[1] + (1.0 - θ) * st_old.r[1]
    u1 = θ * st_new.u[1] + (1.0 - θ) * st_old.u[1]
    rb = θ * st_new.r[nz + 1] + (1.0 - θ) * st_old.r[nz + 1]
    ub = θ * st_new.u[nz + 1] + (1.0 - θ) * st_old.u[nz + 1]
    A1 = face_area(r1, sph)
    Ab = face_area(rb, sph)

    p1n, _, _ = ideal_eos(st_new.rho[1], st_new.T[1], cfg)
    p1o, _, _ = ideal_eos(st_old.rho[1], st_old.T[1], cfg)
    p1 = θ * p1n + (1.0 - θ) * p1o

    pbn, _, _ = ideal_eos(st_new.rho[nz], st_new.T[nz], cfg)
    pbo, _, _ = ideal_eos(st_old.rho[nz], st_old.T[nz], cfg)
    pb = θ * pbn + (1.0 - θ) * pbo

    # AV at boundary zones
    q1 = 0.0
    du1 = (θ * st_new.u[2] + (1.0 - θ) * st_old.u[2]) - u1
    if du1 < 0.0
        d1 = θ * st_new.rho[1] + (1.0 - θ) * st_old.rho[1]
        T1 = θ * st_new.T[1] + (1.0 - θ) * st_old.T[1]
        _, _, cs1 = ideal_eos(d1, T1, cfg)
        q1 = d1 * (cfg.hydro.av_coeff * du1^2 + cfg.hydro.av_linear * cs1 * (-du1))
    end

    # Power leaving domain across outer boundary minus power entering across inner boundary
    P_out = 0.0
    # Inner piston injects work: P_in = A1 * (p1 + q1 + f1*E1) * u1
    P_in_mech = A1 * (p1 + q1) * u1
    if bc.outer_kind in (:free, :constant_p)
        P_out += Ab * bc.p_outer * ub
    elseif bc.outer_kind == :inflow && ub < 0.0
        _, e_in, _ = ideal_eos(bc.rho_outer, bc.T_outer, cfg)
        p_in, _, _ = ideal_eos(bc.rho_outer, bc.T_outer, cfg)
        # Total enthalpy + KE inflow
        P_out += Ab * ub * (bc.rho_outer * (e_in + 0.5 * ub^2) + p_in)
    end

    # Radiative flux leaving outer boundary minus entering inner boundary
    P_rad = 0.0
    if cfg.radiation.enabled && ng > 0
        for g in 1:ng
            F1 = θ * st_new.F[g, 1]      + (1.0 - θ) * st_old.F[g, 1]
            Fb = θ * st_new.F[g, nz + 1] + (1.0 - θ) * st_old.F[g, nz + 1]
            P_rad += Ab * Fb - A1 * F1
        end
    end

    flux_work = dt * (P_out - P_in_mech + P_rad)
    imb = dE + flux_work
    scale = max(abs(s0.E_tot), abs(s1.E_tot), abs(flux_work), 1e-30)
    return LedgerReport(dE, flux_work, imb, abs(imb) / scale)
end

export EnergySnapshot, energy_snapshot, LedgerReport, check_step_energy

end # module EnergyLedger
