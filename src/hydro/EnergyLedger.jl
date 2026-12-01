"""
Exact discrete total-energy ledger (`ETOTMON`) for Titan.jl v2.

Tracks gas internal energy (via unified `eval_eos`), nodal kinetic energy, TDC turbulent
energy (`Σ M_j w_j²`), multigroup radiation energy, exact `gravface` gravitational potential
energy, nuclear heating, thermal neutrino cooling, and boundary mechanical/radiative fluxes.
"""
module EnergyLedger

using ..Constants: G_NEWTON
using ..Config: TitanConfig
using ..State: SimState
using ..MeshMotion: is_spherical, face_area, zone_volume
using ..Gravity: ExternalHalo, halo_potential
using ..NucNet: NS as NNUC_NS, eps_nuc
using ..Neutrinos: eps_nu
using ..Residuals: eval_eos, comp_moments, BoundarySpec

struct EnergySnapshot
    E_int::Float64
    E_kin::Float64
    E_turb::Float64
    E_rad::Float64
    E_grav::Float64
    E_tot::Float64
end

"""Compute discrete total energy components [erg] (or [erg cm⁻²] in planar geometry)."""
function energy_snapshot(st::SimState, cfg::TitanConfig;
                         ext_halo::Union{Nothing,ExternalHalo} = nothing)
    nz  = st.nz
    ng  = st.ngroups
    sph = is_spherical(cfg.mesh)
    dV  = [zone_volume(st.r[k], st.r[k + 1], sph) for k in 1:nz]
    dm  = [st.rho[k] * dV[k] for k in 1:nz]
    has_nuc = st.nnuc == NNUC_NS

    E_int = 0.0
    E_rad = 0.0
    for k in 1:nz
        Yk = has_nuc ? view(st.Y_nuc, :, k) : nothing
        xk = st.nspecies > 0 ? view(st.x_chem, :, k) : nothing
        Ek = ng > 0 ? view(st.E, :, k) : nothing
        _, ek, _ = eval_eos(st.rho[k], st.T[k], cfg; Y_nuc = Yk, x_chem = xk,
                            E_g = Ek, dr = st.r[k + 1] - st.r[k])
        E_int += dm[k] * ek
        for g in 1:ng
            E_rad += st.E[g, k] * dV[k]
        end
    end

    # Nodal kinetic energy matching momentum control volumes M_j = 0.5*(dm_{j-1} + dm_j)
    E_kin  = 0.0
    E_turb = 0.0
    for j in 2:nz
        Mj = 0.5 * (dm[j - 1] + dm[j])
        E_kin += 0.5 * Mj * st.u[j]^2
        if cfg.convection.enabled
            E_turb += Mj * st.w[j]^2
        end
    end
    E_kin += 0.25 * dm[1] * st.u[1]^2 + 0.25 * dm[nz] * st.u[nz + 1]^2
    if cfg.convection.enabled
        E_turb += 0.5 * dm[1] * st.w[1]^2 + 0.5 * dm[nz] * st.w[nz + 1]^2
    end

    # Exact node-mass gravitational binding energy: -∑_j G m_j M_j / r_j (+ static DM halo potential)
    E_grav = 0.0
    if sph && cfg.hydro.gravity != :none
        for j in 2:nz
            Mj = 0.5 * (dm[j - 1] + dm[j])
            st.r[j] > 0.0 && (E_grav -= G_NEWTON * st.m[j] * Mj / st.r[j])
            ext_halo !== nothing && (E_grav += Mj * halo_potential(ext_halo, st.r[j]))
        end
        if st.r[nz + 1] > 0.0
            E_grav -= G_NEWTON * st.m[nz + 1] * (0.5 * dm[nz]) / st.r[nz + 1]
        end
        if ext_halo !== nothing
            E_grav += (0.5 * dm[1])  * halo_potential(ext_halo, st.r[1]) +
                      (0.5 * dm[nz]) * halo_potential(ext_halo, st.r[nz + 1])
        end
    end

    return EnergySnapshot(E_int, E_kin, E_turb, E_rad, E_grav, E_int + E_kin + E_turb + E_rad + E_grav)
end

struct LedgerReport
    dE_tot::Float64
    flux_work::Float64
    src_net::Float64
    imbalance::Float64
    rel_imbalance::Float64
end

"""
Check total energy conservation over a single step of duration `dt` from `st_old` to `st_new`.
`θ` is the time-centring used in the step (`0.5` for TR, `1.0` for BE).
"""
function check_step_energy(st_old::SimState, st_new::SimState, cfg::TitanConfig,
                           bc::BoundarySpec, dt::Float64, θ::Float64)
    s0 = energy_snapshot(st_old, cfg; ext_halo = bc.ext_halo)
    s1 = energy_snapshot(st_new, cfg; ext_halo = bc.ext_halo)
    dE = s1.E_tot - s0.E_tot

    nz  = st_new.nz
    ng  = st_new.ngroups
    sph = is_spherical(cfg.mesh)
    has_nuc = st_new.nnuc == NNUC_NS

    r1 = θ * st_new.r[1] + (1.0 - θ) * st_old.r[1]
    u1 = θ * st_new.u[1] + (1.0 - θ) * st_old.u[1]
    rb = θ * st_new.r[nz + 1] + (1.0 - θ) * st_old.r[nz + 1]
    ub = θ * st_new.u[nz + 1] + (1.0 - θ) * st_old.u[nz + 1]
    A1 = face_area(r1, sph)
    Ab = face_area(rb, sph)

    Y1n = has_nuc ? view(st_new.Y_nuc, :, 1) : nothing
    Y1o = has_nuc ? view(st_old.Y_nuc, :, 1) : nothing
    x1n = st_new.nspecies > 0 ? view(st_new.x_chem, :, 1) : nothing
    x1o = st_old.nspecies > 0 ? view(st_old.x_chem, :, 1) : nothing
    E1n = ng > 0 ? view(st_new.E, :, 1) : nothing
    E1o = ng > 0 ? view(st_old.E, :, 1) : nothing
    p1n, _, _ = eval_eos(st_new.rho[1], st_new.T[1], cfg; Y_nuc = Y1n, x_chem = x1n,
                         E_g = E1n, dr = st_new.r[2] - st_new.r[1])
    p1o, _, _ = eval_eos(st_old.rho[1], st_old.T[1], cfg; Y_nuc = Y1o, x_chem = x1o,
                         E_g = E1o, dr = st_old.r[2] - st_old.r[1])
    p1 = θ * p1n + (1.0 - θ) * p1o

    q1 = 0.0
    du1 = (θ * st_new.u[2] + (1.0 - θ) * st_old.u[2]) - u1
    if du1 < 0.0
        d1 = θ * st_new.rho[1] + (1.0 - θ) * st_old.rho[1]
        T1 = θ * st_new.T[1] + (1.0 - θ) * st_old.T[1]
        Y1θ = has_nuc ? [θ * st_new.Y_nuc[i, 1] + (1.0 - θ) * st_old.Y_nuc[i, 1] for i in 1:NNUC_NS] : nothing
        _, _, cs1 = eval_eos(d1, T1, cfg; Y_nuc = Y1θ, x_chem = x1n)
        q1 = d1 * (cfg.hydro.av_coeff * du1^2 + cfg.hydro.av_linear * cs1 * (-du1))
    end

    P_out = 0.0
    P_in_mech = A1 * (p1 + q1) * u1
    if bc.outer_kind in (:free, :constant_p)
        P_out += Ab * bc.p_outer * ub
    elseif bc.outer_kind == :inflow && ub < 0.0
        Yz = has_nuc ? view(st_new.Y_nuc, :, nz) : nothing
        xz = st_old.nspecies > 0 ? view(st_old.x_chem, :, nz) : nothing
        p_in, e_in, _ = eval_eos(bc.rho_outer, bc.T_outer, cfg; Y_nuc = Yz, x_chem = xz)
        P_out += Ab * ub * (bc.rho_outer * (e_in + 0.5 * ub^2) + p_in)
    end

    P_rad = 0.0
    if cfg.radiation.enabled && ng > 0
        for g in 1:ng
            F1 = θ * st_new.F[g, 1]      + (1.0 - θ) * st_old.F[g, 1]
            Fb = θ * st_new.F[g, nz + 1] + (1.0 - θ) * st_old.F[g, nz + 1]
            P_rad += Ab * Fb - A1 * F1
        end
    end

    # Integrated volumetric nuclear heating minus neutrino cooling (matching theta-centered Y_nuc in residual!)
    src_net = 0.0
    if (cfg.microphysics.include_nucnet && has_nuc) || cfg.microphysics.include_neutrinos
        Yθk = has_nuc ? Vector{Float64}(undef, NNUC_NS) : Float64[]
        for k in 1:nz
            dVn = zone_volume(st_new.r[k], st_new.r[k + 1], sph)
            dVo = zone_volume(st_old.r[k], st_old.r[k + 1], sph)
            dmθ = θ * (st_new.rho[k] * dVn) + (1.0 - θ) * (st_old.rho[k] * dVo)
            dθk = θ * st_new.rho[k] + (1.0 - θ) * st_old.rho[k]
            Tθk = θ * st_new.T[k]   + (1.0 - θ) * st_old.T[k]
            if has_nuc
                @inbounds for i in 1:NNUC_NS
                    Yθk[i] = θ * st_new.Y_nuc[i, k] + (1.0 - θ) * st_old.Y_nuc[i, k]
                end
            end
            Yk = has_nuc ? Yθk : nothing
            if cfg.microphysics.include_nucnet && has_nuc
                src_net += dt * eps_nuc(dθk, Tθk, Yk) * dmθ
            end
            if cfg.microphysics.include_neutrinos
                Ye_k, z2y_k, _, _ = comp_moments(cfg, Yk)
                src_net -= dt * eps_nu(dθk, Tθk, Ye_k, z2y_k) * dmθ
            end
        end
    end

    flux_work = dt * (P_out - P_in_mech + P_rad)
    imb = dE + flux_work - src_net
    scale = max(abs(s0.E_tot), abs(s1.E_tot), abs(flux_work), abs(src_net), 1e-30)
    return LedgerReport(dE, flux_work, src_net, imb, abs(imb) / scale)
end

export EnergySnapshot, energy_snapshot, LedgerReport, check_step_energy

end # module EnergyLedger
