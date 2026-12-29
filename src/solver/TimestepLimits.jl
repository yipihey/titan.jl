"""
Pure discretization-positivity timestep bounds for TR-BDF2 / θ-integrators (zero problem-specific
temperature, opacity, optical-depth, or convective-regime switches):

1. `_eulerian_ssp_mass_dt_cap`: Fixed-Eulerian Stage-1 Crank–Nicolson (`θ = 0.5`, stage step `γ Δt`)
   explicit half-step mass-positivity bound (`dm_k - 0.5 γ Δt (F_{k+1/2} - F_{k-1/2}) > 0`).
2. `_lagrangian_dt_phys`: Moving-Lagrangian mesh Jacobian positivity (`V_k + Δt dV_k/dt > 0`, `r_{k+1} > r_k`).
"""
const LAGRANGIAN_CVOL = 0.40

@noinline function _eulerian_ssp_mass_dt_cap(st_1::SimState, cfg::TitanConfig, dt::Float64)
    (cfg.mesh.mode == :eulerian && dt > 0.0) || return Inf
    nz  = st_1.nz
    sph = is_spherical(cfg.mesh)
    rc1 = [0.5 * (st_1.r[m] + st_1.r[m + 1]) for m in 1:nz]
    dt_c = Inf
    @inbounds for k in 1:nz
        ρ1 = st_1.rho[k]
        ρ1 > 0.0 || continue
        uL = st_1.u[k]
        uR = st_1.u[k + 1]
        has_out = (k > 1 && uL < 0.0) || (k < nz && uR > 0.0)
        has_out || continue
        AL = sph ? (4.0 * π * st_1.r[k]^2)     : 1.0
        AR = sph ? (4.0 * π * st_1.r[k + 1]^2) : 1.0
        fL = k > 1  ? AL * uL * graded_face(st_1.rho, st_1.r, rc1, uL, k,     nz) : 0.0
        fR = k < nz ? AR * uR * graded_face(st_1.rho, st_1.r, rc1, uR, k + 1, nz) : 0.0
        md_drain = fR - fL
        if md_drain > 0.0
            dm_k = ρ1 * zone_volume(st_1.r[k], st_1.r[k + 1], sph)
            # Crank–Nicolson explicit half-step drains `0.5 * GAMMA * Δt * md_drain <= dm_k` (`2 / GAMMA ≈ 3.414`).
            dt_dr = max(2.20 * dm_k / md_drain, 0.35 * dt)
            dt_dr < dt_c && (dt_c = dt_dr)
        end
    end
    return dt_c
end

@noinline function _lagrangian_dt_phys(st::SimState, cfg::TitanConfig, bc::BoundarySpec; c_vol::Float64 = LAGRANGIAN_CVOL)
    cfg.mesh.mode == :lagrangian || return Inf
    nz  = st.nz
    sph = is_spherical(cfg.mesh)
    fix_in  = fixed_radius(cfg, bc, 1, nz + 1)
    fix_out = fixed_radius(cfg, bc, nz + 1, nz + 1)
    dt_p = Inf
    @inbounds for k in 1:nz
        r1 = st.r[k]
        r2 = st.r[k + 1]
        dr = r2 - r1
        dr > 0.0 || continue
        u1 = (k == 1  && fix_in)  ? 0.0 : st.u[k]
        u2 = (k == nz && fix_out) ? 0.0 : st.u[k + 1]
        du_comp = u1 - u2
        if du_comp > 0.0
            dt_dr = c_vol * (dr / du_comp)
            dt_dr < dt_p && (dt_p = dt_dr)
        end
        if sph
            dV_comp = 4.0 * π * (r1 * r1 * u1 - r2 * r2 * u2)
            if dV_comp > 0.0
                V = zone_volume(r1, r2, true)
                dt_v = c_vol * (V / dV_comp)
                dt_v < dt_p && (dt_p = dt_v)
            end
        end
    end
    return dt_p
end
