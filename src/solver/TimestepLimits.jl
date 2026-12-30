"""
Pure discretization-positivity timestep bounds for TR-BDF2 / θ-integrators (zero problem-specific
temperature, opacity, optical-depth, or convective-regime switches):

1. `_eulerian_ssp_mass_dt_cap`: Fixed-Eulerian Stage-1 Crank–Nicolson (`θ = 0.5`, stage step `γ Δt`)
   explicit half-step mass-positivity bound (`dm_k - 0.5 γ Δt (F_{k+1/2} - F_{k-1/2}) > 0`).
2. `_lagrangian_dt_phys`: Moving-Lagrangian mesh Jacobian positivity (`V_k + Δt dV_k/dt > 0`, `r_{k+1} > r_k`).
"""
const LAGRANGIAN_CVOL = 0.40

@inline function _ssp_species_frac(x_chem::Matrix{Float64}, m::Int, sp_mode::Int)::Float64
    @inbounds return sp_mode == 1 ? x_chem[I_HP, m] :
                     sp_mode == 2 ? clamp(1.0 - x_chem[I_HP, m] - 2.0 * x_chem[I_H2, m], 0.0, 1.0) :
                     sp_mode == 3 ? x_chem[I_HEP, m] :
                                    clamp(1.0 - x_chem[I_HEP, m] - x_chem[I_HEPP, m], 0.0, 1.0)
end

@noinline function _eulerian_ssp_mass_dt_cap(st_1::SimState, cfg::TitanConfig, dt::Float64;
                                             st_0::Union{Nothing,SimState} = nothing)
    (cfg.mesh.mode == :eulerian && dt > 0.0) || return Inf
    nz  = st_1.nz
    sph = is_spherical(cfg.mesh)
    rc1 = [0.5 * (st_1.r[m] + st_1.r[m + 1]) for m in 1:nz]
    has_prev = st_0 !== nothing && st_0.nz == nz && st_0.nspecies == st_1.nspecies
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
        dm_k = ρ1 * zone_volume(st_1.r[k], st_1.r[k + 1], sph)
        md_drain = fR - fL
        if md_drain > 0.0
            # Crank–Nicolson explicit half-step drains `0.5 * GAMMA * Δt * md_drain <= dm_k` (`2 / GAMMA ≈ 3.414`).
            dt_dr = max(2.20 * dm_k / md_drain, 0.35 * dt)
            dt_dr < dt_c && (dt_c = dt_dr)
        end
        # Reaction-balanced SSP/Courant species-positivity bound on bounded simplex vertices `x_s ∈ [0, 1]`
        # when Eulerian flow advects an O(1) composition jump across cell `k` even at constant total `fR ≈ fL`.
        # Stationary reaction-balanced fronts (where `F_adv + F_react = 0` so `|Δx_s| ≪ 1` across `{k-1,k,k+1}`)
        # have `mdot_comp ≪ fs_drain` and never falsely cap quasi-steady stellar evolution.
        if st_1.nspecies >= 4 && dm_k > 0.0
            x_off = 0.05
            m_lo = max(1, k - 1)
            m_hi = min(nz, k + 1)
            for sp_mode in 1:4
                xk = _ssp_species_frac(st_1.x_chem, k, sp_mode)
                xL = k > 1  ? (uL >= 0.0 ? _ssp_species_frac(st_1.x_chem, k - 1, sp_mode) : xk) : xk
                xR = k < nz ? (uR >= 0.0 ? xk : _ssp_species_frac(st_1.x_chem, k + 1, sp_mode)) : xk
                fs_drain = fR * xR - fL * xL
                if fs_drain > 0.0
                    fs_eff = fs_drain
                    if has_prev
                        dx_obs = 0.0
                        mdot_comp = 0.0
                        for m in m_lo:m_hi
                            x1_m = _ssp_species_frac(st_1.x_chem, m, sp_mode)
                            x0_m = _ssp_species_frac(st_0.x_chem, m, sp_mode)
                            dx_m = abs(x1_m - x0_m)
                            dx_m > dx_obs && (dx_obs = dx_m)
                            dm1_m = st_1.rho[m] * zone_volume(st_1.r[m], st_1.r[m + 1], sph)
                            dm0_m = st_0.rho[m] * zone_volume(st_0.r[m], st_0.r[m + 1], sph)
                            mc_m  = 0.5 * (dm0_m + dm1_m) * (dx_m / dt)
                            mc_m > mdot_comp && (mdot_comp = mc_m)
                        end
                        w_sat = clamp((dx_obs - 0.20) / 0.15, 0.0, 1.0)
                        fs_unsat = min(fs_drain, 1.25 * mdot_comp)
                        fs_eff = (1.0 - w_sat) * fs_unsat + w_sat * fs_drain
                    end
                    if fs_eff > 0.0
                        dt_sp = max(0.85 * dm_k * (xk + x_off) / fs_eff, 0.20 * dt)
                        dt_sp < dt_c && (dt_c = dt_sp)
                    end
                end
            end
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

"""
Convective entrainment Courant cap `1.2 Δr_j / w_adj` when an active boundary convective interface
(`st_1.w[j] > 1e-9 c_s`, either newly activated from `st_0.w[j] <= 1e-9 c_s` or still boundary-throttled
`st_1.w[j] < 0.25 w_adj`) straddles an unhomogenized nuclear composition jump
(`max_i A_i |Y_i,j - Y_i,j-1| >= 5e-5`), resolving single-zone turbulent entrainment without Newton bisection.
"""
@noinline function _convective_entrainment_dt_cap(st_0::SimState, st_1::SimState, cfg::TitanConfig)
    (cfg.convection.enabled && cfg.convection.fb_eps == 0.0 &&
     cfg.microphysics.include_nucnet && st_1.nnuc == NNUC_NS && st_0.nz == st_1.nz) || return Inf
    nz = st_1.nz
    dt_e = Inf
    @inbounds for j in 2:nz
        min(st_1.rho[j - 1], st_1.rho[j]) >= 1.0e-10 || continue
        cs_j = sqrt(K_BOLTZ * max(st_1.T[j - 1], st_1.T[j], 1.0) / M_H)
        st_1.w[j] > 1.0e-9 * cs_j || continue
        w_nb = 0.0
        j > 2  && (w_nb = max(w_nb, st_1.w[j - 1]))
        j < nz && (w_nb = max(w_nb, st_1.w[j + 1]))
        w_adj = max(st_1.w[j], w_nb)
        if st_0.w[j] <= 1.0e-9 * cs_j || (w_nb > 0.0 && st_1.w[j] < 0.25 * w_nb)
            dX_cur = 0.0
            for i in 1:NNUC_NS
                dXi = NUC_AA[i] * abs(st_1.Y_nuc[i, j] - st_1.Y_nuc[i, j - 1])
                dXi > dX_cur && (dX_cur = dXi)
            end
            if dX_cur >= 5.0e-5
                dr_j = max(0.5 * (st_1.r[j + 1] - st_1.r[j - 1]), 1.0e-30)
                dt_j = 1.20 * dr_j / max(w_adj, 1.0e-30)
                dt_j < dt_e && (dt_e = dt_j)
            end
        end
    end
    return dt_e
end
