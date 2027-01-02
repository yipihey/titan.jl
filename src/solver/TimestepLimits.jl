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
                                             st_0::Union{Nothing,SimState} = nothing,
                                             use_be::Bool = false)
    (cfg.mesh.mode == :eulerian && dt > 0.0) || return Inf
    nz  = st_1.nz
    sph = is_spherical(cfg.mesh)
    rc1 = [0.5 * (st_1.r[m] + st_1.r[m + 1]) for m in 1:nz]
    m_tot = max(st_1.m[nz + 1] - st_1.m[1], 1.0e-30)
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
        dr_k = max(st_1.r[k + 1] - st_1.r[k], 0.0)
        dm_k = ρ1 * zone_volume(st_1.r[k], st_1.r[k + 1], sph)
        is_vac_cav = use_be && (dm_k < 1.0e-7 * m_tot) && (ρ1 * dr_k < 1.0e-3)
        md_drain = fR - fL
        if md_drain > 0.0 && !is_vac_cav
            # Crank–Nicolson explicit half-step drains `0.5 * GAMMA * Δt * md_drain <= dm_k` (`2 / GAMMA ≈ 3.414`);
            # Backward Euler (`θ = 1`) is unconditionally mass-positive and only paces non-vacuum shell crossing.
            c_dr = use_be ? 3.50 : 2.20
            dt_dr = max(c_dr * dm_k / md_drain, 0.35 * dt)
            dt_dr < dt_c && (dt_c = dt_dr)
        elseif use_be && !is_vac_cav && dr_k > 0.0 && max(uL, uR) > 0.0
            # Outward transonic/supersonic shock / D-type shell compression bound (`max(uL, uR, uL - uR) > 0.5 c_s`):
            # completely inactive (`Inf`) in subsonic hydrostatic/expanding stars (`|u| < 0.5 c_s`) and steady
            # inward accretion (`u <= 0`), while pacing supersonic outward shock collisions to `Δρ/ρ ~ O(1)` per step.
            cs_k = sqrt((5.0 / 3.0) * K_BOLTZ * max(st_1.T[k], 1.0) / M_H)
            u_out = max(uL, uR)
            if max(u_out, uL - uR) > 0.50 * cs_k
                md_fill = fL - fR
                f_mag   = max(abs(fL), abs(fR), 1.0e-30)
                if md_fill > 0.25 * f_mag
                    dt_shk = max(min(1.25 * dr_k / u_out, 1.10 * dm_k / md_fill), 0.35 * dt)
                    dt_shk < dt_c && (dt_c = dt_shk)
                end
            end
        end
        # Reaction-balanced SSP/Courant species-positivity bound on bounded simplex vertices `x_s ∈ [0, 1]`
        # when Eulerian flow advects an O(1) composition jump across cell `k` even at constant total `fR ≈ fL`.
        # Stationary reaction-balanced fronts (where `F_adv + F_react = 0` so `|Δx_s| ≪ 1` across `{k-1,k,k+1}`)
        # have `mdot_comp ≪ fs_drain` and never falsely cap quasi-steady stellar evolution.
        if st_1.nspecies >= 4 && dm_k > 0.0 && !is_vac_cav
            x_off = 0.05
            c_sp = use_be ? 1.50 : 0.85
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
                        dt_sp = max(c_sp * dm_k * (xk + x_off) / fs_eff, 0.20 * dt)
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

@inline function _ion_face_jump(x_chem::Matrix{Float64}, k1::Int, k2::Int)::Float64
    @inbounds return abs(x_chem[I_HP, k2] - x_chem[I_HP, k1]) +
                     0.5 * abs(x_chem[I_HEP, k2] - x_chem[I_HEP, k1]) +
                     abs(x_chem[I_HEPP, k2] - x_chem[I_HEPP, k1])
end

@inline function _ion_step_delta(x0::Matrix{Float64}, x1::Matrix{Float64}, k::Int)::Float64
    @inbounds return abs(x1[I_HP, k] - x0[I_HP, k]) +
                     0.5 * abs(x1[I_HEP, k] - x0[I_HEP, k]) +
                     abs(x1[I_HEPP, k] - x0[I_HEPP, k])
end

"""
Convective front Courant pacing across active convective boundaries (`fb_eps == 0`, `min(ρ) >= 1e-10`):
1. Nuclear entrainment cap `1.2 Δr_j / w_adj` when any newly-activated (`st_1.w[j] > 0` from `st_0.w[j] <= 1e-9 c_s`)
   or boundary-throttled (`st_1.w[j] < 0.25 w_adj`) interface adjacent to an active core (`w_adj > 1e-9 c_s`)
   straddles an unhomogenized nuclear jump (`max_i A_i |Y_i,j - Y_i,j-1| >= 5e-5`).
2. Rate-balanced ionization-front mass-flux Courant cap when a vigorous convective boundary (`w_j > 1e-3 c_s`,
   `min(w_{j-1}, w_{j+1}) < 0.10 w_j`) drives net thermal/ionization advancement across an O(1) partial-ionization
   cliff (`dx_ion >= 0.35`) at face `j` or its immediate downstream handoff face `j_front`, leaving stationary
   radiation-balanced convective photospheres uncapped.
"""
@noinline function _convective_entrainment_dt_cap(st_0::SimState, st_1::SimState, cfg::TitanConfig;
                                                  dt::Float64 = 0.0,
                                                  secular_be::Bool = false)
    (cfg.convection.enabled && cfg.convection.fb_eps == 0.0 && st_0.nz == st_1.nz) || return Inf
    nz = st_1.nz
    has_nuc = !secular_be && cfg.microphysics.include_nucnet && st_1.nnuc == NNUC_NS
    has_ion = st_1.nspecies >= 4 && st_0.nspecies == st_1.nspecies
    (has_nuc || has_ion) || return Inf
    sph = is_spherical(cfg.mesh)
    dt_e = Inf
    @inbounds for j in 2:nz
        ρ_lo = st_1.rho[j - 1]
        ρ_hi = st_1.rho[j]
        min(ρ_lo, ρ_hi) >= 1.0e-10 || continue
        cs_j = sqrt(K_BOLTZ * max(st_1.T[j - 1], st_1.T[j], 1.0) / M_H)
        wj = st_1.w[j]
        wj > 0.0 || continue
        if has_nuc
            w_nb = 0.0
            j > 2  && (w_nb = max(w_nb, st_1.w[j - 1]))
            j < nz && (w_nb = max(w_nb, st_1.w[j + 1]))
            w_adj = max(wj, w_nb)
            is_new_w = st_0.w[j] <= 1.0e-9 * cs_j
            if w_adj > 1.0e-9 * cs_j && (is_new_w || (w_nb > 0.0 && wj < 0.25 * w_nb))
                dX_cur = 0.0
                for i in 1:NNUC_NS
                    dX1 = abs(st_1.Y_nuc[i, j] - st_1.Y_nuc[i, j - 1])
                    dX0 = is_new_w ? abs(st_0.Y_nuc[i, j] - st_0.Y_nuc[i, j - 1]) : 0.0
                    dXi = NUC_AA[i] * max(dX1, dX0)
                    dXi > dX_cur && (dX_cur = dXi)
                end
                if dX_cur >= 1.5e-5
                    dr_j = max(0.5 * (st_1.r[j + 1] - st_1.r[j - 1]), 1.0e-30)
                    dt_j = 1.20 * dr_j / max(w_adj, 1.0e-30)
                    dt_j < dt_e && (dt_e = dt_j)
                end
            end
        end
        if has_ion && wj > 1.0e-3 * cs_j
            w_in  = j > 2  ? st_1.w[j - 1] : 0.0
            w_out = j < nz ? st_1.w[j + 1] : 0.0
            is_out_bdy = w_out < 0.10 * wj
            is_in_bdy  = w_in  < 0.10 * wj
            if is_out_bdy || is_in_bdy
                dx_ion = _ion_face_jump(st_1.x_chem, j - 1, j)
                if dx_ion >= 0.35
                    Aj     = sph ? (4.0 * π * st_1.r[j]^2) : 1.0
                    ρ_f    = 0.5 * (ρ_lo + ρ_hi)
                    dm_lo  = ρ_lo * zone_volume(st_1.r[j - 1], st_1.r[j],     sph)
                    dm_hi  = ρ_hi * zone_volume(st_1.r[j],     st_1.r[j + 1], sph)
                    dm_mn  = min(dm_lo, dm_hi)
                    dt_cfl = (0.25 / dx_ion) * dm_mn / max(Aj * ρ_f * wj, 1.0e-30)
                    if dt > 0.0 && st_0.w[j] > 1.0e-4 * cs_j
                        k_dn   = st_1.T[j] <= st_1.T[j - 1] ? j : (j - 1)
                        k_up   = 2 * j - 1 - k_dn
                        dlnT   = max(log(max(st_1.T[k_dn], 1.0) / max(st_0.T[k_dn], 1.0)), 0.0)
                        dx_dn  = _ion_step_delta(st_0.x_chem, st_1.x_chem, k_dn)
                        dx_up  = _ion_step_delta(st_0.x_chem, st_1.x_chem, k_up)
                        dprog  = max(dx_dn, 0.5 * dx_up, 3.0 * dlnT)
                        rate_j = dprog / dt
                        p_cfl  = rate_j * dt_cfl
                        if dprog > 0.015 || p_cfl > 0.004
                            dt_obs  = max(0.03 / max(rate_j, 1.0e-30), 0.65 * dt_cfl)
                            w_cliff = clamp((max(dprog, 4.0 * p_cfl) - 0.025) / 0.05, 0.0, 1.0)
                            dt_ion  = (1.0 - w_cliff) * dt_obs + w_cliff * min(dt_obs, dt_cfl)
                            dt_ion < dt_e && (dt_e = dt_ion)
                        end
                    elseif st_0.w[j] <= 1.0e-4 * cs_j
                        dt_cfl < dt_e && (dt_e = dt_cfl)
                    end
                else
                    # Downstream convective-front handoff: when boundary cell `k_mid` is finishing ionization
                    # (`dx_ion(j) < 0.35`) while actively heating/ionizing/spinning up immediately upstream of
                    # an O(1) neutral cliff at `j_front` (`dx_ion(j_front) >= 0.35`), pace the handoff step to
                    # the downstream eddy mass-flux scale instead of releasing `Δt` 30× into the waking cliff.
                    j_front = (is_out_bdy && j < nz) ? (j + 1) : ((is_in_bdy && !is_out_bdy && j > 2) ? (j - 1) : 0)
                    if j_front > 0 && min(st_1.rho[j_front - 1], st_1.rho[j_front]) >= 1.0e-11
                        dx_fr = _ion_face_jump(st_1.x_chem, j_front - 1, j_front)
                        if dx_fr >= 0.35
                            k_mid  = j_front > j ? j : (j - 1)
                            ρf_lo  = st_1.rho[j_front - 1]
                            ρf_hi  = st_1.rho[j_front]
                            Af     = sph ? (4.0 * π * st_1.r[j_front]^2) : 1.0
                            ρ_ff   = 0.5 * (ρf_lo + ρf_hi)
                            dmf_lo = ρf_lo * zone_volume(st_1.r[j_front - 1], st_1.r[j_front],     sph)
                            dmf_hi = ρf_hi * zone_volume(st_1.r[j_front],     st_1.r[j_front + 1], sph)
                            dt_cfl_fr = (0.25 / dx_fr) * min(dmf_lo, dmf_hi) / max(Af * ρ_ff * wj, 1.0e-30)
                            if dt > 0.0 && st_0.w[j] > 1.0e-4 * cs_j
                                dlnT_m = max(log(max(st_1.T[k_mid], 1.0) / max(st_0.T[k_mid], 1.0)), 0.0)
                                dx_m   = _ion_step_delta(st_0.x_chem, st_1.x_chem, k_mid)
                                dlnw_j = max(log(wj / st_0.w[j]), 0.0)
                                dprog_m = max(dx_m, 2.5 * dlnT_m, 0.05 * dlnw_j)
                                rate_m  = dprog_m / dt
                                p_cfl_m = rate_m * dt_cfl_fr
                                if dprog_m > 0.015 || p_cfl_m > 0.003
                                    dt_obs_fr = max(0.015 / max(rate_m, 1.0e-30), dt_cfl_fr)
                                    w_fr      = clamp((max(dprog_m, 6.0 * p_cfl_m) - 0.020) / 0.04, 0.0, 1.0)
                                    dt_fr     = (1.0 - w_fr) * dt_obs_fr + w_fr * dt_cfl_fr
                                    dt_fr < dt_e && (dt_e = dt_fr)
                                end
                            elseif st_0.w[j] <= 1.0e-4 * cs_j
                                dt_cfl_fr < dt_e && (dt_e = dt_cfl_fr)
                            end
                        end
                    end
                end
            end
        end
    end
    return dt_e
end
