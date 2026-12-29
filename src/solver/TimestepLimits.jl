"""
Hydrostatic-safe physical timestep bound for pure `:lagrangian` mesh motion:

    dt_phys = c_vol * min_{k: compressing} min(V_k / (-dV_k/dt), Δr_k / (u_k - u_{k+1}))

with `c_vol = 0.40` (at most 40% Lagrangian cell volume/width compression per step).

- Identically `Inf` in `:eulerian`, `:prescribed`, and `:adaptive` ALE modes.
- Identically `Inf` in static or expanding zones (`dV_k/dt ≥ 0`), and `~ t_KH` (`10¹⁰–10¹² s`)
  inside quasi-hydrostatic stellar interiors of any mass (`10⁻³–10⁵ M☉`), so it never throttles
  late accretion-shock or big-star Kelvin–Helmholtz / nuclear integrations.
- During self-similar free-fall collapse or when a `:lagrangian` shell enters a standing accretion
  shock, prevents `dt_next` from overshooting the Lagrangian cell-inversion / truncation threshold.
"""
const LAGRANGIAN_CVOL = 0.40

@noinline function _convective_wakeup_dt_cap(st_n::SimState, st_1::SimState, cfg::TitanConfig, dt::Float64)
    cfg.convection.enabled || return Inf
    nz = st_1.nz
    nz >= 2 || return Inf
    dt_c = Inf
    @inbounds for j in 2:nz
        w1 = st_1.w[j]
        w1 > 0.0 || continue
        Tj = max(st_1.T[j - 1], st_1.T[j], 1.0)
        cs_est = 1.5e4 * sqrt(Tj)
        st_n.w[j] < 0.015 * cs_est || continue
        w_thr  = max(1.0e-3 * cs_est, 8.0 * cfg.convection.w_floor * cs_est)
        w1 > w_thr || continue
        wn = max(st_n.w[j], 0.5 * w_thr)
        if w1 > 1.60 * wn
            lg = log(w1 / wn)
            dt_g = dt * clamp(0.85 / lg, 0.35, 1.0)
            dt_g < dt_c && (dt_c = dt_g)
        end
    end
    return dt_c
end

"""
Equation-intrinsic conservation & constitutive-stiffness timestep bound (`_thermal_cliff_dt_cap`).

Uses purely dimensionless properties of the PDE conservation laws and constitutive opacity
operator across `1:nz` (zero problem-specific temperature windows, column-density windows,
or shock-index heuristics):
1. Fixed-Eulerian continuity positivity (`dt_dr`, `dt_drop`, `dt_cav`) from the graded mass fluxes.
2. Photospheric thermal-boundary-layer optical-depth pacing (`W_ph(τ_ext) * |Δln τ_k|`),
   amplified smoothly by positive radiative thermal-instability gain
   `G_κ = max(W_ph(τ_ext) * (∂ln χ_R / ∂ln T) - 4, 0)` whenever heating approaches an opacity fold.
3. Coupled matter-bearing (`ρ k_B T / m_H ≳ a T⁴`, `τ_ext ≳ 0.05`) relative temperature,
   ionization/dissociation, and compressional density pacing across all zones.
"""
@noinline function _thermal_cliff_dt_cap(st_n::SimState, st_1::SimState, cfg::TitanConfig, dt::Float64)
    dt > 0.0 || return Inf
    nz = st_1.nz
    is_eul = cfg.mesh.mode != :lagrangian
    is_fixed_eul = cfg.mesh.mode == :eulerian
    rc1 = is_fixed_eul ? [0.5 * (st_1.r[m] + st_1.r[m + 1]) for m in 1:nz] : Float64[]
    sph = is_spherical(cfg.mesh)
    rad_on = cfg.radiation.enabled
    has_nuc0 = st_n.nnuc == NNUC_NS
    has_nuc1 = st_1.nnuc == NNUC_NS

    τ0_vec = rad_on ? Vector{Float64}(undef, nz) : Float64[]
    τ1_vec = rad_on ? Vector{Float64}(undef, nz) : Float64[]
    τ_ext  = rad_on ? Vector{Float64}(undef, nz) : Float64[]
    if rad_on
        τ_acc = 0.0
        @inbounds for k in nz:-1:1
            ρ0 = st_n.rho[k]; T0 = st_n.T[k]; dr0 = st_n.r[k + 1] - st_n.r[k]
            ρ1 = st_1.rho[k]; T1 = st_1.T[k]; dr1 = st_1.r[k + 1] - st_1.r[k]
            t0 = 0.0
            if ρ0 > 0.0 && T0 > 0.0 && dr0 > 0.0
                Yk0 = has_nuc0 ? view(st_n.Y_nuc, :, k) : nothing
                χ0, _, _ = eval_opacity(ρ0, T0, cfg; Y_nuc = Yk0)
                isfinite(χ0) && χ0 > 0.0 && (t0 = χ0 * ρ0 * dr0)
            end
            t1 = 0.0
            if ρ1 > 0.0 && T1 > 0.0 && dr1 > 0.0
                Yk1 = has_nuc1 ? view(st_1.Y_nuc, :, k) : nothing
                χ1, _, _ = eval_opacity(ρ1, T1, cfg; Y_nuc = Yk1)
                isfinite(χ1) && χ1 > 0.0 && (t1 = χ1 * ρ1 * dr1)
            end
            τ0_vec[k] = t0
            τ1_vec[k] = t1
            τ_acc += t1
            τ_ext[k] = τ_acc
        end
    end

    dt_c = Inf
    @inbounds for k in 1:nz
        ρ0 = st_n.rho[k]
        ρ1 = st_1.rho[k]
        if is_eul && ρ0 > 0.0 && ρ1 > 3.0 * ρ0 && rad_on
            inflow_cliff = (k > 1  && st_1.u[k]     > 0.0 && st_1.rho[k - 1] > 100.0 * ρ1) ||
                           (k < nz && st_1.u[k + 1] < 0.0 && st_1.rho[k + 1] > 100.0 * ρ1)
            if inflow_cliff
                dt_cav = max(1.10 * dt / log(ρ1 / ρ0), 0.25 * dt)
                dt_cav < dt_c && (dt_c = dt_cav)
            end
        end
        if is_fixed_eul && ρ0 > 0.0 && ρ1 > 0.0
            # Crank–Nicolson Stage-1 (θ = 0.5, γ = 0.5858) fixed-Eulerian mass-draining positivity bound
            # evaluated with the same graded material fluxes as the mass residual.
            uL = st_1.u[k]; uR = st_1.u[k + 1]
            has_out = (k > 1 && uL < 0.0) || (k < nz && uR > 0.0)
            if has_out
                AL = sph ? (4.0 * π * st_1.r[k]^2)     : 1.0
                AR = sph ? (4.0 * π * st_1.r[k + 1]^2) : 1.0
                fL = k > 1  ? AL * uL * graded_face(st_1.rho, st_1.r, rc1, uL, k,     nz) : 0.0
                fR = k < nz ? AR * uR * graded_face(st_1.rho, st_1.r, rc1, uR, k + 1, nz) : 0.0
                md_drain = fR - fL
                if md_drain > 0.0
                    dm_k = ρ1 * zone_volume(st_1.r[k], st_1.r[k + 1], sph)
                    dt_dr = max(2.20 * dm_k / md_drain, 0.35 * dt)
                    dt_dr < dt_c && (dt_c = dt_dr)
                end
            end
            if ρ0 > 2.20 * ρ1
                dt_drop = max(1.05 * dt / log(ρ0 / ρ1), 0.35 * dt)
                dt_drop < dt_c && (dt_c = dt_drop)
            end
        end
        rad_on || continue
        (ρ0 > 0.0 && ρ1 > 0.0) || continue
        T0 = st_n.T[k]
        T1 = st_1.T[k]
        (T0 > 0.0 && T1 > 0.0) || continue

        # Dimensionless matter-to-actual-radiation thermal energy share: skips tenuous outer radiation-bath
        # halos (`ρ k_B T / m_H << E_rad`) without skipping optically thin hot H II / envelope gas where `E_rad << a T⁴`.
        egas_est = (2.0 * K_BOLTZ / M_H) * ρ1 * T1
        erad_lte = A_RAD * (T1 * T1)^2
        erad_act = if st_1.ngroups > 0
            s_e = 0.0
            for g in 1:st_1.ngroups
                s_e += st_1.E[g, k]
            end
            s_e
        else
            erad_lte
        end
        η_act = egas_est / max(egas_est + erad_act, 1.0e-300)
        η_act >= 1.0e-3 || continue

        # Coupled ionization / dissociation front propagation pacing across all matter-bearing shells
        # (independent of Rosseland continuum optical depth `τ_ext`, since UV/LW fronts sit at `τ_R << 0.05` while `τ_UV >> 1`).
        if st_1.nspecies >= 3
            dx_ion = max(abs(st_1.x_chem[I_HP, k] - st_n.x_chem[I_HP, k]),
                         abs(st_1.x_chem[I_H2, k] - st_n.x_chem[I_H2, k]),
                         abs(st_1.x_chem[I_HEP, k] - st_n.x_chem[I_HEP, k]),
                         st_1.nspecies >= 4 ? abs(st_1.x_chem[I_HEPP, k] - st_n.x_chem[I_HEPP, k]) : 0.0)
            if dx_ion > 0.15
                dt_ion = max((0.30 / dx_ion) * dt, 0.30 * dt)
                dt_ion < dt_c && (dt_c = dt_ion)
            end
        end

        τc = τ_ext[k]
        τc > 1.0e-3 || continue
        w_th = τc / (τc + 0.05)
        W_ph = (τc / 0.15) / (1.0 + (τc / 0.15) + (τc / 150.0)^2)

        t0 = τ0_vec[k]
        t1 = τ1_vec[k]
        if W_ph > 0.05 && t0 > 0.0 && t1 > 0.0
            # Dimensionless PDE radiative cooling share `Θ_rad = Δt / τ_rad,k`:
            # opacity changes `Δln τ_k` only drive thermal-cliff stiffness when radiative transport
            # across `A_{k+1}` can exchange an `O(1)` fraction of the zone's gas thermal energy within `Δt`.
            Vk = zone_volume(st_1.r[k], st_1.r[k + 1], sph)
            Ak = sph ? (4.0 * π * st_1.r[k + 1]^2) : 1.0
            F_diff = 0.25 * C_LIGHT * erad_lte / (1.0 + τc)
            Θ_rad  = (Ak * F_diff * dt) / max(Vk * egas_est, 1.0e-300)
            f_rad  = Θ_rad / (1.0 + Θ_rad)
            dlntau = abs(log(t1 / t0))
            if f_rad * W_ph * dlntau > 1.0e-3
                G_kap = 0.0
                if T1 > T0 && t1 > t0
                    Yk1 = has_nuc1 ? view(st_1.Y_nuc, :, k) : nothing
                    χp, _, _ = eval_opacity(ρ1, 1.01 * T1, cfg; Y_nuc = Yk1)
                    χm, _, _ = eval_opacity(ρ1, 0.99 * T1, cfg; Y_nuc = Yk1)
                    if isfinite(χp) && isfinite(χm) && χp > 0.0 && χm > 0.0
                        kap_T = log(χp / χm) / log(1.01 / 0.99)
                        # Eddington / κ-valve radiative diffusion thermal instability threshold (`∂ln(T⁴/τ)/∂ln T < 0`)
                        G_kap = max(W_ph * kap_T - 4.0, 0.0)
                    end
                end
                dtau_eff = f_rad * W_ph * dlntau * (1.0 + 0.35 * G_kap)
                # Evaluate above `0.5 * 0.40` (where `(0.40 / dtau_eff) * dt = 2.0 * dt > 1.50 * dt`)
                # so `min(dt * fac, dt_c)` is C⁰-continuous across `[1.0 * dt, 1.5 * dt]` with zero ceiling bounce.
                if dtau_eff > 0.20
                    dt_tau = max((0.40 / dtau_eff) * dt, 0.25 * dt)
                    dt_tau < dt_c && (dt_c = dt_tau)
                end
            end
        end

        dlnT_eff = w_th * abs(log(T1 / T0))
        if dlnT_eff > 0.11
            dt_k = max((0.22 / dlnT_eff) * dt, 0.25 * dt)
            dt_k < dt_c && (dt_c = dt_k)
        end
        if st_1.nspecies >= 3 && w_th >= 0.50
            dx_ph = w_th * max(abs(st_1.x_chem[1, k] - st_n.x_chem[1, k]),
                               abs(st_1.x_chem[3, k] - st_n.x_chem[3, k]))
            if dx_ph > 0.11
                dt_rec = max((0.22 / dx_ph) * dt, 0.25 * dt)
                dt_rec < dt_c && (dt_c = dt_rec)
            end
        end
        if is_eul && st_1.u[k] > st_1.u[k + 1]
            dlnρ_eff = w_th * abs(log(ρ1 / ρ0))
            if dlnρ_eff > 0.15
                dt_r = max((0.30 / dlnρ_eff) * dt, 0.30 * dt)
                dt_r < dt_c && (dt_c = dt_r)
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
