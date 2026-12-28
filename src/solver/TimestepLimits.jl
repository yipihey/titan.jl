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

function _convective_wakeup_dt_cap(st_n::SimState, st_1::SimState, cfg::TitanConfig, dt::Float64)
    cfg.convection.enabled || return Inf
    nz = st_1.nz
    nz >= 2 || return Inf
    wmax_n = 0.0
    wmax_1 = 0.0
    @inbounds for j in 2:nz
        st_n.w[j] > wmax_n && (wmax_n = st_n.w[j])
        st_1.w[j] > wmax_1 && (wmax_1 = st_1.w[j])
    end
    wmax_1 > 1.50 * max(wmax_n, 1.0e-10) || return Inf
    dt_c = Inf
    @inbounds for j in 2:nz
        w1 = st_1.w[j]
        w1 >= 0.80 * wmax_1 || continue
        Tj = max(st_1.T[j - 1], st_1.T[j], 1.0)
        cs_est = 1.5e4 * sqrt(Tj)
        wmax_n < 0.02 * cs_est || continue
        w_thr  = max(6.0e-4 * cs_est, 6.0 * cfg.convection.w_floor * cs_est)
        w1 > w_thr || continue
        wn = max(st_n.w[j], 0.5 * w_thr)
        if w1 > 1.50 * wn
            lg = log(w1 / wn)
            dt_g = dt * clamp(0.80 / lg, 0.35, 1.0)
            dt_g < dt_c && (dt_c = dt_g)
        end
    end
    return dt_c
end

"""
Smooth temperature-change predictor cap across the steep primordial H⁻ / H-recombination
photospheric opacity cliff (`2,800 K <= T <= 11,000 K`, where `|∂ln κ_R / ∂ln T| ~ 10–15`
at photospheric densities `ρ >= 1e-11 g cm⁻³` and column `ρ Δr >= 100 g cm⁻²`).

Prevents high-branch steps from jumping blindly across the entire H⁻ opacity turn-on
(or inward KH photosphere retreat) and suffering multi-retry Newton failures, while returning
`Inf` in tenuous H II breakout envelopes, hot interiors, and cold collapse zones.
"""
function _thermal_cliff_dt_cap(st_n::SimState, st_1::SimState, cfg::TitanConfig, dt::Float64)
    dt > 0.0 || return Inf
    nz = st_1.nz
    is_eul = cfg.mesh.mode != :lagrangian
    is_fixed_eul = cfg.mesh.mode == :eulerian
    rc1 = is_fixed_eul ? [0.5 * (st_1.r[m] + st_1.r[m + 1]) for m in 1:nz] : Float64[]
    k_shock_pair = is_fixed_eul ? _accretion_shock_pair(st_n, st_1) : 0
    sph = is_spherical(cfg.mesh)
    dt_c = Inf
    if sph && k_shock_pair > 0 && k_shock_pair + 2 <= nz
        kp1 = k_shock_pair + 1
        r_in  = st_1.r[kp1]
        r_out = st_1.r[kp1 + 1]
        if r_in > 0.0 && r_out > r_in
            ln_q = log(r_out / r_in)
            m_smooth = st_1.m[k_shock_pair]
            for m in k_shock_pair:min(kp1, nz)
                Tm = st_1.T[m]
                w_m = Tm <= 4000.0 ? 0.0 : (Tm >= 9000.0 ? 1.0 : ((Tm - 4000.0) / 5000.0))
                m_smooth += w_m * max(st_1.m[m + 1] - st_1.m[m], 0.0)
            end
            j1 = kp1 + 1
            j2 = min(kp1 + 2, nz)
            ρ_f1 = 0.5 * (st_1.rho[j1 - 1] + st_1.rho[j1])
            ρ_f2 = 0.5 * (st_1.rho[j2 - 1] + st_1.rho[j2])
            md1 = -4.0 * π * st_1.r[j1]^2 * ρ_f1 * st_1.u[j1]
            md2 = -4.0 * π * st_1.r[j2]^2 * ρ_f2 * st_1.u[j2]
            md_in = 0.5 * (max(md1, 0.0) + max(md2, 0.0))
            if m_smooth > 0.0 && md_in > 0.0
                dt_swell = 0.080 * m_smooth * ln_q / md_in
                dt_swell < dt_c && (dt_c = dt_swell)
            end
        end
    end
    @inbounds for k in 1:nz
        ρ0 = st_n.rho[k]
        ρ1 = st_1.rho[k]
        if is_eul && ρ0 > 0.0 && ρ1 > 3.0 * ρ0 && cfg.radiation.enabled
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
            # eliminates fictitious O(Δr) donor-cell draining ceilings in quasi-steady power-law infall
            # while catching genuine cell-evacuation steps before Stage-1 density positivity fails.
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
        cfg.radiation.enabled || continue
        ρ1 >= 5.0e-10 || continue
        drk = st_1.r[k + 1] - st_1.r[k]
        col_k = ρ1 * drk
        (drk > 0.0 && col_k >= 0.8) || continue
        T0 = st_n.T[k]
        T1 = st_1.T[k]
        (T0 > 0.0 && T1 > 0.0) || continue
        (max(T0, T1) >= 2800.0 && min(T0, T1) <= 25000.0) || continue
        if k_shock_pair > 0 && (k == k_shock_pair || k == k_shock_pair + 1)
            # Only pace `k_shock_pair + 1` when its column is translucent/photospheric
            # (`10 <= ρ Δr <= 2.2e4 g cm⁻²`, τ_R ~ O(0.5–15) in primordial gas before H⁻ turns on).
            # Optically deep adiabatic/viscous shock zones (`ρ Δr > 2.2e4 g cm⁻²`, early swelling)
            # follow the smooth `dt_swell` envelope undisturbed. Use C⁰-continuous proportional
            # pacing (`= dt` at `dT_sw == dT_lim`, no 0.85 step-down discontinuity) to prevent
            # 1.20x/0.85x limit-cycle sawtoothing.
            if k == k_shock_pair + 1 && 10.0 <= col_k <= 2.2e4 && 3600.0 <= T1 <= 7200.0
                dT_sw = T1 - T0
                dT_lim = 300.0
                dT_eff = (3850.0 <= T1 <= 4550.0 && dT_sw > 0.0) ?
                         dT_sw * exp(clamp((T1 - 3850.0) / 220.0, 0.0, 1.8)) : dT_sw
                if dT_eff > dT_lim
                    dt_sw_cliff = max((dT_lim / dT_eff) * dt, 0.45 * dt)
                    dt_sw_cliff < dt_c && (dt_c = dt_sw_cliff)
                end
            end
            continue
        end
        dlnT = abs(log(T1 / T0))
        if dlnT > 0.22
            dt_k = max(0.22 * dt / dlnT, 0.25 * dt)
            dt_k < dt_c && (dt_c = dt_k)
        end
        # Proactive Frank-Kamenetskii radiative H⁻ cliff pacing in translucent/photospheric shells
        # (`10 <= ρ Δr <= 2.2e4 g cm⁻²`, 4850 ≤ T ≤ 6600 K), C⁰-continuous at `dT_heat == 40 K`
        # and inactive in optically deep adiabatic interiors (`ρ Δr > 2.2e4 g cm⁻²`).
        dT_heat = T1 - T0
        if 10.0 <= col_k <= 2.2e4 && dT_heat > 40.0 && 4850.0 <= T1 <= 6600.0
            T_s = 150.0
            dt_fk = max((40.0 / dT_heat) * dt * exp(-(dT_heat - 40.0) / T_s), 0.20 * dt)
            dt_fk < dt_c && (dt_c = dt_fk)
        end
        if st_1.nspecies >= 3
            dx_ph = max(abs(st_1.x_chem[1, k] - st_n.x_chem[1, k]),
                        abs(st_1.x_chem[3, k] - st_n.x_chem[3, k]))
            if dx_ph > 0.22
                dt_rec = max(0.22 * dt / dx_ph, 0.25 * dt)
                dt_rec < dt_c && (dt_c = dt_rec)
            end
        end
        if is_eul && st_1.u[k] > st_1.u[k + 1] && st_n.rho[k] > 0.0
            dlnρ = abs(log(ρ1 / st_n.rho[k]))
            if dlnρ > 0.35
                dt_r = max(0.35 * dt / dlnρ, 0.25 * dt)
                dt_r < dt_c && (dt_c = dt_r)
            end
        end
    end
    return dt_c
end

function _lagrangian_dt_phys(st::SimState, cfg::TitanConfig, bc::BoundarySpec; c_vol::Float64 = LAGRANGIAN_CVOL)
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
