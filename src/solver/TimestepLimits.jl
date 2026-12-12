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
    (cfg.radiation.enabled && dt > 0.0) || return Inf
    nz = st_1.nz
    dt_c = Inf
    @inbounds for k in 1:nz
        ρ1 = st_1.rho[k]
        ρ1 >= 1.0e-11 || continue
        drk = st_1.r[k + 1] - st_1.r[k]
        (drk > 0.0 && ρ1 * drk >= 100.0) || continue
        T0 = st_n.T[k]
        T1 = st_1.T[k]
        (T0 > 0.0 && T1 > 0.0) || continue
        (max(T0, T1) >= 2800.0 && min(T0, T1) <= 11000.0) || continue
        dlnT = abs(log(T1 / T0))
        dlnT > 0.22 || continue
        dt_k = max(0.22 * dt / dlnT, 0.25 * dt)
        dt_k < dt_c && (dt_c = dt_k)
    end
    return dt_c
end

function _lagrangian_dt_phys(st::SimState, cfg::TitanConfig, bc::BoundarySpec; c_vol::Float64 = LAGRANGIAN_CVOL)
    cfg.mesh.mode == :lagrangian || return Inf
    nz  = st.nz
    sph = is_spherical(cfg.mesh)
    fix_in  = cfg.mesh.regular_centre || bc.inner_kind == :wall
    fix_out = bc.outer_kind in (:wall, :inflow)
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
