"""
TR-BDF2 (Bank et al. 1985) and θ / Backward-Euler time integrators with embedded
error control (`DTERR`), clean `SimState` rollback, and optional post-step nuclear
abundance burn + conservative turbulent mixing.
"""
module Trbdf2

using ..Config: TitanConfig
using ..State: SimState
using ..MeshMotion: is_spherical, zone_volume
using ..Gravity: grav_accel
using ..TDC: TDCPar, tdc_pturb
using ..NucNet: NS as NNUC_NS, burn!
using ..Mixing: mix_field!
using ..Residuals: BoundarySpec, EqLayout, OldStageData, build_old_stage, eval_eos
using ..NewtonKrylov: NKWorkspace, newton_solve!

# Bank et al. (1985) TR-BDF2 constants
const GAMMA = 2.0 - sqrt(2.0)
const A_BDF = 1.0 / (GAMMA * (2.0 - GAMMA))
const B_BDF = (1.0 - GAMMA)^2 / (GAMMA * (2.0 - GAMMA))
const C2    = (1.0 - GAMMA) / (2.0 - GAMMA)
const W_ERR = (1.0 - GAMMA) / 3.0

@inline _cb(y_gam::Float64, y_n::Float64) = y_gam + B_BDF * (y_gam - y_n)

"""
Build the combined BDF2 "old" state `y* = y_γ + B (y_γ - y_n)` on conserved quantities
(mass, gas internal energy, radiation energy, momentum, TDC turbulent velocity) plus
the exact `kstar` kinetic-energy compatibility term.
"""
function combine_bdf2_old(st_n::SimState, st_g::SimState, cfg::TitanConfig)
    nz  = st_n.nz
    ng  = st_n.ngroups
    sph = is_spherical(cfg.mesh)
    has_nuc = st_n.nnuc == NNUC_NS

    r_s = [_cb(st_g.r[j], st_n.r[j]) for j in 1:(nz + 1)]
    m_s = [_cb(st_g.m[j], st_n.m[j]) for j in 1:(nz + 1)]

    dV_n = [zone_volume(st_n.r[k], st_n.r[k + 1], sph) for k in 1:nz]
    dV_g = [zone_volume(st_g.r[k], st_g.r[k + 1], sph) for k in 1:nz]
    dV_s = [zone_volume(r_s[k],    r_s[k + 1],    sph) for k in 1:nz]

    dm_n  = [st_n.rho[k] * dV_n[k] for k in 1:nz]
    dm_g  = [st_g.rho[k] * dV_g[k] for k in 1:nz]
    dm_s  = [_cb(dm_g[k], dm_n[k]) for k in 1:nz]
    rho_s = [dm_s[k] / dV_s[k] for k in 1:nz]

    e_s = Vector{Float64}(undef, nz)
    T_s = Vector{Float64}(undef, nz)
    for k in 1:nz
        Yk = has_nuc ? view(st_n.Y_nuc, :, k) : nothing
        _, en_k, _ = eval_eos(st_n.rho[k], st_n.T[k], cfg; Y_nuc = Yk)
        _, eg_k, _ = eval_eos(st_g.rho[k], st_g.T[k], cfg; Y_nuc = Yk)
        me_s   = _cb(dm_g[k] * eg_k, dm_n[k] * en_k)
        e_s[k] = me_s / dm_s[k]
        T_s[k] = max(_cb(st_g.T[k], st_n.T[k]), 1e-30)
    end

    u_s = zeros(Float64, nz + 1)
    u_s[1]      = _cb(st_g.u[1], st_n.u[1])
    u_s[nz + 1] = _cb(st_g.u[nz + 1], st_n.u[nz + 1])
    for j in 2:nz
        Mn = 0.5 * (dm_n[j - 1] + dm_n[j])
        Mg = 0.5 * (dm_g[j - 1] + dm_g[j])
        Ms = 0.5 * (dm_s[j - 1] + dm_s[j])
        u_s[j] = _cb(Mg * st_g.u[j], Mn * st_n.u[j]) / Ms
    end

    kstar = zeros(Float64, nz)
    for j in 2:nz
        Mn = 0.5 * (dm_n[j - 1] + dm_n[j])
        Mg = 0.5 * (dm_g[j - 1] + dm_g[j])
        Ms = 0.5 * (dm_s[j - 1] + dm_s[j])
        dk = 0.5 * (_cb(Mg * st_g.u[j]^2, Mn * st_n.u[j]^2) - Ms * u_s[j]^2)
        kstar[j - 1] -= 0.5 * dk
        kstar[j]     -= 0.5 * dk
    end

    w_s = zeros(Float64, nz + 1)
    P_turb_s = zeros(Float64, nz)
    if cfg.convection.enabled
        par = TDCPar(α_p = 2.0 / 3.0, α_t = cfg.convection.alpha_t, α_D = cfg.convection.alpha_d)
        for j in 1:(nz + 1)
            w_s[j] = max(_cb(st_g.w[j], st_n.w[j]), 0.0)
        end
        for k in 1:nz
            P_turb_s[k] = tdc_pturb(w_s[k], w_s[k + 1], rho_s[k], par)
        end
        # Turbulent energy BDF2 compatibility term
        for j in 2:nz
            Mn = 0.5 * (dm_n[j - 1] + dm_n[j])
            Mg = 0.5 * (dm_g[j - 1] + dm_g[j])
            Ms = 0.5 * (dm_s[j - 1] + dm_s[j])
            dw = _cb(Mg * st_g.w[j]^2, Mn * st_n.w[j]^2) - Ms * w_s[j]^2
            kstar[j - 1] -= 0.5 * dw
            kstar[j]     -= 0.5 * dw
        end
    end

    E_vol_s = Matrix{Float64}(undef, ng, nz)
    E_s     = Matrix{Float64}(undef, ng, nz)
    F_s     = Matrix{Float64}(undef, ng, nz + 1)
    for g in 1:ng
        for k in 1:nz
            Ev = _cb(st_g.E[g, k] * dV_g[k], st_n.E[g, k] * dV_n[k])
            E_vol_s[g, k] = Ev
            E_s[g, k]     = max(Ev / dV_s[k], 1e-300)
        end
        for j in 1:(nz + 1)
            F_s[g, j] = _cb(st_g.F[g, j], st_n.F[g, j])
        end
    end

    return OldStageData(r_s, m_s, u_s, w_s, dV_s, dm_s, e_s, P_turb_s, E_vol_s, F_s, rho_s, T_s, E_s, kstar)
end

"""
Estimate normalized step error `err_norm` from `(y_n, y_γ, y_{n+1})` using the
second divided difference (curvatures in ρ, T, u, E_g, w). Values ≤ 1 meet `dterr_rtol`.
"""
function estimate_error(st_n::SimState, st_g::SimState, st_1::SimState, cfg::TitanConfig)
    rtol = cfg.solver.dterr_rtol
    nz   = st_n.nz
    ng   = st_n.ngroups
    has_nuc = st_n.nnuc == NNUC_NS
    emax = 0.0
    inv_g  = 1.0 / GAMMA
    inv_1g = 1.0 / (1.0 - GAMMA)
    fac    = (1.0 - GAMMA) / 3.0

    @inbounds for k in 1:nz
        e_rho = fac * abs((log(st_1.rho[k]) - log(st_g.rho[k])) * inv_1g -
                          (log(st_g.rho[k]) - log(st_n.rho[k])) * inv_g) / rtol
        e_T   = fac * abs((log(st_1.T[k])   - log(st_g.T[k]))   * inv_1g -
                          (log(st_g.T[k])   - log(st_n.T[k]))   * inv_g) / rtol
        emax = max(emax, e_rho, e_T)
        if ng > 0
            Etot_1 = 0.0
            for g in 1:ng; Etot_1 += st_1.E[g, k]; end
            efloor = 1e-8 * max(Etot_1, 1e-30)
            for g in 1:ng
                esc = max(st_1.E[g, k], st_g.E[g, k], st_n.E[g, k], efloor)
                e_E = fac * abs((st_1.E[g, k] - st_g.E[g, k]) * inv_1g -
                                (st_g.E[g, k] - st_n.E[g, k]) * inv_g) / (rtol * esc)
                emax = max(emax, e_E)
            end
        end
    end
    @inbounds for j in 2:nz
        Yj = has_nuc ? view(st_1.Y_nuc, :, j) : nothing
        _, _, cs_j = eval_eos(st_1.rho[j], st_1.T[j], cfg; Y_nuc = Yj)
        usc = max(abs(st_1.u[j]), abs(st_n.u[j]), cs_j, 1e-10)
        e_u = fac * abs((st_1.u[j] - st_g.u[j]) * inv_1g -
                        (st_g.u[j] - st_n.u[j]) * inv_g) / (rtol * usc)
        emax = max(emax, e_u)
        if cfg.convection.enabled
            wsc = max(abs(st_1.w[j]), abs(st_n.w[j]), cfg.convection.w_floor * cs_j, 1e-10)
            e_w = fac * abs((st_1.w[j] - st_g.w[j]) * inv_1g -
                            (st_g.w[j] - st_n.w[j]) * inv_g) / (rtol * wsc)
            emax = max(emax, e_w)
        end
    end
    return emax
end

"""Advance nuclear abundances & turbulent mixing after an accepted hydro step."""
function _post_step_composition!(st::SimState, cfg::TitanConfig, dt::Float64)
    nz = st.nz
    if cfg.microphysics.include_nucnet && st.nnuc == NNUC_NS
        Ycol = Vector{Float64}(undef, NNUC_NS)
        for k in 1:nz
            st.T[k] < 1.0e5 && continue
            @inbounds for i in 1:NNUC_NS; Ycol[i] = st.Y_nuc[i, k]; end
            burn!(Ycol, st.rho[k], st.T[k], dt)
            @inbounds for i in 1:NNUC_NS; st.Y_nuc[i, k] = Ycol[i]; end
        end
    end
    if cfg.convection.enabled && (st.nnuc > 0 || st.nspecies > 0)
        sph = is_spherical(cfg.mesh)
        ell = zeros(Float64, nz + 1)
        for j in 2:nz
            rho_j = 0.5 * (st.rho[j - 1] + st.rho[j])
            Yj    = st.nnuc == NNUC_NS ? view(st.Y_nuc, :, j) : nothing
            p_m, e_m, _ = eval_eos(st.rho[j - 1], st.T[j - 1], cfg; Y_nuc = Yj)
            p_p, e_p, _ = eval_eos(st.rho[j],     st.T[j],     cfg; Y_nuc = Yj)
            P_j = 0.5 * (p_m + p_p)
            g_r = grav_accel(st.r[j], st.m[j], rho_j, P_j, 0.5 * (e_m + e_p), cfg.hydro.gravity, sph)
            g_e = sqrt(g_r * g_r + 1e-20)
            HP  = P_j / (rho_j * g_e)
            HP  = sph ? (HP * st.r[j] / (HP + st.r[j])) : HP
            ell[j] = cfg.convection.alpha_mlt * HP
        end
        st.nnuc > 0     && mix_field!(st.Y_nuc,  st, ell, cfg, dt)
        st.nspecies > 0 && mix_field!(st.x_chem, st, ell, cfg, dt)
    end
    return st
end

"""
Advance `st` by one accepted time step (with automatic retry halving, BE fallback on
TR-BDF2 shock stiffness, error-controlled `dt_next`, and optional post-step nuclear
burning + turbulent mixing).
"""
function advance_step!(st::SimState, nk::NKWorkspace, cfg::TitanConfig, bc::BoundarySpec,
                       L::EqLayout; dt_cap::Float64 = Inf, u_grid_prescribed = nothing,
                       evolve_composition::Bool = true)
    st_n = copy(st)
    st_g = copy(st)
    dt = min(st.dt_next, cfg.solver.dt_max, dt_cap)
    dt = max(dt, cfg.solver.dt_min)

    for _ in 1:cfg.solver.max_retries
        use_be = (cfg.solver.integrator == :be) || (st.ctrl.be_fallback_left > 0)

        if !use_be
            copyto!(st_g, st_n)
            old_n = build_old_stage(st_n, cfg)
            if cfg.mesh.mode == :lagrangian
                @. st_g.r = st_n.r + st_n.u * (GAMMA * dt)
            end
            res1 = newton_solve!(st_g, old_n, nk, cfg, bc, L, GAMMA * dt, 0.5; u_grid_prescribed)

            if res1.converged
                copyto!(st, st_g)
                if cfg.mesh.mode == :lagrangian
                    @. st.r = st_g.r + st_g.u * ((1.0 - GAMMA) * dt)
                end
                old_s = combine_bdf2_old(st_n, st_g, cfg)
                res2 = newton_solve!(st, old_s, nk, cfg, bc, L, C2 * dt, 1.0; u_grid_prescribed)

                if res2.converged
                    err = estimate_error(st_n, st_g, st, cfg)
                    if err <= 1.2 || dt <= cfg.solver.dt_min * 1.01
                        evolve_composition && _post_step_composition!(st, cfg, dt)
                        st.step += 1
                        st.time += dt
                        st.dt    = dt
                        fac = err > 0.0 ? clamp(0.9 * err^(-1.0 / 3.0), 0.5, 1.5) : 1.5
                        st.dt_next = clamp(dt * fac, cfg.solver.dt_min, cfg.solver.dt_max)
                        st.ctrl.dt_prev  = dt
                        st.ctrl.err_prev = err
                        st.ctrl.n_accept += 1
                        return (ok = true, dt_used = dt, mode = :trbdf2,
                                niters = res1.niters + res2.niters, err_est = err)
                    else
                        copyto!(st, st_n)
                        st.ctrl.n_reject_err += 1
                        fac = clamp(0.8 * err^(-1.0 / 3.0), 0.2, 0.7)
                        dt = max(dt * fac, cfg.solver.dt_min)
                        continue
                    end
                end
            end

            copyto!(st, st_n)
            old_n = build_old_stage(st_n, cfg)
            if cfg.mesh.mode == :lagrangian
                @. st.r = st_n.r + st_n.u * dt
            end
            res_be = newton_solve!(st, old_n, nk, cfg, bc, L, dt, 1.0; u_grid_prescribed)
            if res_be.converged
                evolve_composition && _post_step_composition!(st, cfg, dt)
                st.step += 1
                st.time += dt
                st.dt    = dt
                st.dt_next = clamp(dt * 1.15, cfg.solver.dt_min, cfg.solver.dt_max)
                st.ctrl.dt_prev = dt
                st.ctrl.be_fallback_left = 3
                st.ctrl.n_accept += 1
                return (ok = true, dt_used = dt, mode = :be_fallback,
                        niters = res_be.niters, err_est = 0.0)
            end
        else
            copyto!(st, st_n)
            old_n = build_old_stage(st_n, cfg)
            θ = cfg.solver.integrator == :be ? cfg.solver.theta_be : 1.0
            if cfg.mesh.mode == :lagrangian
                @. st.r = st_n.r + st_n.u * dt
            end
            res_be = newton_solve!(st, old_n, nk, cfg, bc, L, dt, θ; u_grid_prescribed)
            if res_be.converged
                evolve_composition && _post_step_composition!(st, cfg, dt)
                st.step += 1
                st.time += dt
                st.dt    = dt
                relchg = 0.0
                @inbounds for k in 1:st.nz
                    relchg = max(relchg, abs(log(st.rho[k] / st_n.rho[k])), abs(log(st.T[k] / st_n.T[k])))
                end
                fac = relchg > 0.0 ? clamp(0.05 / relchg, 0.5, 1.35) : 1.35
                st.dt_next = clamp(dt * fac, cfg.solver.dt_min, cfg.solver.dt_max)
                st.ctrl.dt_prev = dt
                st.ctrl.be_fallback_left = max(0, st.ctrl.be_fallback_left - 1)
                st.ctrl.n_accept += 1
                return (ok = true, dt_used = dt, mode = :be,
                        niters = res_be.niters, err_est = relchg)
            end
        end

        copyto!(st, st_n)
        st.ctrl.n_reject_newton += 1
        dt *= 0.5
        if dt < cfg.solver.dt_min
            return (ok = false, dt_used = dt, mode = :failed, niters = 0, err_est = Inf)
        end
    end
    copyto!(st, st_n)
    return (ok = false, dt_used = dt, mode = :max_retries, niters = 0, err_est = Inf)
end

export GAMMA, A_BDF, B_BDF, C2, combine_bdf2_old, estimate_error, advance_step!

end # module Trbdf2
