"""
TR-BDF2 (Bank et al. 1985) and θ / Backward-Euler time integrators with embedded
error control (`DTERR`) and clean `SimState` rollback for Titan.jl v2.

All nuclear burning (`Y_nuc`) and turbulent mixing (`x_chem`, `Y_nuc`) are solved
implicitly inside the coupled Newton rows (`Residuals.jl`) — ZERO post-step operator
splitting of `burn!` or `mix_field!`.
"""
module Trbdf2

using ..Constants: A_RAD, M_SUN, titan_pfor
using ..Config: TitanConfig
using ..State: SimState
using ..MeshMotion: is_spherical, zone_volume, adaptive_grid_velocity
using ..MultigroupRad: planck_group_fracs!
using ..TDC: TDCPar, tdc_pturb
using ..NucNet: NS as NNUC_NS, AA as NUC_AA, I_P, I_D, I_HE3, I_HE4
using ..H2Levels: DEFAULT_H2_MODEL
using ..H2Lines: H2ALIWorkspace, solve_h2_ali!
using ..PrimordialNet: I_HP, I_H2, I_HEP, I_HEPP, I_DP, I_HD, D_OVER_H, species_densities
using ..Residuals: BoundarySpec, EqLayout, OldStageData, _lte_tab_for, build_old_stage, eval_eos, state_lyman_cols
using ..NewtonKrylov: NKWorkspace, newton_solve!
using ..FreeEnergyEOS: EOSConvergenceError

# Bank et al. (1985) TR-BDF2 constants
const GAMMA = 2.0 - sqrt(2.0)
const A_BDF = 1.0 / (GAMMA * (2.0 - GAMMA))
const B_BDF = (1.0 - GAMMA)^2 / (GAMMA * (2.0 - GAMMA))
const C2    = (1.0 - GAMMA) / (2.0 - GAMMA)
const W_ERR = (1.0 - GAMMA) / 3.0

@inline _cb(y_gam::Float64, y_n::Float64) = y_gam + B_BDF * (y_gam - y_n)

include("StageHistory.jl")
include("ErrorControl.jl")
"""
Optional post-step H₂ ro-vibrational ALI warm-start update (nuclear burning and turbulent
mixing are solved implicitly inside `Residuals.residual!`, never operator-split here!).
"""
function _post_step_diagnostics!(st::SimState, cfg::TitanConfig)
    nz = st.nz
    if cfg.microphysics.include_h2_ali && st.nh2lev == length(DEFAULT_H2_MODEL.levels) && st.nspecies >= 4
        ws = H2ALIWorkspace(nz, DEFAULT_H2_MODEL)
        copyto!(ws.pops, st.h2_pops)
        nH  = Vector{Float64}(undef, nz); nH2 = Vector{Float64}(undef, nz)
        nHe = Vector{Float64}(undef, nz); nHp = Vector{Float64}(undef, nz)
        ne  = Vector{Float64}(undef, nz); chi_c = zeros(Float64, nz)
        X = cfg.microphysics.x_primordial; Y = cfg.microphysics.y_primordial
        inc_D = cfg.microphysics.include_deuterium && st.nspecies >= 6
        has_y = st.nnuc == NNUC_NS
        for k in 1:nz
            X_k = has_y ? (NUC_AA[I_P] * st.Y_nuc[I_P, k] + NUC_AA[I_D] * st.Y_nuc[I_D, k]) : X
            Y_k = has_y ? (NUC_AA[I_HE3] * st.Y_nuc[I_HE3, k] + NUC_AA[I_HE4] * st.Y_nuc[I_HE4, k]) : Y
            doh_k = (has_y && inc_D) ? Residuals._doh_from_yp_yd(st.Y_nuc[I_P, k], st.Y_nuc[I_D, k]) : D_OVER_H
            xDp_k = inc_D ? st.x_chem[I_DP, k] : 0.0
            xHD_k = inc_D ? st.x_chem[I_HD, k] : 0.0
            sp = species_densities(st.rho[k], X_k, Y_k, st.x_chem[I_HP, k], st.x_chem[I_H2, k],
                                   st.x_chem[I_HEP, k], st.x_chem[I_HEPP, k];
                                   xDp = xDp_k, xHD = xHD_k, include_D = inc_D, d_over_h = doh_k)
            nH[k] = sp.nH; nH2[k] = sp.nH2; nHe[k] = sp.nHe; nHp[k] = sp.nHp; ne[k] = sp.ne
            chi_c[k] = 1e-45 * sp.nH2 * sp.nH2
        end
        solve_h2_ali!(ws, st.r, st.T, nH, nH2, nHe, nHp, ne, chi_c;
                      u = st.u, T_cmb = cfg.radiation.t_cmb, max_iter = 6, warm_start = true)
        copyto!(st.h2_pops, ws.pops)
    end
    return st
end

include("TimestepLimits.jl")
function _predict_lagrangian!(st_p::SimState, st_0::SimState, cfg::TitanConfig, bc::BoundarySpec, dt_s::Float64)
    cfg.mesh.mode == :lagrangian || return nothing
    nz = st_0.nz; nb = nz + 1
    sph = is_spherical(cfg.mesh)
    lte_tab = _lte_tab_for(cfg, st_0)

    p0     = Vector{Float64}(undef, nz)
    e0     = Vector{Float64}(undef, nz)
    cs0    = Vector{Float64}(undef, nz)
    eos_ok = Vector{Bool}(undef, nz)
    titan_pfor(nz) do k
        Yk = st_0.nnuc == NNUC_NS ? view(st_0.Y_nuc, :, k) : nothing
        xk = st_0.nspecies > 0 ? view(st_0.x_chem, :, k) : nothing
        try
            pk, ek, csk = eval_eos(st_0.rho[k], st_0.T[k], cfg; Y_nuc = Yk, x_chem = xk, lte_tab)
            if isfinite(pk) && isfinite(ek) && isfinite(csk) && csk > 0.0
                p0[k] = pk; e0[k] = ek; cs0[k] = csk; eos_ok[k] = true
            else
                p0[k] = 0.0; e0[k] = 0.0; cs0[k] = 0.0; eos_ok[k] = false
            end
        catch e
            e isa EOSConvergenceError || rethrow()
            p0[k] = 0.0; e0[k] = 0.0; cs0[k] = 0.0; eos_ok[k] = false
        end
    end

    @inbounds for j in 1:nb
        if j == 1 && (cfg.mesh.regular_centre || bc.inner_kind == :wall)
            st_p.r[1] = st_0.r[1]
        elseif j == nb && bc.outer_kind in (:wall, :inflow)
            st_p.r[nb] = st_0.r[nb]
        else
            cs_j = j == 1 ? cs0[1] : (j == nb ? cs0[nz] : max(cs0[j - 1], cs0[j]))
            dr_j = if j == 1
                st_0.r[2] - st_0.r[1]
            elseif j == nb
                st_0.r[nb] - st_0.r[nz]
            else
                min(st_0.r[j] - st_0.r[j - 1], st_0.r[j + 1] - st_0.r[j])
            end
            w_pred = 1.0
            if cs_j > 0.0 && dr_j > 0.0
                t_snd = dr_j / cs_j
                if dt_s > t_snd
                    mach = abs(st_0.u[j]) / cs_j
                    m4 = (mach * mach)^2
                    c_rat2 = (dt_s / t_snd)^2
                    w_pred = (m4 + 1.0 / c_rat2) / (m4 + 1.0)
                end
            end
            st_p.r[j] = w_pred == 1.0 ? (st_0.r[j] + st_0.u[j] * dt_s) :
                                        (st_0.r[j] + (w_pred * dt_s) * st_0.u[j])
        end
    end
    @inbounds for k in 1:nz
        if !(st_p.r[k + 1] > st_p.r[k])
            copyto!(st_p.r, st_0.r)
            return nothing
        end
    end

    # Coupled Lagrangian mass-conserving density + gas/radiation adiabatic contraction prediction
    ng = st_0.ngroups
    lrad = ng > 0 && cfg.radiation.enabled
    edges = cfg.radiation.edges_ev
    titan_pfor(nz) do k
        V0 = zone_volume(st_0.r[k], st_0.r[k + 1], sph)
        Vp = zone_volume(st_p.r[k], st_p.r[k + 1], sph)
        (V0 > 0.0 && Vp > 0.0 && Vp != V0) || return
        eta = V0 / Vp
        st_p.rho[k] = st_0.rho[k] * eta
        (eos_ok[k] && abs(eta - 1.0) > 1.0e-12 && st_0.T[k] > 0.0) || return
        T0 = st_0.T[k]
        ρ0 = st_0.rho[k]
        T1 = T0 * (1.0 + 1.0e-5)
        dT = T1 - T0
        dT > 0.0 || return
        Yk = st_0.nnuc == NNUC_NS ? view(st_0.Y_nuc, :, k) : nothing
        xk = st_0.nspecies > 0 ? view(st_0.x_chem, :, k) : nothing
        p1, e1 = try
            pk1, ek1, _ = eval_eos(ρ0, T1, cfg; Y_nuc = Yk, x_chem = xk, lte_tab)
            (pk1, ek1)
        catch e
            e isa EOSConvergenceError && return
            rethrow()
        end
        (isfinite(p1) && isfinite(e1)) || return
        dPdT_gas = max((p1 - p0[k]) / dT, 0.0)
        cV_gas   = max((e1 - e0[k]) / dT, 1.0e-30)
        w_lte = 0.0
        if lrad
            Erad_k = 0.0
            for g in 1:ng
                Erad_k += st_0.E[g, k]
            end
            Elte_k = A_RAD * (T0 * T0)^2
            if Erad_k > 0.0 && Elte_k > 0.0
                lr = log(Erad_k / Elte_k)
                w_lte = exp(-0.5 * lr * lr)
            end
        end
        aT3 = A_RAD * T0 * T0 * T0
        dPdT_tot = dPdT_gas + w_lte * (4.0 / 3.0) * aT3
        rcV_tot  = ρ0 * cV_gas + w_lte * 4.0 * aT3
        gm3m1    = clamp(T0 * dPdT_tot / max(rcV_tot, 1.0e-30), 0.0, 2.0 / 3.0)
        eta_eff  = clamp(eta, 0.2, 5.0)
        Tp       = T0 * (eta_eff ^ gm3m1)
        (isfinite(Tp) && Tp > 0.0) || return
        st_p.T[k] = Tp
        if lrad && w_lte > 1.0e-3 && Tp != T0
            b0 = Vector{Float64}(undef, ng)
            bp = Vector{Float64}(undef, ng)
            planck_group_fracs!(b0, T0, ng, edges)
            planck_group_fracs!(bp, Tp, ng, edges)
            Elte0_tot = A_RAD * (T0 * T0)^2
            Eltep_tot = A_RAD * (Tp * Tp)^2
            for g in 1:ng
                e_l0 = max(b0[g] * Elte0_tot, 1.0e-250)
                e_lp = max(bp[g] * Eltep_tot, 1.0e-250)
                st_p.E[g, k] = max(st_0.E[g, k] * ((e_lp / e_l0) ^ w_lte), 1.0e-250)
            end
        end
    end
    return nothing
end

"""
Advance `st` by one accepted time step (with automatic retry halving, BE fallback on
TR-BDF2 shock stiffness or non-positive BDF2 extrapolation, and error-controlled `dt_next`).
Nuclear burning and turbulent mixing are integrated fully implicitly inside every Newton solve.
"""
@inline function _flush_rejects!(st::SimState, nn::Int, ne::Int)
    st.ctrl.n_reject_newton += nn
    st.ctrl.n_reject_err += ne
    return nothing
end

@inline function _step_u_grid(st::SimState, cfg::TitanConfig, bc::BoundarySpec, dt::Float64,
                              u_grid_prescribed::Union{Nothing,Vector{Float64}})
    u_grid_prescribed !== nothing && return u_grid_prescribed
    cfg.mesh.mode == :adaptive || return nothing
    nz = st.nz
    ng = st.ngroups
    Etot = Vector{Float64}(undef, nz)
    @inbounds for k in 1:nz
        s = 0.0
        for g in 1:ng
            s += st.E[g, k]
        end
        Etot[k] = max(s, A_RAD * st.T[k]^4, 1.0e-30)
    end
    fix_in  = cfg.mesh.regular_centre || bc.inner_kind == :wall
    fix_out = bc.outer_kind in (:wall, :inflow)
    return adaptive_grid_velocity(st.r, st.rho, st.T, Etot, dt;
                                  spherical = is_spherical(cfg.mesh),
                                  fix_inner = fix_in, fix_outer = fix_out)
end

function advance_step!(st::SimState, nk::NKWorkspace, cfg::TitanConfig, bc::BoundarySpec,
                       L::EqLayout; dt_cap::Float64 = Inf, u_grid_prescribed = nothing,
                       evolve_composition::Bool = true,
                       trace_x_weight::Float64 = 1e-8,
                       underflow_guard::Float64 = 1e-250,
                       st_g_out::Union{Nothing,SimState} = nothing)
    st_n = copy(st)
    st_g = copy(st)
    nk.next_limiter = :backward_euler
    dt_phys0 = _lagrangian_dt_phys(st, cfg, bc)
    dt = min(st.dt_next, cfg.solver.dt_max, dt_cap, dt_phys0)
    dt = max(dt, cfg.solver.dt_min)
    # `copyto!(st, st_n)` rollbacks restore `st.ctrl` too, so rejections are counted locally and added on exit
    nrej_newton = 0
    nrej_err = 0

    for _ in 1:cfg.solver.max_retries
        use_be = (cfg.solver.integrator == :be) || (st.ctrl.be_fallback_left > 0)
        ug_step = _step_u_grid(st_n, cfg, bc, dt, u_grid_prescribed)

        # An EOS non-convergence (`EOSConvergenceError`, thrown anywhere inside the stage Newton solves,
        # the BDF2 old-stage build or the error estimate) is a step rejection: it takes the SAME retry path
        # as a failed Newton solve (state rollback, `n_reject_newton`, `dt *= 0.5`). Everything else propagates.
        try
            if !use_be
                copyto!(st_g, st_n)
                old_n = build_old_stage(st_n, cfg)
                _predict_lagrangian!(st_g, st_n, cfg, bc, GAMMA * dt)
                res1 = newton_solve!(st_g, old_n, nk, cfg, bc, L, GAMMA * dt, 0.5;
                                     u_grid_prescribed = ug_step, trace_x_weight, underflow_guard)

                if res1.converged
                    copyto!(st, st_g)
                    _predict_lagrangian!(st, st_g, cfg, bc, (1.0 - GAMMA) * dt)
                    old_s = combine_bdf2_old(st_n, st_g, cfg; bc, old_n)
                    if old_s !== nothing
                        allow_csr = (res1.niters <= 10 && res1.ncauchy == 0)
                        res2 = newton_solve!(st, old_s, nk, cfg, bc, L, C2 * dt, 1.0;
                                             u_grid_prescribed = ug_step, trace_x_weight, underflow_guard,
                                             allow_cross_stage_reuse = allow_csr)
                        st2_it     = res2.niters
                        st2_cauchy = res2.ncauchy
                        if !res2.converged && allow_csr
                            copyto!(st, st_g)
                            _predict_lagrangian!(st, st_g, cfg, bc, (1.0 - GAMMA) * dt)
                            res2_fb = newton_solve!(st, old_s, nk, cfg, bc, L, C2 * dt, 1.0;
                                                    u_grid_prescribed = ug_step, trace_x_weight, underflow_guard,
                                                    allow_cross_stage_reuse = false)
                            st2_it     = res2_fb.niters
                            st2_cauchy = res2_fb.ncauchy
                            res2 = (converged = res2_fb.converged,
                                    niters    = res2.niters + res2_fb.niters,
                                    dmax      = res2_fb.dmax,
                                    trueres   = res2_fb.trueres,
                                    ncauchy   = res2.ncauchy + res2_fb.ncauchy)
                        end

                        if res2.converged
                            err = estimate_error(st_n, st_g, st, cfg; dt = dt)
                            if err <= 1.2 || dt <= cfg.solver.dt_min * 1.01
                                evolve_composition && _post_step_diagnostics!(st, cfg)
                                st_g_out !== nothing && copyto!(st_g_out, st_g)
                                st.step += 1
                                st.time += dt
                                st.dt    = dt
                                max_st_it  = max(res1.niters, st2_it)
                                has_cauchy = (res1.ncauchy + st2_cauchy) > 0
                                under_res  = (0.0 < err < 0.15)
                                low_err_fl = (0.0 < err < 0.50) ? 1.0 : 0.75
                                fac_max = if nrej_newton > 0
                                    1.0
                                elseif has_cauchy
                                    (under_res || (max_st_it <= 10 && 0.0 < err < 0.25)) ? 1.2 : clamp(16.0 / max(max_st_it, 16), low_err_fl, 1.0)
                                elseif max_st_it >= 16
                                    under_res ? 1.35 : clamp(16.0 / max(max_st_it, 16), low_err_fl, 1.0)
                                elseif max_st_it >= 11
                                    under_res ? 1.35 : 1.05
                                elseif max_st_it >= 7
                                    under_res ? 1.5 : 1.2
                                else
                                    1.5
                                end
                                if st.ctrl.dt_prev > 0.0 && dt <= 1.001 * st.ctrl.dt_prev
                                    fac_max = min(fac_max, 1.2)
                                end
                                fac = if err > 0.0
                                    if nrej_newton == 0 && nrej_err == 0 && st.ctrl.err_prev > 0.0
                                        clamp(0.9 * (err ^ (-0.55)) * (st.ctrl.err_prev ^ 0.20), 0.5, fac_max)
                                    else
                                        clamp(0.9 * (err ^ (-0.5)), 0.5, fac_max)
                                    end
                                else
                                    fac_max
                                end
                                compression = _lagrangian_dt_phys(st, cfg, bc)
                                convection = _convective_wakeup_dt_cap(st_n, st, cfg, dt)
                                thermal = _thermal_cliff_dt_cap(st_n, st, cfg, dt)
                                dt_phys_next = min(compression, convection, thermal)
                                nk.next_limiter = if dt * fac <= dt_phys_next
                                    nrej_newton > 0 ? :newton_retry : :controller
                                elseif compression == dt_phys_next
                                    :compression
                                elseif convection == dt_phys_next
                                    :convection
                                else
                                    :thermal
                                end
                                st.dt_next = clamp(min(dt * fac, dt_phys_next), cfg.solver.dt_min, cfg.solver.dt_max)
                                st.ctrl.dt_prev  = dt
                                st.ctrl.err_prev = err
                                st.ctrl.n_accept += 1
                                _flush_rejects!(st, nrej_newton, nrej_err)
                                return (ok = true, dt_used = dt, mode = :trbdf2,
                                        niters = res1.niters + res2.niters, err_est = err)
                            else
                                copyto!(st, st_n)
                                nrej_err += 1
                                fac = clamp(0.8 * err^(-0.5), 0.2, 0.7)
                                dt = max(dt * fac, cfg.solver.dt_min)
                                continue
                            end
                        end
                    end
                end

                if nrej_newton >= 2
                    copyto!(st, st_n)
                    _predict_lagrangian!(st, st_n, cfg, bc, dt)
                    res_be = newton_solve!(st, old_n, nk, cfg, bc, L, dt, 1.0;
                                           u_grid_prescribed = ug_step, trace_x_weight, underflow_guard)
                    if res_be.converged
                        evolve_composition && _post_step_diagnostics!(st, cfg)
                        st.step += 1
                        st.time += dt
                        st.dt    = dt
                        dt_phys_next = _lagrangian_dt_phys(st, cfg, bc)
                        st.dt_next = clamp(min(dt * (nrej_newton > 0 ? 1.0 : 1.15), dt_phys_next), cfg.solver.dt_min, cfg.solver.dt_max)
                        st.ctrl.dt_prev = dt
                        st.ctrl.be_fallback_left = 3
                        st.ctrl.n_accept += 1
                        _flush_rejects!(st, nrej_newton, nrej_err)
                        return (ok = true, dt_used = dt, mode = :be_fallback,
                                niters = res_be.niters, err_est = 0.0)
                    end
                end
            else
                copyto!(st, st_n)
                old_n = build_old_stage(st_n, cfg)
                θ = cfg.solver.integrator == :be ? cfg.solver.theta_be : 1.0
                _predict_lagrangian!(st, st_n, cfg, bc, dt)
                res_be = newton_solve!(st, old_n, nk, cfg, bc, L, dt, θ;
                                       u_grid_prescribed = ug_step, trace_x_weight, underflow_guard)
                if res_be.converged
                    evolve_composition && _post_step_diagnostics!(st, cfg)
                    st.step += 1
                    st.time += dt
                    st.dt    = dt
                    relchg = 0.0
                    @inbounds for k in 1:st.nz
                        relchg = max(relchg, abs(log(st.rho[k] / st_n.rho[k])), abs(log(st.T[k] / st_n.T[k])))
                    end
                    fac_be_max = nrej_newton > 0 ? 1.0 : 1.35
                    fac = relchg > 0.0 ? clamp(0.05 / relchg, 0.5, fac_be_max) : fac_be_max
                    dt_phys_next = _lagrangian_dt_phys(st, cfg, bc)
                    st.dt_next = clamp(min(dt * fac, dt_phys_next), cfg.solver.dt_min, cfg.solver.dt_max)
                    st.ctrl.dt_prev = dt
                    st.ctrl.be_fallback_left = max(0, st.ctrl.be_fallback_left - 1)
                    st.ctrl.n_accept += 1
                    _flush_rejects!(st, nrej_newton, nrej_err)
                    return (ok = true, dt_used = dt, mode = :be,
                            niters = res_be.niters, err_est = relchg)
                end
            end
        catch e
            e isa EOSConvergenceError || rethrow()
        end

        copyto!(st, st_n)
        nrej_newton += 1
        dt *= 0.5
        if dt < cfg.solver.dt_min
            _flush_rejects!(st, nrej_newton, nrej_err)
            return (ok = false, dt_used = dt, mode = :failed, niters = 0, err_est = Inf)
        end
    end
    copyto!(st, st_n)
    _flush_rejects!(st, nrej_newton, nrej_err)
    return (ok = false, dt_used = dt, mode = :max_retries, niters = 0, err_est = Inf)
end

export GAMMA, A_BDF, B_BDF, C2, combine_bdf2_old, estimate_error, advance_step!

end # module Trbdf2
