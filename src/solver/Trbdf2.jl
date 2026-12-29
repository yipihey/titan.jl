"""
TR-BDF2 (Bank et al. 1985) and θ / Backward-Euler time integrators with embedded
error control (`DTERR`) and clean `SimState` rollback for Titan.jl v2.

All nuclear burning (`Y_nuc`) and turbulent mixing (`x_chem`, `Y_nuc`) are solved
implicitly inside the coupled Newton rows (`Residuals.jl`) — ZERO post-step operator
splitting of `burn!` or `mix_field!`.
"""
module Trbdf2

Base.Experimental.@optlevel 1

using ..Constants: A_RAD, K_BOLTZ, M_H, M_SUN, titan_pfor
using ..Config: TitanConfig
using ..State: SimState, target_cap, step_clock, ir_shape, check_ir_storage, check_density_storage, density_tail
import ..TimeRays
using ..MeshMotion: is_spherical, zone_volume, adaptive_grid_velocity, graded_face
using ..Gravity: binding_quadratic
using ..MultigroupRad: planck_group_fracs!, planck_dB_group_fracs!
using ..TDC: TDCPar, _tdc_par, tdc_pturb
using ..NucNet: NS as NNUC_NS
using ..PrimordialNet: I_HP, I_H2, I_HEP, I_HEPP, I_DP, I_HD
using ..Residuals: fixed_radius, BoundarySpec, EqLayout, OldStageData, _lte_tab_for, build_old_stage, eval_eos, eval_opacity, state_lyman_cols, compute_scales
using ..Residuals: GasStorage
using ..NewtonKrylov: NKWorkspace, newton_solve!
using ..FreeEnergyEOS: EOSConvergenceError

# Bank et al. (1985) TR-BDF2 constants
const GAMMA = 2.0 - sqrt(2.0)
const A_BDF = 1.0 / (GAMMA * (2.0 - GAMMA))
const B_BDF = (1.0 - GAMMA)^2 / (GAMMA * (2.0 - GAMMA))
const C2    = (1.0 - GAMMA) / (2.0 - GAMMA)
const W_ERR = (1.0 - GAMMA) / 3.0

@inline _cb(y_gam::Float64, y_n::Float64) = y_gam + B_BDF * (y_gam - y_n)
@inline function _cb(g::GasStorage,n::GasStorage)
    GasStorage(g.mass+(g.mass-n.mass)*B_BDF,
               g.internal+(g.internal-n.internal)*B_BDF)
end

include("StageHistory.jl")
include("ErrorControl.jl")

include("H2Coupling.jl")
include("TimestepLimits.jl")
@noinline function _predict_lagrangian!(st_p::SimState, st_0::SimState, cfg::TitanConfig, bc::BoundarySpec, dt_s::Float64)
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
            # Only the step driver owns the rollback state.
            e isa EOSConvergenceError || rethrow()
            p0[k] = 0.0; e0[k] = 0.0; cs0[k] = 0.0; eos_ok[k] = false
        end
    end

    @inbounds for j in 1:nb
        if fixed_radius(cfg, bc, j, nb)
            st_p.r[j] = st_0.r[j]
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
                trial = max(st_0.E[g, k] * ((e_lp / e_l0) ^ w_lte), 1.0e-250)
                if g <= size(st_p.E_lo,1)
                    st_p.E_lo[g,k] = trial == st_0.E[g,k] ? st_0.E_lo[g,k] : 0.0
                end
                st_p.E[g,k] = trial
            end
        end
    end
    return nothing
end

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
    fix_in  = fixed_radius(cfg, bc, 1, nz + 1)
    fix_out = fixed_radius(cfg, bc, nz + 1, nz + 1)
    return adaptive_grid_velocity(st.r, st.rho, st.T, Etot, dt;
                                  spherical = is_spherical(cfg.mesh),
                                  fix_inner = fix_in, fix_outer = fix_out)
end

# The controller targets one normalized curvature unit. Preserve the established
# 20% acceptance band to avoid retries for small controller overshoots. This is
# a numerical policy, not a bound on the error of a physical observable.
const TRBDF2_ACCEPT_LIMIT = 1.2

@inline function _commit_step!(st,dt,clock)
    st.step += 1
    st.time,st.time_lo = clock
    st.dt = dt
end

# Angular deviations are defined relative to one immutable incident bath.
# A fresh cloud must have the same isotropic initial condition in both
# representations. Do not synthesize angular data from a later moment.
@noinline function _check_ir(st,cfg,bc)
    check_density_storage(st,cfg)
    check_ir_storage(st,cfg)
    size(st.ir_history)==ir_shape(st.nz,cfg) || throw(DimensionMismatch("IR history"))
    cfg.radiation.transient_ir || return
    t = cfg.radiation.t_cmb
    (bc.T_rad_outer<0 || bc.T_rad_outer==t) || throw(ArgumentError("Inconsistent IR bath"))
    st.step==0 || return
    n,edges = st.ngroups,cfg.radiation.edges_ev
    bath = A_RAD*t^4*planck_group_fracs!(zeros(n),t,n,edges)[1]
    dipole = (4/3)*A_RAD*t^4*planck_dB_group_fracs!(zeros(n),t,n,edges)[1]
    iszero(st.ir_history) && iszero(st.E_lo) && all(==(bath),view(st.E,1,:)) &&
        all(j->st.F[1,j]==-st.u[j]*dipole,eachindex(st.u)) ||
        throw(ArgumentError("Transient IR requires an initially isotropic lab-frame bath"))
end

@noinline function _stage_work_logged!(log, attempt::Int, name::Symbol, dt::Float64, lines, state, old, nk,
                                       cfg, bc, L, dt_stage::Float64, θ::Float64;
                                       u_grid_prescribed = nothing,
                                       trace_x_weight::Float64 = 1e-8,
                                       underflow_guard::Float64 = 1e-250,
                                       allow_cross_stage_reuse::Bool = false,
                                       line_seed = nothing,
                                       angular_response = nothing)
    gmres = nk.gmres_total
    start = time_ns()
    result = nothing
    try
        result = _solve_stage!(lines, state, old, nk, cfg, bc, L, dt_stage, θ;
                               u_grid_prescribed, trace_x_weight, underflow_guard,
                               allow_cross_stage_reuse, line_seed, angular_response)
    finally
        # A thrown EOS error still costs time and linear iterations. Leave
        # the Newton count missing when the solver did not return a result.
        elapsed = (time_ns()-start)*1e-9
        push!(log,(;attempt, stage=name, dt_s=dt, wall_s=elapsed,
                    status=result === nothing ? :exception : result.converged ? :converged : :failed,
                    newton=result === nothing ? missing : result.niters,
                    gmres=nk.gmres_total-gmres,
                    cauchy=result === nothing ? missing : result.ncauchy))
    end
    result
end

@inline function _stage_work!(log, attempt::Int, name::Symbol, dt::Float64, lines, state, old, nk,
                              cfg, bc, L, dt_stage::Float64, θ::Float64;
                              u_grid_prescribed = nothing,
                              trace_x_weight::Float64 = 1e-8,
                              underflow_guard::Float64 = 1e-250,
                              allow_cross_stage_reuse::Bool = false,
                              line_seed = nothing,
                              angular_response = nothing)
    log === nothing && return _solve_stage!(lines, state, old, nk, cfg, bc, L, dt_stage, θ;
                                            u_grid_prescribed, trace_x_weight, underflow_guard,
                                            allow_cross_stage_reuse, line_seed, angular_response)
    return _stage_work_logged!(log, attempt, name, dt, lines, state, old, nk, cfg, bc, L, dt_stage, θ;
                               u_grid_prescribed, trace_x_weight, underflow_guard,
                               allow_cross_stage_reuse, line_seed, angular_response)
end

"""Advance one step, retrying failed stages. A failed result leaves the physical
state untouched. Rejection counters include all attempted steps. A hard cap
or physical bound below dt_min cannot be satisfied by rounding dt upward.
Optional `stage_log` appends each stage solve, including retries within an
attempt. Its dt_s is the proposed full step. Timing excludes step setup,
error control and logging. Stage convergence alone does not imply acceptance."""
function advance_step!(st::SimState, nk::NKWorkspace, cfg::TitanConfig, bc::BoundarySpec,
                       L::EqLayout; dt_cap::Float64 = Inf, target::Float64 = Inf, u_grid_prescribed = nothing,
                       evolve_composition::Bool = true,
                       trace_x_weight::Float64 = 1e-8,
                       underflow_guard::Float64 = 1e-250,
                       st_g_out::Union{Nothing,SimState} = nothing,
                       midpoint_log = nothing,
                       error_log = nothing,
                       stage_log = nothing,
                       lines::Union{Nothing,H2Coupling} = nothing)
    evolve_composition || throw(ArgumentError("Composition is evolved implicitly according to the configured network"))
    check_h2_mode(st, cfg, lines)
    _check_ir(st,cfg,bc)
    st_n = copy(st)
    st_g = copy(st)
    if st.step == 0 || st.step != nk.nl_cap_step
        nk.dt_nl_cap = Inf
        nk.nl_clean_streak = 0
        nk.prev_tot_nit = 0
    end
    nk.next_limiter = :backward_euler
    dt_phys0 = _lagrangian_dt_phys(st, cfg, bc)
    dt = min(max(st.dt_next, cfg.solver.dt_min), cfg.solver.dt_max, dt_cap, dt_phys0)
    # `copyto!(st, st_n)` rollbacks restore `st.ctrl` too, so rejections are counted locally and added on exit
    nrej_newton = 0
    nrej_err = 0
    dt_fail_min = Inf
    radiation_retry = false

    for attempt in 1:cfg.solver.max_retries
        stage1_ok = false
        lines !== nothing && (lines.last_warm = nothing)
        nk.last_init_dmax = 0.0
        nk.bleach_fold_detected = false
        nk.bleach_dt_est = Inf
        # An error retry can change a proposed landing on target into
        # a step leaving less than dt_min. Recheck the shortened proposal.
        if isfinite(target)
            dt = min(dt,target_cap(st_n.time,target,dt,cfg.solver.dt_min;lo=st_n.time_lo))
        end
        if !(dt >= cfg.solver.dt_min && isfinite(dt))
            _flush_rejects!(st,nrej_newton,nrej_err)
            return (ok=false, dt_used=dt, mode=:infeasible_dt, niters=0, err_est=Inf)
        end
        # Propose a new clock on every retry, but only commit on acceptance.
        clock = step_clock(st_n.time,st_n.time_lo,dt,target)
        if !(all(isfinite,clock) && (st_n.time,st_n.time_lo) < clock)
            copyto!(st, st_n)
            _flush_rejects!(st, nrej_newton, nrej_err)
            return (ok=false, dt_used=dt, mode=:time_resolution, niters=0, err_est=Inf)
        end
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
                res1 = _stage_work!(stage_log, attempt, :tr, dt, lines, st_g, old_n, nk, cfg, bc, L, GAMMA * dt, 0.5;
                                     u_grid_prescribed = ug_step, trace_x_weight, underflow_guard)

                if res1.converged
                    stage1_ok = true
                    if hasproperty(res1,:midpoint)
                        peak = res1.midpoint
                        limit = cfg.solver.dterr_rtol
                        retry = !(peak.fraction <= limit)
                        midpoint_log === nothing || push!(midpoint_log,
                            (;dt_s=dt,tr_dt=GAMMA*dt,peak...,limit,retry))
                        if retry
                            # Only the scratch state st_g has advanced. This
                            # is an accuracy rejection, never a BE trigger.
                            nrej_err += 1
                            radiation_retry = true
                            if dt == cfg.solver.dt_min || !isfinite(peak.fraction)
                                _flush_rejects!(st,nrej_newton,nrej_err)
                                mode = isfinite(peak.fraction) ? :radiation_floor : :nonfinite_error
                                return (ok=false,dt_used=dt,mode,niters=res1.niters,
                                        err_est=peak.fraction/limit)
                            end
                            # No known error order at a positivity crossing.
                            # Bisect and avoid immediate regrowth on success.
                            dt = max(dt/2,cfg.solver.dt_min)
                            continue
                        end
                    end
                    copyto!(st, st_g)
                    _predict_lagrangian!(st, st_g, cfg, bc, (1.0 - GAMMA) * dt)
                    old_s = combine_bdf2_old(st_n, st_g, cfg; bc, old_n)
                    if old_s !== nothing
                        allow_csr = (res1.niters <= 10 && res1.ncauchy == 0)
                        line_seed = get(res1,:line_seed,nothing)
                        res2 = _stage_work!(stage_log, attempt, :bdf, dt, lines, st, old_s, nk, cfg, bc, L, C2 * dt, 1.0;
                                             u_grid_prescribed = ug_step, trace_x_weight, underflow_guard, line_seed,
                                             allow_cross_stage_reuse = allow_csr)
                        st2_it     = res2.niters
                        st2_cauchy = res2.ncauchy
                        # Retry from the untouched TR state with fresh
                        # transport and no preconditioner reuse when `line_seed`
                        # was held, `rad_therm` changed between stages, or Stage 2
                        # failed immediately on the reused cross-stage band (`n_band_assem <= 2`).
                        if !res2.converged && (allow_csr || line_seed !== nothing)
                            copyto!(st, st_g)
                            _predict_lagrangian!(st, st_g, cfg, bc, (1.0 - GAMMA) * dt)
                            res2_fb = _stage_work!(stage_log, attempt, :bdf_retry, dt, lines, st, old_s, nk, cfg, bc, L, C2 * dt, 1.0;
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
                            peak = error_peak(st_n,st_g,st,cfg;dt)
                            err = peak.value
                            if error_log !== nothing
                                push!(error_log,(;dt_s=dt,rtol=cfg.solver.dterr_rtol,
                                      limit=TRBDF2_ACCEPT_LIMIT,accepted=err<=TRBDF2_ACCEPT_LIMIT,peak...))
                            end
                            if err <= TRBDF2_ACCEPT_LIMIT
                                st_g_out !== nothing && copyto!(st_g_out, st_g)
                                _commit_step!(st,dt,clock)
                                max_st_it  = max(res1.niters, st2_it)
                                tot_nit    = res1.niters + st2_it
                                has_cauchy = (res1.ncauchy + st2_cauchy) > 0
                                under_res  = (0.0 < err < 0.15)
                                # Smooth Gustafsson–Söderlind PI work-optimal convergence controller:
                                # replaces the discrete iteration-count staircase to eliminate 1.20x/0.79x hunting
                                # while parking steps smoothly at the knee of `Δt / wall_time(Δt)`.
                                # Subtract the irreducible ~3-iter baseline of extra outer H₂ fixed-point refreshes
                                # (`n_outer > 2`) so multi-refresh line-cooling stages measure inner PDE stiffness.
                                n_outer = if lines === nothing
                                    2
                                else
                                    s_mid = lines.midpoint === nothing ? 1 : lines.midpoint.solves
                                    s_end = lines.endpoint === nothing ? 1 : lines.endpoint.solves
                                    max(s_mid + s_end, 2)
                                end
                                n_extra = clamp(n_outer - 2, 0, 3)
                                n_opt   = lines === nothing ? 11.0 : 12.0
                                nit_cur = max(Float64(tot_nit) - 1.50 * Float64(n_extra), 2.0)
                                nit_eff = nk.prev_tot_nit > 0 ? (nit_cur^0.70 * Float64(nk.prev_tot_nit)^0.30) : nit_cur
                                fac_pi  = clamp((n_opt / nit_eff)^0.65, 0.65, tot_nit >= 20 ? 1.00 : 1.50)
                                fac_max = if radiation_retry
                                    1.0
                                elseif nrej_newton > 0
                                    min(0.90, fac_pi)
                                elseif has_cauchy
                                    (max_st_it <= 8 && under_res) ? min(1.05, fac_pi) : min(0.90, fac_pi)
                                elseif lines === nothing && nrej_err == 0 && 0.0 < err < 1.0e-3 && max_st_it >= 16
                                    1.15
                                else
                                    fac_pi
                                end
                                nk.prev_tot_nit = round(Int, nit_cur)
                                if nrej_err > 0
                                    fac_max = min(fac_max, radiation_retry ? 1.0 : 0.90)
                                elseif st.ctrl.dt_prev > 0.0 && dt <= 1.001 * st.ctrl.dt_prev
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
                                if lines !== nothing
                                    nit_nl = round(Int, max(Float64(res1.niters + res2.niters) - 1.50 * Float64(n_extra), 2.0))
                                    if nrej_newton > 0 && err < 0.25
                                        repeated_wall = nrej_newton >= 2 || (isfinite(nk.dt_nl_cap) && nk.nl_clean_streak <= 10)
                                        cap_target = isfinite(dt_fail_min) ? max(0.85 * dt_fail_min, 1.05 * dt) : (1.35 * dt)
                                        if repeated_wall
                                            cap_target = min(cap_target, 1.15 * dt)
                                        end
                                        nk.dt_nl_cap = min(nk.dt_nl_cap, cap_target)
                                        nk.nl_clean_streak = 0
                                    elseif nrej_newton == 0 && nrej_err == 0 && isfinite(nk.dt_nl_cap)
                                        nk.nl_clean_streak += 1
                                        if nk.dt_nl_cap > 6.0 * dt
                                            nk.dt_nl_cap = Inf
                                            nk.nl_clean_streak = 0
                                        elseif nit_nl >= 18 || tot_nit >= 22
                                            nk.dt_nl_cap = min(nk.dt_nl_cap, 0.97 * max(dt, nk.dt_nl_cap))
                                        elseif nk.nl_clean_streak >= 6
                                            nk.dt_nl_cap *= (nit_nl <= 10 ? 1.035 : (nit_nl <= 14 ? 1.02 : 1.008))
                                        end
                                    end
                                    nk.nl_cap_step = st.step
                                end
                                compression = _lagrangian_dt_phys(st, cfg, bc)
                                convection = _convective_wakeup_dt_cap(st_n, st, cfg, dt)
                                thermal = _thermal_cliff_dt_cap(st_n, st, cfg, dt)
                                nl_cap = lines !== nothing ? nk.dt_nl_cap : Inf
                                dt_phys_next = min(compression, convection, thermal, nl_cap)
                                nk.next_limiter = if dt * fac <= dt_phys_next
                                    radiation_retry ? :radiation_retry : nrej_newton > 0 ? :newton_retry : :controller
                                elseif compression == dt_phys_next
                                    :compression
                                elseif convection == dt_phys_next
                                    :convection
                                elseif thermal == dt_phys_next
                                    :thermal
                                else
                                    :nonlinear_cap
                                end
                                st.dt_next = clamp(min(dt * fac, dt_phys_next), cfg.solver.dt_min, cfg.solver.dt_max)
                                st.ctrl.dt_prev  = dt
                                st.ctrl.err_prev = err
                                st.ctrl.n_accept += 1
                                _flush_rejects!(st, nrej_newton, nrej_err)
                                return _with_budget(lines,(ok = true, dt_used = dt, mode = :trbdf2,
                                        niters = res1.niters + res2.niters, err_est = err))
                            else
                                copyto!(st, st_n)
                                nrej_err += 1
                                if dt == cfg.solver.dt_min || !isfinite(err)
                                    _flush_rejects!(st, nrej_newton, nrej_err)
                                    mode = isfinite(err) ? :error_floor : :nonfinite_error
                                    return (ok=false, dt_used=dt, mode=mode,
                                            niters=res1.niters + res2.niters, err_est=err)
                                end
                                fac = clamp(0.8 * err^(-0.5), 0.2, 0.7)
                                dt = max(dt * fac, cfg.solver.dt_min)
                                continue
                            end
                        end
                    end
                end

                dt_bleach_cap = st_n.dt > 0.0 ? (2.0 * st_n.dt) : Inf
                try_bleach_be = nk.bleach_fold_detected && (nrej_newton >= 1 || dt <= dt_bleach_cap)
                if nrej_newton >= 4 || try_bleach_be
                    copyto!(st, st_n)
                    _predict_lagrangian!(st, st_n, cfg, bc, dt)
                    res_be = _stage_work!(stage_log, attempt, :be_fallback, dt, lines, st, old_n, nk, cfg, bc, L, dt, 1.0;
                                           u_grid_prescribed = ug_step, trace_x_weight, underflow_guard)
                    if res_be.converged
                        _commit_step!(st,dt,clock)
                        if lines !== nothing && isfinite(dt_fail_min)
                            nk.dt_nl_cap = min(nk.dt_nl_cap, max(0.85 * dt_fail_min, 1.05 * dt))
                            nk.nl_clean_streak = 0
                            nk.nl_cap_step = st.step
                        end
                        compression = _lagrangian_dt_phys(st, cfg, bc)
                        convection  = _convective_wakeup_dt_cap(st_n, st, cfg, dt)
                        thermal     = _thermal_cliff_dt_cap(st_n, st, cfg, dt)
                        nl_cap      = lines !== nothing ? nk.dt_nl_cap : Inf
                        dt_phys_next = min(compression, convection, thermal, nl_cap)
                        st.dt_next = clamp(min(dt * 0.90, dt_phys_next), cfg.solver.dt_min, cfg.solver.dt_max)
                        st.ctrl.dt_prev = dt
                        st.ctrl.be_fallback_left = 0
                        st.ctrl.n_accept += 1
                        _flush_rejects!(st, nrej_newton, nrej_err)
                        return _with_budget(lines,(ok = true, dt_used = dt, mode = :be_fallback,
                                niters = res_be.niters, err_est = 0.0))
                    end
                end
            else
                copyto!(st, st_n)
                old_n = build_old_stage(st_n, cfg)
                θ = cfg.solver.integrator == :be ? cfg.solver.theta_be : 1.0
                _predict_lagrangian!(st, st_n, cfg, bc, dt)
                res_be = _stage_work!(stage_log, attempt, :be, dt, lines, st, old_n, nk, cfg, bc, L, dt, θ;
                                       u_grid_prescribed = ug_step, trace_x_weight, underflow_guard)
                if res_be.converged
                    _commit_step!(st,dt,clock)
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
                    return _with_budget(lines,(ok = true, dt_used = dt, mode = :be,
                            niters = res_be.niters, err_est = relchg))
                end
            end
        catch e
            if !(e isa EOSConvergenceError)
                copyto!(st,st_n)
                rethrow()
            end
        end

        copyto!(st, st_n)
        nrej_newton += 1
        dt_fail_min = min(dt_fail_min, dt)
        # First-Newton-iterate domain-of-attraction rescaling: when Stage 1 itself overshoots the
        # thermodynamic log-step trust radius (`last_init_dmax > 5`), scale `dt` proportionally
        # (floored at `0.25x`), while bisecting `0.5x` whenever Stage 1 already converged.
        f_retry = (!stage1_ok && isfinite(nk.last_init_dmax) && nk.last_init_dmax > 5.0) ?
                  clamp(2.5 / nk.last_init_dmax, 0.25, 0.5) : 0.5
        dt *= f_retry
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
