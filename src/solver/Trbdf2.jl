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
using ..NucNet: NS as NNUC_NS, AA as NUC_AA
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

# Affine-covariant Newton–Kantorovich target contraction factor (`THETA_NL_TARGET`) and
# initial log-space predictor displacement (`DELTA0_NL_TARGET`), paired with Söderlind's
# `H211b` (`b = 2, k = 2`) digital filter and `C²`-smooth `atan` step-ratio limiter.
const THETA_NL_TARGET  = 0.23
const DELTA0_NL_TARGET = 0.85

@inline function _smooth_step_limiter(w::Float64; f_min::Float64 = 0.35, f_max::Float64 = 1.85)::Float64
    isfinite(w) || return f_min
    κ = w >= 1.0 ? ((f_max - 1.0) / (0.5 * π)) : ((1.0 - f_min) / (0.5 * π))
    return 1.0 + κ * atan((w - 1.0) / κ)
end

@inline function _h211b_step_factor(err::Float64, θ_nl::Float64, d0_nl::Float64,
                                    dt::Float64, dt_prev::Float64, err_prev::Float64;
                                    nrej_newton::Int = 0, nrej_err::Int = 0,
                                    radiation_retry::Bool = false)
    had_reject = (nrej_newton > 0) || (nrej_err > 0)
    d_err  = max(err, 0.0) / 0.81
    # Gate initial displacement `d0_nl` by empirical contraction `θ_nl / THETA_NL_TARGET` (Deuflhard affine-covariant
    # invariance: `d0_nl` only throttles `Δt` as contraction `θ_nl` approaches `THETA_NL_TARGET`, preventing relaxation
    # oscillations when `d0_nl > DELTA0_NL_TARGET` on rapidly converging `θ_nl ≪ THETA_NL_TARGET` chemistry steps).
    d0_eff = max(d0_nl, 0.0) * clamp(max(θ_nl, 0.0) / THETA_NL_TARGET, 0.0, 1.0)
    N_nl   = max(max(θ_nl, 0.0) / THETA_NL_TARGET, d0_eff / DELTA0_NL_TARGET)
    d_nl   = N_nl ^ 1.40
    D_n    = max((d_err^4 + d_nl^4) ^ 0.25, 1.0e-6)
    # TR-BDF2 local truncation error is O(Δt³) (exponent -1/3), whereas affine-covariant contraction scales as O(Δt²).
    w_err_p = max(d_err, 1.0e-6) ^ (-1.0 / 3.0)
    w_nl_p  = max(d_nl,  1.0e-6) ^ (-0.50)
    w_prop  = min(w_err_p, w_nl_p)
    w = if dt_prev > 0.0 && err_prev > 0.0
        D_prev = max(err_prev / 0.81, 1.0e-6)
        r_prev = clamp(dt / dt_prev, 0.10, 10.0)
        # Gustafsson/Söderlind predictive timescale-drift extrapolation when local dynamical timescale τ(t) is shrinking
        # (`τ_n / τ_{n-1} ≈ r_prev * (D_prev / d_err)^(1/3) < 1`, e.g. runaway free-fall collapse t_ff ∝ ρ^(-1/2)).
        s_dr   = (!radiation_retry && d_err > 0.08) ? clamp((d_err - 0.08) / 0.17, 0.0, 1.0) : 0.0
        τ_rat  = s_dr > 0.0 ? min(1.0, r_prev * ((D_prev / max(d_err, 1.0e-6)) ^ (1.0 / 3.0))) : 1.0
        w_pred = min(w_err_p * (τ_rat ^ s_dr), w_nl_p)
        if !had_reject
            w_err_f = (max(d_err, 1.0e-6) ^ (-1.0 / 6.0)) * (D_prev ^ (-1.0 / 6.0)) * (r_prev ^ (-0.50))
            w_nl_f  = (max(d_nl,  1.0e-6) ^ (-0.25))      * (D_prev ^ (-0.25))      * (r_prev ^ (-0.50))
            min(w_pred, w_err_f, w_nl_f)
        else
            w_pred
        end
    else
        w_prop
    end
    fac = _smooth_step_limiter(w)
    if nrej_newton > 0
        if !radiation_retry && dt_prev > 0.0 && err_prev > 0.0 && err >= 3.0e-3
            # Gustafsson/Söderlind timescale-collapse tracking across Newton retries: when `dt` shrank
            # (`dt < dt_prev`) yet the O(dt³) local truncation error `err` did not shrink as `(dt / dt_prev)³`,
            # the distance `τ(t) = t_cliff - t` to an approaching fold/cliff shrank by `τ_rat_rej < 1`, so
            # holding `fac = 1` would immediately step outside the shrinking contraction ball on step `n + 1`.
            τ_rat_rej = clamp(dt / dt_prev, 0.05, 2.0) * ((max(err_prev, 1.0e-6) / max(err, 1.0e-6)) ^ (1.0 / 3.0))
            fac = min(fac, clamp(1.05 * τ_rat_rej, 0.35, 1.0))
        else
            fac = min(fac, 1.0)
        end
    elseif nrej_err > 0
        fac = min(fac, radiation_retry ? 1.0 : 0.90)
    end
    # Preserve the true accepted error/contraction state `0.81 * D_n` so subsequent steps observe the true
    # O(dt³) timescale drift `τ_n / τ_{n-1}` instead of an artificial `0.81` floor masking shrinking `τ(t)`.
    err_state = 0.81 * D_n
    nl_dom = (d_nl > d_err) && (d_nl > 1.0)
    return (fac = fac, err_state = err_state, nl_dom = nl_dom)
end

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

@inline function _is_secular_be_core(st_c::SimState, cfg::TitanConfig, dt_c::Float64;
                                     err_prev::Float64 = st_c.ctrl.err_prev,
                                     dt_prev::Float64  = st_c.ctrl.dt_prev)::Bool
    (cfg.solver.integrator == :trbdf2 && cfg.convection.enabled &&
     cfg.convection.fb_eps == 0.0 && dt_prev > 0.0 && err_prev > 0.0) || return false
    # When the active convective core is deeply stiff relative to Stage-1 Crank–Nicolson
    # (`z_eddy = γ Δt w / Δr >= 450 >> 2`, or an active nuclear-burning convective core `T_c >= 4e7 K`
    # with `n_act_w >= 4` where Crank–Nicolson reflects across `fb_eps = 0` creases and Stage-1
    # linear `xθ` pins outer H II LyC optical depth) AND hydrostatic across the convective core,
    # integrate directly with L-stable θ = 1 Backward Euler (R_BE(∞) = 0).
    n_act_w   = 0
    j_top_w   = 0
    j_act_top = 0
    z_eddy_mx = 0.0
    @inbounds for j in 2:st_c.nz
        min(st_c.rho[j - 1], st_c.rho[j]) >= 1.0e-10 || continue
        cs_j = sqrt(K_BOLTZ * max(st_c.T[j - 1], st_c.T[j], 1.0) / M_H)
        if st_c.w[j] > 1.0e-7 * cs_j
            n_act_w  += 1
            j_act_top = j
            dr_j      = max(0.5 * (st_c.r[j + 1] - st_c.r[j - 1]), 1.0e-30)
            z_j       = GAMMA * dt_c * st_c.w[j] / dr_j
            z_j >= 2.0 && (j_top_w = j)
            z_j > z_eddy_mx && (z_eddy_mx = z_j)
        end
    end
    is_nuc_core = st_c.T[1] >= 4.0e7 && ((n_act_w >= 4 && j_act_top >= 4) || (n_act_w >= 2 && z_eddy_mx >= 20.0))
    j_core_top  = j_top_w >= 2 ? j_top_w : (is_nuc_core ? j_act_top : 0)
    (n_act_w >= 2 && j_core_top >= 2 && (z_eddy_mx >= 450.0 || is_nuc_core)) || return false
    j_chk    = min(st_c.nz, j_core_top + 2)
    mach_cap = (err_prev <= 0.05 && z_eddy_mx >= 450.0) ? 1.0e-2 : 1.0e-3
    @inbounds for j in 2:j_chk
        cs_j = sqrt(K_BOLTZ * max(st_c.T[j - 1], st_c.T[j], 1.0) / M_H)
        abs(st_c.u[j]) > mach_cap * cs_j && return false
    end
    return true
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
    nk.dt_nl_cap = Inf
    nk.next_limiter = :backward_euler
    dt_phys0 = _lagrangian_dt_phys(st, cfg, bc)
    dt = min(max(st.dt_next, cfg.solver.dt_min), cfg.solver.dt_max, dt_cap, dt_phys0)
    # `copyto!(st, st_n)` rollbacks restore `st.ctrl` too, so rejections are counted locally and added on exit
    nrej_newton = 0
    nrej_err = 0
    radiation_retry = false
    secular_be_latched = false

    for attempt in 1:cfg.solver.max_retries
        stage1_ok = false
        tdc_cn_ringing = false
        lines !== nothing && (lines.last_warm = nothing)
        nk.last_init_dmax = 0.0
        nk.last_stage_theta = 0.0
        nk.last_stage_d0 = 0.0
        nk.last_fail_reason = :none
        nk.last_fail_row = 0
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
        secular_be = secular_be_latched
        if secular_be
            use_be = true
        elseif st_g_out === nothing && _is_secular_be_core(st_n, cfg, dt)
            secular_be         = true
            secular_be_latched = true
            use_be             = true
        end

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
                θ_st1  = nk.last_stage_theta
                d0_st1 = nk.last_stage_d0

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
                    z_eddy_st1 = 0.0
                    if old_s !== nothing && cfg.convection.enabled
                        @inbounds for j in 2:st_n.nz
                            min(st_n.rho[j - 1], st_n.rho[j]) >= 1.0e-10 || continue
                            cs_j = sqrt(K_BOLTZ * max(st_n.T[j - 1], st_n.T[j], 1.0) / M_H)
                            if st_n.w[j] > 1.0e-7 * cs_j
                                dr_j = max(0.5 * (st_n.r[j + 1] - st_n.r[j - 1]), 1.0e-30)
                                z_j  = GAMMA * dt * st_n.w[j] / dr_j
                                z_j > z_eddy_st1 && (z_eddy_st1 = z_j)
                            end
                        end
                    end
                    if old_s !== nothing && st_g_out === nothing &&
                       cfg.convection.enabled && cfg.convection.fb_eps == 0.0
                        # Stage 1 trapezoidal rule has strongly negative amplification R_TR(z) = (1 - z/2)/(1 + z/2) < -1/3
                        # only when z = γ Δt w / Δr >= 4. Require >= 2 high-Courant core faces to reflect strongly negative
                        # (old_s.w < -0.05 st_n.w) so normal 1-face convective boundary shutdowns never falsely trigger BE.
                        n_act_w = 0
                        n_neg_w = 0
                        @inbounds for j in 2:st_n.nz
                            min(st_n.rho[j - 1], st_n.rho[j]) >= 1.0e-10 || continue
                            cs_j = sqrt(K_BOLTZ * max(st_n.T[j - 1], st_n.T[j], 1.0) / M_H)
                            if st_n.w[j] > 1.0e-7 * cs_j
                                n_act_w += 1
                                dr_j = max(0.5 * (st_n.r[j + 1] - st_n.r[j - 1]), 1.0e-30)
                                z_j  = GAMMA * dt * st_n.w[j] / dr_j
                                if z_j >= 4.0 && old_s.w[j] < -0.05 * st_n.w[j]
                                    n_neg_w += 1
                                end
                            end
                        end
                        if ((n_act_w >= 4) || (st_n.T[1] >= 4.0e7 && n_act_w >= 2)) && n_neg_w >= 2
                            tdc_cn_ringing = true
                        end
                    end
                    if old_s !== nothing && !tdc_cn_ringing
                        allow_csr = (res1.niters <= 5 && res1.ncauchy == 0 &&
                                     θ_st1 <= 0.12 && d0_st1 <= 0.50 && z_eddy_st1 <= 10.0)
                        line_seed = get(res1,:line_seed,nothing)
                        res2 = _stage_work!(stage_log, attempt, :bdf, dt, lines, st, old_s, nk, cfg, bc, L, C2 * dt, 1.0;
                                             u_grid_prescribed = ug_step, trace_x_weight, underflow_guard, line_seed,
                                             allow_cross_stage_reuse = allow_csr)
                        θ_st2  = nk.last_stage_theta
                        d0_st2 = nk.last_stage_d0
                        # Retry from the untouched TR state ONLY when an early failure (`niters <= 6`) was caused by
                        # an extrapolated `line_seed` or an accepted `it = 1` cross-stage reused-band step.
                        if !res2.converged &&
                           ((line_seed !== nothing && res2.niters <= 6) ||
                            (allow_csr && nk.used_cross_stage_step && res2.niters <= 6))
                            copyto!(st, st_g)
                            _predict_lagrangian!(st, st_g, cfg, bc, (1.0 - GAMMA) * dt)
                            res2_fb = _stage_work!(stage_log, attempt, :bdf_retry, dt, lines, st, old_s, nk, cfg, bc, L, C2 * dt, 1.0;
                                                    u_grid_prescribed = ug_step, trace_x_weight, underflow_guard,
                                                    allow_cross_stage_reuse = false)
                            θ_st2  = max(nk.last_stage_theta, 0.20)
                            d0_st2 = max(d0_st2, nk.last_stage_d0)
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
                                θ_nl   = max(θ_st1, θ_st2)
                                d0_nl  = max(d0_st1, d0_st2)
                                h211   = _h211b_step_factor(err, θ_nl, d0_nl, dt,
                                                            st.ctrl.dt_prev, st.ctrl.err_prev;
                                                            nrej_newton = nrej_newton,
                                                            nrej_err = nrej_err,
                                                            radiation_retry = radiation_retry)
                                fac          = h211.fac
                                secular_next = (st_g_out === nothing) &&
                                               _is_secular_be_core(st, cfg, dt * fac; err_prev = h211.err_state, dt_prev = dt)
                                compression  = _lagrangian_dt_phys(st, cfg, bc)
                                ssp_mass     = _eulerian_ssp_mass_dt_cap(st, cfg, dt; st_0 = st_n)
                                entrain      = _convective_entrainment_dt_cap(st_n, st, cfg; dt = dt, secular_be = secular_next)
                                dt_phys_next = min(compression, ssp_mass, entrain)
                                nk.next_limiter = if dt * fac <= dt_phys_next
                                    radiation_retry ? :radiation_retry :
                                    (nrej_newton > 0 ? :newton_retry :
                                    (h211.nl_dom ? :contraction : :controller))
                                elseif compression == dt_phys_next
                                    :compression
                                else
                                    :ssp_mass
                                end
                                st.dt_next = clamp(min(dt * fac, dt_phys_next), cfg.solver.dt_min, cfg.solver.dt_max)
                                st.ctrl.dt_prev  = dt
                                st.ctrl.err_prev = h211.err_state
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
                                fac = clamp(0.85 * ((err / 0.81) ^ (-1.0 / 3.0)), 0.25, 0.75)
                                dt = max(dt * fac, cfg.solver.dt_min)
                                continue
                            end
                        end
                    end
                end

                dt_bleach_cap = st_n.dt > 0.0 ? (2.0 * st_n.dt) : Inf
                try_bleach_be = tdc_cn_ringing ||
                                (nk.bleach_fold_detected && (nrej_newton >= 1 || dt <= dt_bleach_cap)) ||
                                (st_g_out === nothing && (nrej_newton >= 2 || (st_n.step == 0 && nrej_newton >= 1)))
                if try_bleach_be
                    copyto!(st, st_n)
                    _predict_lagrangian!(st, st_n, cfg, bc, dt)
                    res_be = _stage_work!(stage_log, attempt, :be_fallback, dt, lines, st, old_n, nk, cfg, bc, L, dt, 1.0;
                                           u_grid_prescribed = ug_step, trace_x_weight, underflow_guard)
                    if res_be.converged
                        _commit_step!(st,dt,clock)
                        secular_fb   = (st_g_out === nothing) &&
                                       _is_secular_be_core(st, cfg, dt; err_prev = max(st_n.ctrl.err_prev, 1.0e-4), dt_prev = dt)
                        compression  = _lagrangian_dt_phys(st, cfg, bc)
                        ssp_mass     = _eulerian_ssp_mass_dt_cap(st, cfg, dt; st_0 = st_n, use_be = secular_fb)
                        entrain      = _convective_entrainment_dt_cap(st_n, st, cfg; dt = dt, secular_be = secular_fb)
                        dt_phys_next = min(compression, ssp_mass, entrain)
                        fac_be = if tdc_cn_ringing && nrej_newton == 0
                            M_hs_fb = 0.0
                            @inbounds for k in 1:st.nz
                                drk = max(st.r[k + 1] - st.r[k], 0.0)
                                csk = sqrt(K_BOLTZ * max(st.T[k], 1.0) / M_H)
                                uk  = max(abs(st.u[k]), abs(st.u[k + 1]))
                                if st.T[k] >= 2500.0 && st.rho[k] * drk >= 1.0 && uk < 0.20 * csk
                                    M_hs_fb += max(st.m[k + 1] - st.m[k], 0.0)
                                end
                            end
                            relchg = 0.0
                            @inbounds for k in 1:st.nz
                                w_sh = M_hs_fb > 0.0 ?
                                       clamp(sqrt(max(st.m[k + 1] - st.m[k], 0.0) / (1.0e-3 * M_hs_fb)), 1.0e-3, 1.0) : 1.0
                                relchg = max(relchg,
                                             w_sh * abs(log(st.rho[k] / st_n.rho[k])),
                                             w_sh * abs(log(st.T[k]   / st_n.T[k])))
                            end
                            relchg > 0.0 ? clamp(0.90 * max(0.05, cfg.solver.dterr_rtol) / relchg, 0.70, 1.45) : 1.45
                        else
                            0.95
                        end
                        st.dt_next = clamp(min(dt * fac_be, dt_phys_next), cfg.solver.dt_min, cfg.solver.dt_max)
                        st.ctrl.dt_prev = dt
                        if !(tdc_cn_ringing && nrej_newton == 0)
                            st.ctrl.err_prev = max(st.ctrl.err_prev, 0.81)
                        end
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
                    used_be_fb = cfg.solver.integrator != :be
                    rtol_be = secular_be ? cfg.solver.dterr_rtol : 0.05
                    M_hs = 0.0
                    if secular_be || used_be_fb
                        @inbounds for k in 1:st.nz
                            drk = max(st.r[k + 1] - st.r[k], 0.0)
                            csk = sqrt(K_BOLTZ * max(st.T[k], 1.0) / M_H)
                            uk  = max(abs(st.u[k]), abs(st.u[k + 1]))
                            if st.T[k] >= 2500.0 && st.rho[k] * drk >= 1.0 && uk < 0.20 * csk
                                M_hs += max(st.m[k + 1] - st.m[k], 0.0)
                            end
                        end
                    end
                    relchg = 0.0
                    has_yn = cfg.microphysics.include_nucnet && st.nnuc == NNUC_NS
                    @inbounds for k in 1:st.nz
                        w_sh = ((secular_be || used_be_fb) && M_hs > 0.0) ?
                               clamp(sqrt(max(st.m[k + 1] - st.m[k], 0.0) / (1.0e-3 * M_hs)), 1.0e-3, 1.0) : 1.0
                        relchg = max(relchg,
                                     w_sh * abs(log(st.rho[k] / st_n.rho[k])),
                                     w_sh * abs(log(st.T[k]   / st_n.T[k])))
                        if has_yn
                            for i in 1:NNUC_NS
                                Xi   = NUC_AA[i] * st.Y_nuc[i, k]
                                Xi_n = NUC_AA[i] * st_n.Y_nuc[i, k]
                                relchg = max(relchg, abs(Xi - Xi_n) / max(Xi, Xi_n, 5.0e-2))
                            end
                        end
                    end
                    if secular_be && relchg > 1.5 * rtol_be && dt > cfg.solver.dt_min
                        copyto!(st, st_n)
                        nrej_err += 1
                        fac_cut = clamp(0.85 * sqrt(rtol_be / relchg), 0.20, 0.70)
                        dt = max(dt * fac_cut, cfg.solver.dt_min)
                        continue
                    end
                    _commit_step!(st,dt,clock)
                    fac_be_max = nrej_newton > 0 ? 1.0 : (secular_be ? (res_be.niters >= 8 ? 1.35 : 1.80) : (used_be_fb ? 1.65 : 1.35))
                    fac_err = relchg > 0.0 ? (0.90 * rtol_be / relchg) : fac_be_max
                    fac_nl  = secular_be ? ((THETA_NL_TARGET / max(nk.last_stage_theta, 1.0e-3)) ^ 0.70) : Inf
                    fac = clamp(min(fac_err, fac_nl), secular_be ? 0.35 : 0.50, fac_be_max)
                    secular_end  = secular_be || ((st_g_out === nothing) &&
                                   _is_secular_be_core(st, cfg, dt * fac; err_prev = max(st.ctrl.err_prev, 1.0e-4), dt_prev = dt))
                    dt_phys_next = min(_lagrangian_dt_phys(st, cfg, bc),
                                       _eulerian_ssp_mass_dt_cap(st, cfg, dt; st_0 = st_n, use_be = secular_end),
                                       _convective_entrainment_dt_cap(st_n, st, cfg; dt = dt, secular_be = secular_end))
                    st.dt_next = clamp(min(dt * fac, dt_phys_next), cfg.solver.dt_min, cfg.solver.dt_max)
                    st.ctrl.dt_prev = dt
                    if secular_be
                        st.ctrl.err_prev = min(max(st.ctrl.err_prev, 1.0e-4), 0.02)
                    end
                    st.ctrl.be_fallback_left = max(0, st.ctrl.be_fallback_left - 1)
                    st.ctrl.n_accept += 1
                    _flush_rejects!(st, nrej_newton, nrej_err)
                    return _with_budget(lines,(ok = true, dt_used = dt, mode = :be,
                            niters = res_be.niters, err_est = secular_be ? (relchg / rtol_be) : relchg))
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
        # Affine-covariant contraction & initial-defect rescaling on stage rejection:
        θ_fail  = max(nk.last_stage_theta, 1.05)
        d0_fail = nk.last_stage_d0
        f_th = (THETA_NL_TARGET / θ_fail) ^ 0.50
        f_d0 = (!stage1_ok && isfinite(d0_fail) && d0_fail > 2.0 * DELTA0_NL_TARGET) ?
               ((DELTA0_NL_TARGET / d0_fail) ^ 0.70) : 0.50
        f_retry = clamp(min(0.50, f_th, f_d0), 0.25, 0.50)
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
