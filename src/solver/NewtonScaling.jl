@inline function _posmap_inv_increment(d::Float64)::Float64
    d <= 0.0 && return 0.0
    u = d > 0.5 ? max(d - 0.5 * (d / (1.0 + d))^2, 0.0) : d
    for _ in 1:3
        op = 1.0 + u
        r  = u / op
        g  = u + 0.5 * r * r - d
        gp = 1.0 + r / (op * op)
        u  = max(u - g / gp, 0.0)
    end
    return u
end

@inline _posmap_inv(y::Float64)::Float64 = y >= 1.0 ? _posmap_inv_increment(y-1) : -_posmap_inv_increment(1/y-1)

@inline _radiation_step(d,g,st) =
    _linear_to_posmap_step(d; compensated=g <= size(st.E_lo,1))

"""
Map linearized relative step `δ_lin = Δq / q₀` on a `posmap`-parameterized unknown (`E_g`, `Y_nuc`)
to its `posmap` coordinate `δ` so that `q₀ * posmap(δ) == q₀ * (1 + δ_lin)` identically for all `δ_lin ≥ -0.9`
(1-step exact on linear radiation/isotope equations and exact quadratic Newton basin around `δ_lin = 0`),
with a `C¹` strictly positive floor `ratio_min = 1e-4` (4 decades/step instead of `posmap(-1) = 0.471×`)
for `δ_lin < -0.9`.
"""
@inline function _linear_to_posmap_step(δ_lin::Float64; ratio_min::Float64 = 1.0e-4,
                                        compensated::Bool = false)::Float64
    δ_lin == 0.0 && return 0.0
    if δ_lin >= -0.9
        # For a compensated state avoid rounding 1+d before recovering
        # the increment. For a decrease, 1/(1+d)-1 = -d/(1+d).
        if compensated
            return δ_lin >= 0 ? _posmap_inv_increment(δ_lin) : -_posmap_inv_increment(-δ_lin/(1+δ_lin))
        end
        return _posmap_inv(1.0 + δ_lin)
    else
        span = 0.1 - ratio_min
        y = ratio_min + span * exp((δ_lin + 0.9) / span)
        return _posmap_inv(y)
    end
end

const SIMPLEX_COMP_WALL = 1.0 - (1.0 - SIMPLEX_COMP_MIN)

@inline function _simplex_lin_mult(d::Float64; ratio_min::Float64 = 1.0e-12)::Float64
    d == 0.0 && return 1.0
    return d >= 0.0 ? (1.0 + d) : max(exp(max(d, -40.0)), ratio_min)
end

@inline function _simplex_lin_inc(d::Float64; ratio_min::Float64 = 1.0e-12,
                                  exp_drain::Bool = true)::Float64
    d == 0.0 && return 0.0
    if exp_drain
        if d <= 0.0
            return max(expm1(max(d, -40.0)), ratio_min - 1.0)
        elseif d <= 1.2
            # Two-sided C² exponential retraction around d = 0 preserves mass-action bilinear/monomial
            # invariants x_a(α) x_b(α) = x_{a,0} x_{b,0} exp(α(δ_a + δ_b)) across opposite-signed steps.
            return expm1(d)
        else
            u  = d - 1.2
            e0 = exp(1.2)
            return e0 * (1.0 + u + 0.5 * (u * u) / (1.0 + u)) - 1.0
        end
    elseif d >= 0.0
        r = d / (1.0 + d)
        return d + 0.5 * r * r
    else
        u = -d
        r = u / (1.0 + u)
        q = u + 0.5 * r * r
        return max(-q / (1.0 + q), ratio_min - 1.0)
    end
end

@inline function _simplex_ratio_posmap_inv(inc_num::Float64, inc_den::Float64)::Float64
    inc_num == inc_den && return 0.0
    if inc_num >= inc_den
        return _posmap_inv_increment((inc_num - inc_den) / (1.0 + inc_den))
    else
        return -_posmap_inv_increment((inc_den - inc_num) / (1.0 + inc_num))
    end
end

"""
Map scaled linearized 3-state simplex tangent `(α δ1_lin, α δ2_lin)` of `unpack_species_softmax`
(`(c0, x1_0, x2_0)`) at trial step size `α ∈ (0, 1]` to `posmap` coordinates `(δ1_eff, δ2_eff)` so
`unpack_species_softmax(x0, (δ1_eff, δ2_eff))` decouples the neutral-complement mode `d0 = -dbar`
from the ionized-pair ratio mode `d1 - d2` across all `c0 > 0` (preventing `posmap` common-mode
step crushing `1 / (1 + |dbar|)` when `c0 ≪ 1` or on the `SIMPLEX_COMP_WALL` ceiling), while
delivering exact linear wake-up `1 + d_i(α)` for `d_i(α) >= 0` and `C¹` exponential draining
`exp(d_i(α))` down to `ratio_min = 1e-12` for `d_i(α) < 0` (`f(0) = 1, f'(0) = 1`).
"""
@inline function _remap_simplex_pair(x1_0::Float64, x2_0::Float64,
                                     δ1::Float64, δ2::Float64,
                                     fm1::Bool, fm2::Bool;
                                     ratio_min::Float64 = 1.0e-12,
                                     underflow_guard::Float64 = 1.0e-250,
                                     exp_drain::Bool = true)::Tuple{Float64,Float64}
    (fm1 && fm2) && return (δ1, δ2)
    (δ1 == 0.0 && δ2 == 0.0) && return (0.0, 0.0)
    (!isfinite(δ1) || !isfinite(δ2)) && return (δ1, δ2)
    c0 = max(1.0 - x1_0 - x2_0, 1.0e-300)
    d1_in = fm1 ? 0.0 : δ1
    d2_in = fm2 ? 0.0 : δ2
    b1 = max(x1_0, 1.0e-300)
    b2 = max(x2_0, 1.0e-300)
    S0 = c0 + b1 + b2
    dbar = (b1 * d1_in + b2 * d2_in) / S0
    d0 = -dbar
    d1 = d1_in - dbar
    d2 = d2_in - dbar
    (!isfinite(d0) || !isfinite(d1) || !isfinite(d2)) && return (d1_in, d2_in)
    exp0 = exp_drain && (c0 > 1.0e-6) && (abs(dbar) <= 20.0)
    expi = exp_drain && (abs(dbar) <= 20.0)
    rmin0 = exp0 ? ratio_min : 1.0e-15
    rmini = expi ? ratio_min : 1.0e-15
    inc0 = clamp(_simplex_lin_inc(d0; ratio_min = rmin0, exp_drain = exp0), rmin0 - 1.0, 1.0e290)
    if underflow_guard > 0.0 && d0 < 0.0
        inc0 = max(inc0, min(0.0, SIMPLEX_COMP_WALL / c0 - 1.0))
    end
    inc1 = fm1 ? inc0 : clamp(_simplex_lin_inc(d1; ratio_min = rmini, exp_drain = expi), rmini - 1.0, 1.0e290)
    inc2 = fm2 ? inc0 : clamp(_simplex_lin_inc(d2; ratio_min = rmini, exp_drain = expi), rmini - 1.0, 1.0e290)
    return (fm1 ? 0.0 : _simplex_ratio_posmap_inv(inc1, inc0),
            fm2 ? 0.0 : _simplex_ratio_posmap_inv(inc2, inc0))
end

@inline function _is_draining_E(g::Int, k::Int, nz::Int, old::OldStageData, nk::NKWorkspace,
                                E0_diag::Array{Float64,3},
                                p_scale::Union{Nothing,Vector{Float64}},
                                r_scale::Union{Nothing,Vector{Float64}},
                                L::EqLayout)::Bool
    (1 <= k <= nz) || return false
    eqE = L.iE0 + 2 * g - 1
    iE  = (k - 1) * L.neqn + eqE
    r0  = nk.R0[iE]
    r0 > 0.0 || return false
    old.E_vol[g, k] <= 0.0 && return true
    diag_sc = abs(E0_diag[eqE, eqE, k])
    p_scale !== nothing && (diag_sc /= max(p_scale[iE], 1.0e-30))
    r_scale !== nothing && (diag_sc /= max(r_scale[iE], 1.0e-30))
    return r0 > 2.0 * diag_sc
end

@inline function _is_draining_pos(idx::Int, eq::Int, kb::Int, old_q::Float64, nk::NKWorkspace,
                                  E0_diag::Array{Float64,3},
                                  p_scale::Union{Nothing,Vector{Float64}},
                                  r_scale::Union{Nothing,Vector{Float64}})::Bool
    r0 = nk.R0[idx]
    r0 > 0.0 || return false
    old_q <= 0.0 && return true
    diag_sc = abs(E0_diag[eq, eq, kb])
    p_scale !== nothing && (diag_sc /= max(p_scale[idx], 1.0e-30))
    r_scale !== nothing && (diag_sc /= max(r_scale[idx], 1.0e-30))
    return r0 > 2.0 * diag_sc
end

function _measure_step_dmax(st::SimState, δ::Vector{Float64}, w_row::Vector{Float64},
                            L::EqLayout, trace_x_weight::Float64, α::Float64 = 1.0,
                            sc::Union{Nothing,NewtonScales} = nothing;
                            θdt::Float64 = 0.0,
                            fmask::Union{Nothing,Vector{Bool}} = nothing,
                            remap_x::Bool = false,
                            exp_drain_x::Bool = true,
                            underflow_guard::Float64 = 1.0e-250)
    dmax = 0.0
    dmax_exp = 0.0
    dmax_qs = 0.0
    @inbounds for j in 1:(st.nz + 1)
        off = (j - 1) * L.neqn
        dj = max(α * abs(δ[off + L.ir]), α * abs(δ[off + L.im]), α * abs(δ[off + L.iu]))
        if j <= st.nz
            drho = α * abs(δ[off + L.id])
            dT   = α * abs(δ[off + L.it])
            dj       = max(dj, drho, dT)
            dmax_exp = max(dmax_exp, drho, dT)
            for g in 1:L.ng
                idx = off + L.iE0 + 2 * g - 1
                # Measure actual physical relative change |E_new - E| / max(E, 1e-10 ΣE) = w_E |posmap(α δ_E) - 1|
                # (asymptotically |α δ_E| on active groups; prevents algebraic w_E * δ_E cancellation lock on draining stiff groups)
                dE_w = w_row[idx] * abs(posmap(α * δ[idx]) - 1.0)
                dj       = max(dj, dE_w)
                dmax_exp = max(dmax_exp, log1p(dE_w))
            end
            if L.ns > 0
                has_ny = L.ny == NNUC_NS && st.nnuc == NNUC_NS && trace_x_weight > 0.0
                w_H  = 1.0
                w_He = 1.0
                w_D  = 1.0
                w_HD = 1.0
                if has_ny
                    yH  = max(st.Y_nuc[I_P, j] + st.Y_nuc[I_D, j], 0.0)
                    yHe = max(st.Y_nuc[I_HE3, j] + st.Y_nuc[I_HE4, j], 0.0)
                    yD  = max(st.Y_nuc[I_D, j], 0.0)
                    yHD = min(yH, yD)
                    w_H  = yH  / max(yH,  trace_x_weight)
                    w_He = yHe / max(yHe, trace_x_weight)
                    w_D  = yD  / max(yD,  trace_x_weight)
                    w_HD = yHD / max(yHD, trace_x_weight)
                end
                inc_D = L.ns >= 6
                δx_t = if remap_x && L.ns >= 2
                    fm1 = fmask !== nothing && fmask[off + L.ix0 + 1]
                    fm2 = fmask !== nothing && fmask[off + L.ix0 + 2]
                    d1, d2 = _remap_simplex_pair(st.x_chem[1, j], st.x_chem[2, j],
                                                 α * δ[off + L.ix0 + 1], α * δ[off + L.ix0 + 2], fm1, fm2;
                                                 underflow_guard = underflow_guard, exp_drain = exp_drain_x)
                    d3, d4 = if L.ns >= 4
                        fm3 = fmask !== nothing && fmask[off + L.ix0 + 3]
                        fm4 = fmask !== nothing && fmask[off + L.ix0 + 4]
                        _remap_simplex_pair(st.x_chem[3, j], st.x_chem[4, j],
                                            α * δ[off + L.ix0 + 3], α * δ[off + L.ix0 + 4], fm3, fm4;
                                            underflow_guard = underflow_guard, exp_drain = exp_drain_x)
                    else
                        (0.0, 0.0)
                    end
                    d5, d6 = if L.ns >= 6
                        fm5 = fmask !== nothing && fmask[off + L.ix0 + 5]
                        fm6 = fmask !== nothing && fmask[off + L.ix0 + 6]
                        _remap_simplex_pair(st.x_chem[5, j], st.x_chem[6, j],
                                            α * δ[off + L.ix0 + 5], α * δ[off + L.ix0 + 6], fm5, fm6;
                                            underflow_guard = underflow_guard, exp_drain = exp_drain_x)
                    else
                        (0.0, 0.0)
                    end
                    (d1, d2, d3, d4, d5, d6)
                else
                    ntuple(s -> (s <= L.ns ? α * δ[off + L.ix0 + s] : 0.0), Val(6))
                end
                sp_new = unpack_species_softmax(view(st.x_chem, :, j), δx_t, inc_D)
                x_new_t = (sp_new.xHp, sp_new.xH2, sp_new.xHep, sp_new.xHepp, sp_new.xDp, sp_new.xHD)
                for s in 1:L.ns
                    x0_s = st.x_chem[s, j]
                    w_el = s <= 2 ? w_H : (s <= 4 ? w_He : (s == 5 ? w_D : w_HD))
                    dx_w = w_el * abs(x_new_t[s] - x0_s) / max(x0_s, trace_x_weight, 1.0e-300)
                    dj       = max(dj, dx_w)
                    dmax_exp = max(dmax_exp, log1p(dx_w))
                end
                if L.ns >= 2
                    c0_H = 1.0 - st.x_chem[1, j] - st.x_chem[2, j]
                    if c0_H > 1.0e-4 && sp_new.xH > 0.0
                        dmax_exp = max(dmax_exp, w_H * min(abs(log(max(sp_new.xH, 1.0e-8) / c0_H)), 20.0))
                    end
                end
                if L.ns >= 4
                    c0_He = 1.0 - st.x_chem[3, j] - st.x_chem[4, j]
                    if c0_He > 1.0e-4 && sp_new.xHe > 0.0
                        dmax_exp = max(dmax_exp, w_He * min(abs(log(max(sp_new.xHe, 1.0e-8) / c0_He)), 20.0))
                    end
                end
            end
            if L.ny > 0
                for i in 1:L.ny
                    dYi = α * δ[off + L.iy0 + i]
                    Yi  = st.Y_nuc[i, j]
                    w_y = Yi / max(Yi, trace_x_weight)
                    dY_w = w_y * abs(posmap(dYi) - 1.0)
                    dj       = max(dj, dY_w)
                    dmax_exp = max(dmax_exp, log1p(dY_w))
                end
            end
        end
        for g in 1:L.ng
            idx = off + L.iF0 + 2 * g
            dj = max(dj, w_row[idx] * α * abs(δ[idx]))
        end
        dmax    = max(dmax, dj)
        dmax_qs = max(dmax_qs, dj)
        if L.iw > 0
            dw_raw = α * δ[off + L.iw]
            dw_eff = (sc === nothing || st.w[j] < 0.0) ? abs(dw_raw) :
                abs(max(st.w[j] + sc.s_w[j] * dw_raw, 0.0) - st.w[j]) / max(sc.s_w[j], 1.0e-30)
            dmax = max(dmax, dw_eff)
            if sc !== nothing && st.w[j] >= 0.0 && θdt > 0.0 && sc.s_u[j] * θdt > 100.0 * sc.s_r[j]
                dw_phys = abs(max(st.w[j] + sc.s_w[j] * dw_raw, 0.0) - st.w[j])
                cs_sc   = max(sc.s_u[j], 1.0e-30)
                w_mach  = max(abs(st.w[j]), sc.s_w[j])
                dw_qs   = min(dw_eff, max(1.0e-3 * dw_phys / cs_sc, 2.0 * w_mach * dw_phys / (cs_sc * cs_sc)))
                dmax_qs = max(dmax_qs, dw_qs)
            else
                dmax_qs = max(dmax_qs, dw_eff)
            end
        end
    end
    return (dmax, dmax_exp, dmax_qs)
end

"""
    _row_weights(st, L, trace_x_weight) -> Vector{Float64}

The ONE definition of the row weights of the Newton convergence test (`trueres`, final check) and of the
line-search merit, which also weight the E_g / F_g corrections of `dmax`: empty Wien-tail radiation groups and
trace species must not control convergence.  E_g row of zone k: `E_g / max(E_g, 1e-10 ΣE)`; F_g row of node j:
`Fs / max(Fs, 1e-10 c ΣE_face)` with `Fs = max(|F_g|, c E_g,face)` (face-averaged E_g; equal to 1 whenever
`E_g,face ≥ 1e-10 ΣE_face`); x_s and Y_i rows `x / max(x, trace_x_weight)`; all other rows 1.
"""
function _row_weights(st::SimState, L::EqLayout, trace_x_weight::Float64)
    w = ones(Float64, L.neqn * (st.nz + 1))
    @inbounds for j in 1:(st.nz + 1)
        off = (j - 1) * L.neqn
        if L.ng > 0
            if j <= st.nz
                Etot_k = 0.0
                for g in 1:L.ng; Etot_k += st.E[g, j]; end
                efloor = 1e-10 * max(Etot_k, 1e-30)
                for g in 1:L.ng
                    w[off + L.iE0 + 2 * g - 1] = st.E[g, j] / max(st.E[g, j], efloor)
                end
            end
            Etot_j = 0.0
            for g in 1:L.ng
                Eg_j = j == 1 ? st.E[g, 1] : (j == st.nz + 1 ? st.E[g, st.nz] : 0.5 * (st.E[g, j - 1] + st.E[g, j]))
                Etot_j += Eg_j
            end
            fflr = 1e-10 * C_LIGHT * max(Etot_j, 1e-30)
            for g in 1:L.ng
                Eg_j = j == 1 ? st.E[g, 1] : (j == st.nz + 1 ? st.E[g, st.nz] : 0.5 * (st.E[g, j - 1] + st.E[g, j]))
                Fg_s = max(abs(st.F[g, j]), C_LIGHT * Eg_j)
                w[off + L.iF0 + 2 * g] = Fg_s / max(Fg_s, fflr)
            end
        end
        if j <= st.nz
            has_ny = L.ny == NNUC_NS && st.nnuc == NNUC_NS && trace_x_weight > 0.0
            w_H  = 1.0
            w_He = 1.0
            w_D  = 1.0
            w_HD = 1.0
            if has_ny
                yH  = max(st.Y_nuc[I_P, j] + st.Y_nuc[I_D, j], 0.0)
                yHe = max(st.Y_nuc[I_HE3, j] + st.Y_nuc[I_HE4, j], 0.0)
                yD  = max(st.Y_nuc[I_D, j], 0.0)
                yHD = min(yH, yD)
                w_H  = yH  / max(yH,  trace_x_weight)
                w_He = yHe / max(yHe, trace_x_weight)
                w_D  = yD  / max(yD,  trace_x_weight)
                w_HD = yHD / max(yHD, trace_x_weight)
            end
            for s in 1:L.ns
                xs = st.x_chem[s, j]
                xc = max(1.0 - xs, 0.0)
                w_el = s <= 2 ? w_H : (s <= 4 ? w_He : (s == 5 ? w_D : w_HD))
                rc_w = trace_x_weight > 0.0 ? (xc / max(xc, trace_x_weight)) : 1.0
                w_c  = rc_w * rc_w
                w[off + L.ix0 + s] = w_el * (xs / max(xs, trace_x_weight)) * w_c
            end
            for i in 1:L.ny
                Yi = st.Y_nuc[i, j]
                w[off + L.iy0 + i] = Yi / max(Yi, trace_x_weight)
            end
        end
    end
    return w
end

"""
Solve the nonlinear system `R(state ⊕ δ) = 0` in place on `st` via Newton-Krylov
(or direct Ruiz-equilibrated band Newton if `cfg.solver.use_krylov == false`).
Returns `(converged::Bool, niters::Int, dmax::Float64, trueres::Float64)`.

With TDC convection the `w` rows are the exact Fischer–Burmeister complementarity function
(`w ≥ 0, F ≥ 0, w F = 0`); the iteration is a semismooth Newton method on it: the AD Jacobian is an
element of the generalized Jacobian of that residual everywhere, including the active corner
`(w, F) = (0, F ≥ 0)` where the row is `δw = 0` (see `TDC.fb_smooth`), and the squared row-scaled residual used
by the Armijo line search is the (continuously differentiable) Fischer–Burmeister merit function.

Globalization (one path for every state; residual, Jacobian elements and convergence test unchanged):
merit `M(x) = ‖W D⁻¹ R(x)‖₂` with `W` (trace weights) and `D` frozen at the linearization point.  `D_r = max_c |J_b[r,c]|`
except on an FB row, where `D_r = max(max_c |∂phi/∂δ_c|, max_c |∂F/∂δ_c|)`: the scale of the row, not of the current
element (on the active branch `w = 0 < F` the element is `(1, 0)` and `max_c |∂phi/∂δ_c| = s_w = w_floor c_s` would
measure a step that drives `F` negative, `phi = 2F`, in units of `s_w`).
(1) Newton direction `d` (GMRES), Armijo backtracking `M(x ⊕ α d) ≤ (1 - 10⁻⁴ α) M(x)`, `α = α₀, α₀/2, …` (12 trials).
(2) If that fails: Cauchy step of `Ψ = M²/2` on its Gauss–Newton model, `d_c = t_c g`, `g = -J_bᵀ W² D⁻² R` (assembled
band, non-local couplings frozen), `t_c = -(W D⁻¹ R)·(W D⁻¹ J g) / ‖W D⁻¹ J g‖²` with the EXACT `J g` (one ForwardDiff
pass); taken only if that exact slope is negative; Armijo `Ψ(x ⊕ α d_c) ≤ Ψ(x) + 10⁻⁴ α t_c (W D⁻¹ R)·(W D⁻¹ J g)`,
12 trials.  (3) If both fail the solve fails, as before.
"""
function _pack_scale_vec!(out::Vector{Float64}, st::SimState, sc::NewtonScales, L::EqLayout, nb::Int)
    fill!(out, 1.0)
    nz = nb - 1
    @inbounds for j in 1:nb
        off = (j - 1) * L.neqn
        out[off + L.ir] = sc.s_r[j]
        out[off + L.im] = sc.s_m[j]
        out[off + L.iu] = sc.s_u[j]
        if j <= nz
            out[off + L.id] = max(st.rho[j], 1.0e-300)
            out[off + L.it] = max(st.T[j], 1.0e-300)
            for g in 1:L.ng
                out[off + L.iE0 + 2 * g - 1] = max(st.E[g, j], 1.0e-300)
            end
            for i in 1:L.ny
                out[off + L.iy0 + i] = st.Y_nuc[i, j] > 0.0 ? st.Y_nuc[i, j] : 1.0e-30
            end
        end
        for g in 1:L.ng
            out[off + L.iF0 + 2 * g] = sc.s_F[g, j]
        end
        if L.iw > 0
            out[off + L.iw] = sc.s_w[j]
        end
    end
    return out
end
