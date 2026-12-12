@inline function _posmap_inv_ge1(y::Float64)::Float64
    d = y - 1.0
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

@inline _posmap_inv(y::Float64)::Float64 = y >= 1.0 ? _posmap_inv_ge1(y) : -_posmap_inv_ge1(1.0 / y)

"""
Map linearized relative step `δ_lin = Δq / q₀` on a `posmap`-parameterized unknown (`E_g`, `Y_nuc`)
to its `posmap` coordinate `δ` so that `q₀ * posmap(δ) == q₀ * (1 + δ_lin)` identically for all `δ_lin ≥ -0.9`
(1-step exact on linear radiation/isotope equations and exact quadratic Newton basin around `δ_lin = 0`),
with a `C¹` strictly positive floor `ratio_min = 1e-4` (4 decades/step instead of `posmap(-1) = 0.471×`)
for `δ_lin < -0.9`.
"""
@inline function _linear_to_posmap_step(δ_lin::Float64; ratio_min::Float64 = 1.0e-4)::Float64
    δ_lin == 0.0 && return 0.0
    if δ_lin >= -0.9
        return _posmap_inv(1.0 + δ_lin)
    else
        span = 0.1 - ratio_min
        y = ratio_min + span * exp((δ_lin + 0.9) / span)
        return _posmap_inv(y)
    end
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
                            sc::Union{Nothing,NewtonScales} = nothing)
    dmax = 0.0
    dmax_exp = 0.0
    @inbounds for j in 1:(st.nz + 1)
        off = (j - 1) * L.neqn
        dmax = max(dmax, α * abs(δ[off + L.ir]), α * abs(δ[off + L.im]), α * abs(δ[off + L.iu]))
        if j <= st.nz
            drho = α * abs(δ[off + L.id])
            dT   = α * abs(δ[off + L.it])
            dmax     = max(dmax, drho, dT)
            dmax_exp = max(dmax_exp, drho, dT)
            for g in 1:L.ng
                idx = off + L.iE0 + 2 * g - 1
                # Measure actual physical relative change |E_new - E| / max(E, 1e-10 ΣE) = w_E |posmap(α δ_E) - 1|
                # (asymptotically |α δ_E| on active groups; prevents algebraic w_E * δ_E cancellation lock on draining stiff groups)
                dE_w = w_row[idx] * abs(posmap(α * δ[idx]) - 1.0)
                dmax     = max(dmax, dE_w)
                dmax_exp = max(dmax_exp, log1p(dE_w))
            end
            if L.ns > 0
                xH_rem  = max(1.0 - st.x_chem[1, j] - st.x_chem[2, j], 0.0)
                xHe_rem = max(1.0 - st.x_chem[3, j] - st.x_chem[4, j], 0.0)
                xD_rem  = L.ns >= 6 ? max(1.0 - st.x_chem[5, j] - st.x_chem[6, j], 0.0) : 1.0
                for s in 1:L.ns
                    dxs = α * δ[off + L.ix0 + s]
                    xs  = st.x_chem[s, j]
                    xr  = s <= 2 ? xH_rem : (s <= 4 ? xHe_rem : xD_rem)
                    w_x = (xs / max(xs, trace_x_weight)) * (xr / max(xr, trace_x_weight))
                    dx_w = w_x * abs(posmap(dxs) - 1.0)
                    dmax     = max(dmax, dx_w)
                    dmax_exp = max(dmax_exp, log1p(dx_w))
                end
            end
            if L.ny > 0
                for i in 1:L.ny
                    dYi = α * δ[off + L.iy0 + i]
                    Yi  = st.Y_nuc[i, j]
                    w_y = Yi / max(Yi, trace_x_weight)
                    dY_w = w_y * abs(posmap(dYi) - 1.0)
                    dmax     = max(dmax, dY_w)
                    dmax_exp = max(dmax_exp, log1p(dY_w))
                end
            end
        end
        for g in 1:L.ng
            idx = off + L.iF0 + 2 * g
            dmax = max(dmax, w_row[idx] * α * abs(δ[idx]))
        end
        if L.iw > 0
            dw_raw = α * δ[off + L.iw]
            dw_eff = (sc === nothing || st.w[j] < 0.0) ? abs(dw_raw) :
                abs(max(st.w[j] + sc.s_w[j] * dw_raw, 0.0) - st.w[j]) / max(sc.s_w[j], 1.0e-30)
            dmax = max(dmax, dw_eff)
        end
    end
    return (dmax, dmax_exp)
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
            for s in 1:L.ns
                xs = st.x_chem[s, j]
                w[off + L.ix0 + s] = xs / max(xs, trace_x_weight)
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
                out[off + L.iy0 + i] = max(st.Y_nuc[i, j], 1.0e-300)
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
