"""
Right-preconditioned GMRES solving `J δ = -R0` in the Newton merit norm.

`ω` are the row factors of the merit norm of `newton_solve!`: `‖R‖_ω = ‖ω ∘ R‖₂` with `ω_i = w_row[i] / row_mer[i]`
(the trace/Wien-tail weights and the row scales of the line-search merit and of `trueres`, frozen for the Newton
iteration).  GMRES builds its Krylov basis orthonormal in the `ω`-inner product and tests `relres ≤ gmres_tol` on
`‖ω ∘ (R0 + J δ)‖ / ‖ω ∘ R0‖`, so the inexact-Newton condition `‖J δ + R0‖ ≤ η ‖R0‖` holds in the norm in which the line
search measures the step.  The Krylov space `K(J P, R0)` of the right-preconditioned operator is independent of `ω`
(the basis vectors live in the unscaled residual space, so a row with `ω_i = 0` needs no division); only the
minimized norm is `ω`.  `P = J_b⁻¹` is the band solve of the Ruiz-equilibrated `PentaSolver`; the Ruiz scales act
only inside that factorisation. With a supplied angular response we can
correct this inverse on a fresh unscaled band. The original Jacobian
still defines every product and the independent residual check.
"""
function gmres_solve!(δ, nk, st, old, sc, cfg, bc, L, dt, θ, ω;
                      angular_response::Union{Nothing,AngularResponse} = nothing,
                      reuse_limit::Int = typemax(Int),
                      precond_scale = nothing, row_precond_scale = nothing, kwargs...)
    extra = 0
    fresh = precond_scale === nothing && row_precond_scale === nothing
    angular = nothing
    if cfg.solver.precond_lw
        angular_response === nothing || throw(ArgumentError("Supply only one angular preconditioner"))
        if fresh
            grid = get(kwargs,:u_grid_prescribed,nothing)
            response = _lw_response(nk,st,old,sc,cfg,bc,L,dt,θ,grid)
            nk.lw_factor = _angular_factor(nk,L,response)
        end
        angular = nk.lw_factor
    elseif fresh && angular_response !== nothing
        angular = _angular_factor(nk, L, angular_response)
    end
    if angular !== nothing
        result = _gmres_solve!(δ, nk, st, old, sc, cfg, bc, L, dt, θ, ω;
                               angular, precond_scale, row_precond_scale, kwargs...)
        result.ok && return result
        # Recompute any unreliable direction through the ordinary band.
        extra = result.iters
    end
    # Angular solves have their own independent residual check and retry.
    # Preserve both passes and their combined work count on that path.
    result = _gmres_solve!(δ, nk, st, old, sc, cfg, bc, L, dt, θ, ω;
                           reuse_limit = angular === nothing ? reuse_limit : typemax(Int),
                           precond_scale, row_precond_scale, kwargs...)
    return (; result..., iters = result.iters + extra)
end

function _gmres_solve!(δ::Vector{Float64}, nk::NKWorkspace,
                      st::SimState, old::OldStageData, sc::NewtonScales,
                      cfg::TitanConfig, bc::BoundarySpec, L::EqLayout,
                      dt::Float64, θ::Float64, ω::Vector{Float64};
                      angular = nothing,
                      reuse_limit::Int = typemax(Int),
                      row_mer::Union{Nothing,Vector{Float64}} = nothing,
                      precond_scale::Union{Nothing,Vector{Float64}} = nothing,
                      row_precond_scale::Union{Nothing,Vector{Float64}} = nothing,
                      rtol_override::Float64 = -1.0,
                      ω_mer::Union{Nothing,Vector{Float64}} = nothing,
                      mer_abs_tol::Float64 = 0.0,
                      u_grid_prescribed = nothing,
                      eos_nuc_pre = nothing)
    n = nk.n
    maxit = min(cfg.solver.gmres_max_iter, size(nk.H, 2))
    rtol  = rtol_override > 0.0 ? rtol_override : cfg.solver.gmres_tol

    V, Z, H, cs, sn, g, w, y = nk.V, nk.Z, nk.H, nk.cs, nk.sn, nk.g, nk.w, nk.y
    ωe = nk.ωe
    if row_mer === nothing
        @inbounds for i in 1:n
            ωe[i] = ω[i] > 0.0 ? ω[i] : 1.0e-30
        end
    else
        @inbounds for i in 1:n
            if ω[i] > 0.0
                ωe[i] = ω[i]
            else
                s = row_mer[i]
                ωe[i] = 1.0e-30 / (s > 0.0 ? s : 1.0)
            end
        end
    end
    # Scale-before-squaring ω-inner product <a, b>_ω = Σ (ωe_i a_i)(ωe_i b_i)
    # (prevents ω_i² and a_i b_i overflow/underflow -> NaN on extreme CGS scales, while ω_floor keeps the norm strictly PD)
    @inline dotω(a, b) = (s = 0.0; @inbounds for i in 1:n; s += (ωe[i] * a[i]) * (ωe[i] * b[i]); end; s)
    fmask = nk.floor_mask
    has_fmask = any(fmask)
    if has_fmask
        @inbounds for i in 1:n
            fmask[i] && (ωe[i] = 0.0)
        end
    end
    @inbounds for i in 1:n
        V[i, 1] = (has_fmask && fmask[i]) ? 0.0 : -nk.R0[i]
    end
    β = sqrt(dotω(view(V, :, 1), view(V, :, 1)))
    if β == 0.0 || !isfinite(β)
        fill!(δ, 0.0)
        return (ok = isfinite(β), iters = 0, relres = 0.0, mer_ok = isfinite(β))
    end
    @. V[:, 1] /= β
    fill!(g, 0.0)
    g[1] = β

    k_used = 0
    relres = 1.0
    mer_ok = ω_mer === nothing || mer_abs_tol <= 0.0
    for k in 1:maxit
        # The caller rejects any longer cross-stage solve unconditionally.
        # Reaching this point means even the last permitted iteration did
        # not meet both criteria. Never return the partial direction.
        if k > reuse_limit
            fill!(δ, 0.0)
            return (ok = false, iters = k_used, relres = relres, mer_ok = mer_ok)
        end
        nk.gmres_total += 1
        k_used = k
        # Right precondition: z_k = D_s J_b^{-1} D_r v_k (with D_s = s_band ./ s_cur, D_r = cross-stage row ratio)
        if row_precond_scale === nothing
            solve!(view(Z, :, k), nk.penta, view(V, :, k))
        else
            @inbounds @simd for i in 1:n
                w[i] = row_precond_scale[i] * V[i, k]
            end
            solve!(view(Z, :, k), nk.penta, w)
        end
        # Apply the inverse in band coordinates, between the right-hand
        # side and column transformations, even on a cross-stage reuse.
        angular === nothing || _correct_angular!(view(Z, :, k), nk, δ, angular)
        if precond_scale !== nothing
            @inbounds @simd for i in 1:n
                Z[i, k] *= precond_scale[i]
            end
        end
        if has_fmask
            @inbounds for i in 1:n
                fmask[i] && (Z[i, k] = 0.0)
            end
        end
        if row_mer !== nothing
            res_flr = 0.05 * rtol * β
            masked_k1 = false
            @inbounds for i in 1:n
                ωe[i] == 0.0 && (Z[i, k] = 0.0; continue)
                zik = Z[i, k]
                w_eff_i = ω[i] * max(row_mer[i], 1.0e-300)
                if w_eff_i <= 1.0e-12 &&
                   (!isfinite(zik) || abs(zik) > 1.0e50 || (abs(zik) > 1.0e8 && w_eff_i * abs(zik) <= 1.0e-8)) &&
                   (ω[i] * abs(nk.R0[i]) <= res_flr) &&
                   (k == 1 || ωe[i] * abs(V[i, k]) <= 1.0e-4)
                    Z[i, k] = 0.0
                    ωe[i] = 0.0
                    if k == 1 && V[i, 1] != 0.0
                        V[i, 1] = 0.0
                        masked_k1 = true
                    end
                end
            end
            if masked_k1
                β_new = sqrt(dotω(view(V, :, 1), view(V, :, 1)))
                if β_new > 0.0 && isfinite(β_new)
                    sc_b = β / β_new
                    @. V[:, 1] *= sc_b
                    @. Z[:, 1] *= sc_b
                    β = β_new
                    g[1] = β_new
                end
            end
        end
        if !all(isfinite, view(Z, :, k))
            if k >= 2
                k_used = k - 1
                break
            end
            fill!(δ, 0.0)
            return (ok = false, iters = k, relres = Inf, mer_ok = false)
        end

        # Matrix-vector product w = J * z_k (matched nonlocal/1st-order lresp operator for local :m1 closure)
        fnl_jv = cfg.radiation.closure === :m1
        lrm_jv = (fnl_jv && cfg.solver.precond_first_order_lresp) ? 1 : 3
        jv_ad!(w, view(Z, :, k), st, old, sc, cfg, bc, L, dt, θ;
               u_grid_prescribed, eos_nuc_pre, lresp_mode = lrm_jv, freeze_nonlocal = fnl_jv, nk)
        if !all(isfinite, w)
            if k >= 2
                k_used = k - 1
                break
            end
            fill!(δ, 0.0)
            return (ok = false, iters = k, relres = Inf, mer_ok = false)
        end

        # Modified Gram-Schmidt in the ω-inner product (2 passes for numerical orthogonality)
        fill!(view(H, 1:(k + 1), k), 0.0)
        for _ in 1:2
            for j in 1:k
                h = dotω(view(V, :, j), w)
                H[j, k] += h
                @. w -= h * @view(V[:, j])
            end
        end
        hn = sqrt(dotω(w, w))
        H[k + 1, k] = hn
        if hn > 0.0
            @. V[:, k + 1] = w / hn
        end

        # Apply prior Givens rotations
        for j in 1:(k - 1)
            t1 =  cs[j] * H[j, k] + sn[j] * H[j + 1, k]
            t2 = -sn[j] * H[j, k] + cs[j] * H[j + 1, k]
            H[j, k]     = t1
            H[j + 1, k] = t2
        end
        # New Givens rotation
        r_g = hypot(H[k, k], H[k + 1, k])
        if r_g == 0.0
            k_used = max(k - 1, 0)
            break
        end
        # Guard against Arnoldi rank collapse after achieving >= 10^3 residual drop:
        # continuing into a near-null column (`r_g << H[1, 1]` with `|cs| << 1`) explodes `cond(H)` and
        # destroys Float64 mantissa precision in `δ = Z * y` on stiff 10^11-conditioned simplex pairs.
        if k >= 2 && abs(g[k]) <= min(1.0e-3, 1.0e9 * (cfg.solver.newton_tol * cfg.solver.newton_tol)) * β &&
           (r_g < 1.0e-2 * max(H[1, 1], 1.0e-30) || abs(H[k, k]) < 1.0e-3 * r_g)
            k_used = k - 1
            relres = abs(g[k]) / β
            mer_ok = ω_mer === nothing || mer_abs_tol <= 0.0 || abs(g[k]) <= mer_abs_tol
            break
        end
        cs[k] = H[k, k] / r_g
        sn[k] = H[k + 1, k] / r_g
        H[k, k]     = r_g
        H[k + 1, k] = 0.0
        g[k + 1]    = -sn[k] * g[k]
        g[k]        =  cs[k] * g[k]

        relres = abs(g[k + 1]) / β
        if relres <= rtol || hn == 0.0
            if hn == 0.0 || ω_mer === nothing || mer_abs_tol <= 0.0 || abs(g[k + 1]) <= mer_abs_tol
                mer_ok = true
                break
            end
            # Exact O(k) inverse-Givens recovery of q = H_orig * y_k - β * e_1 so R0 + J * δ_k = V[:, 1:(k+1)] * q
            fill!(view(y, 1:k), 0.0)
            qk1 = -g[k + 1]
            @inbounds for j in k:-1:1
                t1 = y[j]
                t2 = j == k ? qk1 : y[j + 1]
                y[j] = cs[j] * t1 - sn[j] * t2
                bj   = sn[j] * t1 + cs[j] * t2
                if j == k
                    qk1 = bj
                else
                    y[j + 1] = bj
                end
            end
            mer2_k = 0.0
            @inbounds for i in 1:n
                (has_fmask && fmask[i]) && continue
                ωmi = ω_mer[i]
                ωmi > 0.0 || continue
                s_i = V[i, k + 1] * qk1
                for j in 1:k
                    s_i += V[i, j] * y[j]
                end
                ri_m = ωmi * s_i
                mer2_k += ri_m * ri_m
            end
            if mer2_k <= mer_abs_tol * mer_abs_tol
                mer_ok = true
                break
            end
        end
    end

    # Back-solve upper triangular H[1:k_used, 1:k_used] * y = g[1:k_used]
    for i in k_used:-1:1
        s = g[i]
        for j in (i + 1):k_used
            s -= H[i, j] * y[j]
        end
        y[i] = H[i, i] != 0.0 ? s / H[i, i] : 0.0
    end
    fill!(δ, 0.0)
    for k in 1:k_used
        yk = y[k]
        @inbounds @simd for i in 1:n
            δ[i] += yk * Z[i, k]
        end
    end
    if angular !== nothing && all(isfinite, δ)
        fnl_jv = cfg.radiation.closure === :m1
        lrm_jv = (fnl_jv && cfg.solver.precond_first_order_lresp) ? 1 : 3
        jv_ad!(w, δ, st, old, sc, cfg, bc, L, dt, θ;
               u_grid_prescribed, eos_nuc_pre, lresp_mode = lrm_jv, freeze_nonlocal = fnl_jv, nk)
        w .+= nk.R0
        direct = sqrt(dotω(w, w)) / β
        if ω_mer !== nothing && mer_abs_tol > 0.0
            mer2_d = 0.0
            @inbounds for i in 1:n
                (has_fmask && fmask[i]) && continue
                rm = ω_mer[i] * w[i]
                mer2_d += rm * rm
            end
            mer_ok = mer2_d <= mer_abs_tol * mer_abs_tol
        end
        return (ok = isfinite(direct) && direct <= rtol && mer_ok, iters = k_used, relres = direct, mer_ok = mer_ok)
    end
    return (ok = isfinite(relres) && all(isfinite, δ), iters = k_used, relres = relres, mer_ok = mer_ok)
end
