"""
Matrix-free Newton-Krylov solver with colored ForwardDiff block-pentadiagonal
preconditioner (`BlockSolver.PentaSolver`) and per-equation AD-vs-FD Jacobian gate (`nkcheck`).

Design invariants:
- Exact directional derivative `J·v` via single ForwardDiff dual-number pass.
- Colored 5-color ForwardDiff assembly of the block-pentadiagonal preconditioner `J_b`
  (zero hand-coded analytical Jacobian bugs!).
- Right-preconditioned GMRES with Ruiz-equilibrated `PentaSolver`, plus Armijo/backtracking
  line search on scaled residual norm.
- Hard CI Gate 1 (`nkcheck`): verifies `|J_AD · v - J_FD · v|` per equation & zone < 1e-6.
"""
module NewtonKrylov

using LinearAlgebra
using ForwardDiff
using ForwardDiff: Dual, value, partials
using ..Constants: C_LIGHT
using ..Config: TitanConfig
using ..State: SimState
using ..BlockSolver: PentaSolver, factorize!, solve!
using ..Residuals: BoundarySpec, EqLayout, NewtonScales, OldStageData,
                   compute_scales, apply_update!, precomp_nuc_eos, residual!

"""Preallocated workspace for colored ForwardDiff Jacobian assembly and GMRES."""
mutable struct NKWorkspace
    neqn::Int
    nb::Int
    n::Int
    R0::Vector{Float64}
    R_try::Vector{Float64}
    δ::Vector{Float64}
    E::NTuple{5,Array{Float64,3}}
    penta::PentaSolver
    # GMRES Arnoldi buffers
    V::Matrix{Float64}
    Z::Matrix{Float64}
    H::Matrix{Float64}
    cs::Vector{Float64}
    sn::Vector{Float64}
    g::Vector{Float64}
    w::Vector{Float64}
    y::Vector{Float64}
end

function NKWorkspace(neqn::Int, nb::Int; max_gmres::Int = 40)
    n = neqn * nb
    E = ntuple(_ -> zeros(Float64, neqn, neqn, nb), 5)
    return NKWorkspace(
        neqn, nb, n,
        zeros(n), zeros(n), zeros(n),
        E, PentaSolver(neqn, nb),
        zeros(n, max_gmres + 1), zeros(n, max_gmres),
        zeros(max_gmres + 1, max_gmres),
        zeros(max_gmres), zeros(max_gmres),
        zeros(max_gmres + 1), zeros(n), zeros(max_gmres),
    )
end

"""
Exact directional derivative `Jv = (∂R/∂δ)|_{δ=0} · v` via a single ForwardDiff pass.
"""
struct _NKJvTag end
struct _NKBandTag end

function jv_ad!(Jv::AbstractVector{Float64}, v::AbstractVector{Float64},
                st::SimState, old::OldStageData, sc::NewtonScales,
                cfg::TitanConfig, bc::BoundarySpec, L::EqLayout,
                dt::Float64, θ::Float64;
                u_grid_prescribed = nothing,
                eos_nuc_pre = nothing)
    n = length(v)
    D = Dual{ForwardDiff.Tag{_NKJvTag,Float64},Float64,1}
    δd = Vector{D}(undef, n)
    @inbounds for i in 1:n
        δd[i] = D(0.0, ForwardDiff.Partials((v[i],)))
    end
    Rd = Vector{D}(undef, n)
    residual!(Rd, δd, st, old, sc, cfg, bc, L, dt, θ; u_grid_prescribed, eos_nuc_pre)
    @inbounds for i in 1:n
        Jv[i] = partials(Rd[i], 1)
    end
    return Jv
end

const _BAND_CHUNK = 8

"""
Assemble the exact block-pentadiagonal preconditioner `E = (Em2, Em1, E00, Ep1, Ep2)`
at `δ = 0` using 5-color ForwardDiff with fixed chunk width `_BAND_CHUNK = 8`
(precompiles once for ALL `neqn` — grey, 6-group, coupled chemistry, TDC!).
"""
function assemble_band!(nk::NKWorkspace, st::SimState, old::OldStageData, sc::NewtonScales,
                        cfg::TitanConfig, bc::BoundarySpec, L::EqLayout,
                        dt::Float64, θ::Float64;
                        u_grid_prescribed = nothing,
                        eos_nuc_pre = nothing)
    neqn, nb, n = nk.neqn, nk.nb, nk.n
    for m in 1:5
        fill!(nk.E[m], 0.0)
    end
    pre_loc = eos_nuc_pre === nothing ? precomp_nuc_eos(st, old, cfg, θ) : eos_nuc_pre

    C = _BAND_CHUNK
    D = Dual{ForwardDiff.Tag{_NKBandTag,Float64},Float64,C}
    δd = Vector{D}(undef, n)
    Rd = Vector{D}(undef, n)
    zero_p = ForwardDiff.Partials(ntuple(_ -> 0.0, Val(C)))
    unit_p = ntuple(j -> ForwardDiff.Partials(ntuple(i -> i == j ? 1.0 : 0.0, Val(C))), Val(C))

    recorded_R0 = false
    for j0 in 1:C:neqn
        nch = min(C, neqn - j0 + 1)
        for color in 1:5
            @inbounds for i in 1:n
                δd[i] = D(0.0, zero_p)
            end
            @inbounds for cb in color:5:nb
                off = (cb - 1) * neqn
                for jj in 1:nch
                    δd[off + j0 + jj - 1] = D(0.0, unit_p[jj])
                end
            end
            residual!(Rd, δd, st, old, sc, cfg, bc, L, dt, θ;
                      u_grid_prescribed, freeze_nonlocal = true, eos_nuc_pre = pre_loc)
            if !recorded_R0
                @inbounds for i in 1:n
                    nk.R0[i] = value(Rd[i])
                end
                recorded_R0 = true
            end
            # Scatter block columns cb into row blocks kb = cb - o (o ∈ -2:2)
            @inbounds for cb in color:5:nb
                for o in -2:2
                    kb = cb - o
                    (1 <= kb <= nb) || continue
                    M = nk.E[o + 3]
                    roff = (kb - 1) * neqn
                    for i in 1:neqn
                        p = partials(Rd[roff + i])
                        for jj in 1:nch
                            M[i, j0 + jj - 1, kb] = p[jj]
                        end
                    end
                end
            end
        end
    end
    return nk.R0
end

"""
Right-preconditioned GMRES solving `J δ = -R0` using Ruiz-equilibrated `PentaSolver`
as preconditioner and exact `jv_ad!` for matrix-vector products.
"""
function gmres_solve!(δ::Vector{Float64}, nk::NKWorkspace,
                      st::SimState, old::OldStageData, sc::NewtonScales,
                      cfg::TitanConfig, bc::BoundarySpec, L::EqLayout,
                      dt::Float64, θ::Float64;
                      u_grid_prescribed = nothing,
                      eos_nuc_pre = nothing)
    n = nk.n
    dr = nk.penta.dr
    maxit = min(cfg.solver.gmres_max_iter, size(nk.H, 2))
    rtol  = cfg.solver.gmres_tol

    # Left-scale residual by Ruiz row scales dr so GMRES minimizes equilibrated norm
    V, Z, H, cs, sn, g, w, y = nk.V, nk.Z, nk.H, nk.cs, nk.sn, nk.g, nk.w, nk.y
    @inbounds for i in 1:n
        V[i, 1] = -dr[i] * nk.R0[i]
    end
    β = norm(view(V, :, 1))
    if β == 0.0 || !isfinite(β)
        fill!(δ, 0.0)
        return (ok = isfinite(β), iters = 0, relres = 0.0)
    end
    @. V[:, 1] /= β
    fill!(g, 0.0)
    g[1] = β

    k_used = 0
    relres = 1.0
    for k in 1:maxit
        k_used = k
        # Right precondition: z_k = J_b^{-1} (D_r^{-1} v_k)
        @inbounds for i in 1:n
            w[i] = V[i, k] / dr[i]
        end
        solve!(view(Z, :, k), nk.penta, w)
        if !all(isfinite, view(Z, :, k))
            fill!(δ, 0.0)
            return (ok = false, iters = k, relres = Inf)
        end

        # Exact matrix-vector product w = D_r * (J * z_k)
        jv_ad!(w, view(Z, :, k), st, old, sc, cfg, bc, L, dt, θ; u_grid_prescribed, eos_nuc_pre)
        @inbounds for i in 1:n
            w[i] *= dr[i]
        end

        # Modified Gram-Schmidt (2 passes for numerical orthogonality)
        fill!(view(H, 1:(k + 1), k), 0.0)
        for _ in 1:2
            for j in 1:k
                h = dot(view(V, :, j), w)
                H[j, k] += h
                @. w -= h * @view(V[:, j])
            end
        end
        hn = norm(w)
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
            break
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
    return (ok = isfinite(relres) && all(isfinite, δ), iters = k_used, relres = relres)
end

"""Copy of a (`Base.@kwdef`) config struct with the given fields replaced; follows added/removed fields."""
_with_fields(x::T; kw...) where {T} =
    T(; merge(NamedTuple{fieldnames(T)}(ntuple(i -> getfield(x, i), fieldcount(T))), NamedTuple(kw))...)

_cfg_with_fbeps(cfg::TitanConfig, eps_val::Float64) =
    _with_fields(cfg; convection = _with_fields(cfg.convection; fb_eps = eps_val))

"""Smoothing sequence `ε = 1e-6 → 1e-10` of the Fischer–Burmeister continuation (the final stage is exact, `ε = 0`)."""
const FB_CONTINUATION_EPS = (1.0e-6, 1.0e-10)

"""
Solve the nonlinear system `R(state ⊕ δ) = 0` in place on `st` via Newton-Krylov
(or direct Ruiz-equilibrated band Newton if `cfg.solver.use_krylov == false`).
Returns `(converged::Bool, niters::Int, dmax::Float64, trueres::Float64)`.

When exact unsmoothed Fischer–Burmeister TDC (`cfg.convection.enabled && cfg.convection.fb_eps == 0.0`)
is active and direct semismooth Newton stalls at an active-set kink `(w = 0, F ≥ 0)` (where
`∂φ/∂F = 0`), applies Kanzow (1996, SIAM J. Optim. 6, 487) / Chen, Qi & Sun (1998, Math. Comp. 67, 519)
smoothing-continuation globalization (`ε = 1e-6 → 1e-10 → 0.0`), ALWAYS finishing with an exact
`fb_eps = 0.0` Newton polish so the converged discrete solution is strictly unchanged (§0.2).
"""
function newton_solve!(st::SimState, old::OldStageData, nk::NKWorkspace,
                       cfg::TitanConfig, bc::BoundarySpec, L::EqLayout,
                       dt::Float64, θ::Float64;
                       u_grid_prescribed = nothing,
                       trace_x_weight::Float64 = 1e-8,
                       underflow_guard::Float64 = 1e-250)
    use_fb_cont = cfg.convection.enabled && cfg.convection.fb_eps == 0.0
    st_init = use_fb_cont ? copy(st) : nothing
    res = _newton_solve_core!(st, old, nk, cfg, bc, L, dt, θ;
                              u_grid_prescribed, trace_x_weight, underflow_guard)
    if res.converged || !use_fb_cont
        return res
    end

    # Kanzow (1996) / Chen–Qi–Sun (1998) smoothing-continuation globalization for exact fb_eps = 0:
    # guide the iterate off the degenerate (w = 0, F >= 0) corner, then polish strictly at fb_eps = 0.0!
    st_work = copy(st_init)
    cont = _fb_continuation!(st_work, old, nk, cfg, bc, L, dt, θ;
                             u_grid_prescribed, trace_x_weight, underflow_guard)
    if cont.converged
        copyto!(st, st_work)
        return (converged = true, niters = res.niters + cont.niters, dmax = cont.dmax, trueres = cont.trueres)
    end
    return res
end

"""
Fischer–Burmeister smoothing continuation `ε = 1e-6 → 1e-10 → 0` (`FB_CONTINUATION_EPS`, then the config's own
exact `fb_eps`) applied in place to `st_work` (the pre-solve iterate). Every stage is a full `_newton_solve_core!`;
a failing smoothed stage aborts. The LAST stage uses `cfg` itself, so a converged result solves the unchanged
exact discrete system; the smoothing only globalizes. Returns `(converged, niters, dmax, trueres)` of the whole
sequence (`dmax`, `trueres` from the exact stage).
"""
function _fb_continuation!(st_work::SimState, old::OldStageData, nk::NKWorkspace,
                           cfg::TitanConfig, bc::BoundarySpec, L::EqLayout,
                           dt::Float64, θ::Float64;
                           u_grid_prescribed = nothing,
                           trace_x_weight::Float64 = 1e-8,
                           underflow_guard::Float64 = 1e-250)
    tot_it = 0
    for eps_val in FB_CONTINUATION_EPS
        r = _newton_solve_core!(st_work, old, nk, _cfg_with_fbeps(cfg, eps_val), bc, L, dt, θ;
                                u_grid_prescribed, trace_x_weight, underflow_guard)
        tot_it += r.niters
        r.converged || return (converged = false, niters = tot_it, dmax = Inf, trueres = Inf)
    end
    r_exact = _newton_solve_core!(st_work, old, nk, cfg, bc, L, dt, θ;
                                  u_grid_prescribed, trace_x_weight, underflow_guard)
    tot_it += r_exact.niters
    return (converged = r_exact.converged, niters = tot_it, dmax = r_exact.dmax, trueres = r_exact.trueres)
end

function _newton_solve_core!(st::SimState, old::OldStageData, nk::NKWorkspace,
                             cfg::TitanConfig, bc::BoundarySpec, L::EqLayout,
                             dt::Float64, θ::Float64;
                             u_grid_prescribed = nothing,
                             trace_x_weight::Float64 = 1e-8,
                             underflow_guard::Float64 = 1e-250)
    tol    = cfg.solver.newton_tol
    maxit  = cfg.solver.newton_max_iter
    n      = nk.n
    δ_zero = zeros(Float64, n)
    st_try = copy(st)

    dmax    = Inf
    trueres = Inf
    for it in 1:maxit
        sc = compute_scales(st, cfg)
        eos_nuc_pre = precomp_nuc_eos(st, old, cfg, θ)
        assemble_band!(nk, st, old, sc, cfg, bc, L, dt, θ; u_grid_prescribed, eos_nuc_pre)
        if !all(isfinite, nk.R0)
            return (converged = false, niters = it, dmax = Inf, trueres = Inf)
        end

        ok_lu = factorize!(nk.penta, nk.E)
        if !ok_lu
            return (converged = false, niters = it, dmax = Inf, trueres = Inf)
        end

        # Row Jacobian max-norm max_c |J_b[r, c]| (measures |R_r| directly in unknown correction units!)
        row_jmax = zeros(Float64, n)
        @inbounds for kb in 1:nk.nb
            r0 = (kb - 1) * nk.neqn
            for o in -2:2
                cb = kb + o
                (1 <= cb <= nk.nb) || continue
                M = nk.E[o + 3]
                for i in 1:nk.neqn
                    mx = row_jmax[r0 + i]
                    for j in 1:nk.neqn
                        a = abs(M[i, j, kb])
                        a > mx && (mx = a)
                    end
                    row_jmax[r0 + i] = mx
                end
            end
        end

        trueres = 0.0
        @inbounds for j in 1:nk.nb
            off = (j - 1) * L.neqn
            Etot_k = 0.0
            if j <= st.nz && L.ng > 0
                for g in 1:L.ng; Etot_k += st.E[g, j]; end
            end
            efloor = 1e-10 * max(Etot_k, 1e-30)
            for i in 1:L.neqn
                idx = off + i
                s = row_jmax[idx]
                v = s > 0.0 ? abs(nk.R0[idx]) / s : abs(nk.R0[idx])
                if j <= st.nz
                    if L.ng > 0 && L.iE0 < i <= L.iE0 + 2 * L.ng && isodd(i - L.iE0)
                        g = (i - L.iE0 + 1) >> 1
                        v *= st.E[g, j] / max(st.E[g, j], efloor)
                    elseif L.ns > 0 && L.ix0 < i <= L.ix0 + L.ns
                        xs = st.x_chem[i - L.ix0, j]
                        v *= xs / max(xs, trace_x_weight)
                    elseif L.ny > 0 && L.iy0 < i <= L.iy0 + L.ny
                        Yi = st.Y_nuc[i - L.iy0, j]
                        v *= Yi / max(Yi, trace_x_weight)
                    end
                end
                v > trueres && (trueres = v)
            end
        end

        # Linear solve for Newton step δ
        if cfg.solver.use_krylov
            gres = gmres_solve!(nk.δ, nk, st, old, sc, cfg, bc, L, dt, θ; u_grid_prescribed, eos_nuc_pre)
            if !gres.ok
                return (converged = false, niters = it, dmax = Inf, trueres = trueres)
            end
        else
            @inbounds for i in 1:n
                nk.w[i] = -nk.R0[i]
            end
            solve!(nk.δ, nk.penta, nk.w)
            if !all(isfinite, nk.δ)
                return (converged = false, niters = it, dmax = Inf, trueres = trueres)
            end
        end

        # Measure convergence step dmax (energy-weighted for empty Wien-tail E_g groups)
        # and log-step cap dmax_exp (only for exponential updates ρ, T so linear posmap E_g jumps aren't throttled!)
        dmax = 0.0
        dmax_exp = 0.0
        @inbounds for j in 1:(st.nz + 1)
            off = (j - 1) * L.neqn
            dmax = max(dmax, abs(nk.δ[off + L.ir]), abs(nk.δ[off + L.im]), abs(nk.δ[off + L.iu]))
            if j <= st.nz
                drho = abs(nk.δ[off + L.id])
                dT   = abs(nk.δ[off + L.it])
                dmax     = max(dmax, drho, dT)
                dmax_exp = max(dmax_exp, drho, dT)
                if L.ng > 0
                    Etot_k = 0.0
                    for g in 1:L.ng; Etot_k += st.E[g, j]; end
                    efloor = 1e-10 * max(Etot_k, 1e-30)
                    for g in 1:L.ng
                        dEg = nk.δ[off + L.iE0 + 2 * g - 1]
                        w_e = st.E[g, j] / max(st.E[g, j], efloor)
                        dmax = max(dmax, w_e * abs(dEg))
                    end
                end
                if L.ns > 0
                    xH_rem  = max(1.0 - st.x_chem[1, j] - st.x_chem[2, j], 0.0)
                    xHe_rem = max(1.0 - st.x_chem[3, j] - st.x_chem[4, j], 0.0)
                    xD_rem  = L.ns >= 6 ? max(1.0 - st.x_chem[5, j] - st.x_chem[6, j], 0.0) : 1.0
                    for s in 1:L.ns
                        dxs = nk.δ[off + L.ix0 + s]
                        xs  = st.x_chem[s, j]
                        xr  = s <= 2 ? xH_rem : (s <= 4 ? xHe_rem : xD_rem)
                        w_x = (xs / max(xs, trace_x_weight)) * (xr / max(xr, trace_x_weight))
                        dmax = max(dmax, w_x * abs(dxs))
                    end
                end
                if L.ny > 0
                    for i in 1:L.ny
                        dYi = nk.δ[off + L.iy0 + i]
                        Yi  = st.Y_nuc[i, j]
                        w_y = Yi / max(Yi, trace_x_weight)
                        dmax = max(dmax, w_y * abs(dYi))
                    end
                end
            end
            if L.ng > 0
                Etot_j = 0.0
                for g in 1:L.ng
                    Eg_j = j == 1 ? st.E[g, 1] : (j == st.nz + 1 ? st.E[g, st.nz] : 0.5 * (st.E[g, j - 1] + st.E[g, j]))
                    Etot_j += Eg_j
                end
                fflr = 1e-10 * C_LIGHT * max(Etot_j, 1e-30)
                for g in 1:L.ng
                    Eg_j = j == 1 ? st.E[g, 1] : (j == st.nz + 1 ? st.E[g, st.nz] : 0.5 * (st.E[g, j - 1] + st.E[g, j]))
                    Fg_s = max(abs(st.F[g, j]), C_LIGHT * Eg_j)
                    w_f  = Fg_s / max(Fg_s, fflr)
                    dmax = max(dmax, w_f * abs(nk.δ[off + L.iF0 + 2 * g]))
                end
            end
            if L.iw > 0
                dmax = max(dmax, abs(nk.δ[off + L.iw]))
            end
        end
        if !isfinite(dmax) || !isfinite(dmax_exp)
            return (converged = false, niters = it, dmax = Inf, trueres = trueres)
        end

        # Backtracking line search ensuring finite residual, positive geometry (r_{k+1} > r_k),
        # and decrease in row-normalized residual norm using FIXED per-iteration trace weights w_row
        # (frozen across merit0 and merit1 so exact Newton steps ALWAYS satisfy Armijo descent!)
        w_row = ones(Float64, n)
        @inbounds for j in 1:st.nz
            off = (j - 1) * L.neqn
            Etot_k = 0.0
            if L.ng > 0
                for g in 1:L.ng; Etot_k += st.E[g, j]; end
                efloor = 1e-10 * max(Etot_k, 1e-30)
                for g in 1:L.ng
                    w_row[off + L.iE0 + 2 * g - 1] = st.E[g, j] / max(st.E[g, j], efloor)
                end
            end
            for s in 1:L.ns
                xs = st.x_chem[s, j]
                w_row[off + L.ix0 + s] = xs / max(xs, trace_x_weight)
            end
            for i in 1:L.ny
                Yi = st.Y_nuc[i, j]
                w_row[off + L.iy0 + i] = Yi / max(Yi, trace_x_weight)
            end
        end
        merit0 = 0.0
        @inbounds for i in 1:n
            s = row_jmax[i]
            r_sc = w_row[i] * (s > 0.0 ? nk.R0[i] / s : nk.R0[i])
            merit0 += r_sc * r_sc
        end
        merit0 = sqrt(merit0)
        # Cap only exponential ρ/T jumps to <= 4.0 (factor e^4 ≈ 55) so linear posmap E_g/x_s/Y_i jumps take α = 1!
        α = min(1.0, 4.0 / max(dmax_exp, 4.0))
        accepted = false
        for _ in 1:12
            copyto!(st_try, st)
            apply_update!(st_try, nk.δ, sc, L; α = α, underflow_guard = underflow_guard)
            # Check positive cell widths (r[k+1] > r[k]) and finite positive E_g, x_chem, Y_nuc
            geom_ok = true
            @inbounds for k in 1:st.nz
                if !(st_try.r[k + 1] > st_try.r[k]) || !isfinite(st_try.rho[k]) || !isfinite(st_try.T[k])
                    geom_ok = false
                    break
                end
                for g in 1:L.ng
                    if !(st_try.E[g, k] > 0.0) || !isfinite(st_try.E[g, k])
                        geom_ok = false
                        break
                    end
                end
                for s in 1:L.ns
                    if !(st_try.x_chem[s, k] > 0.0) || !isfinite(st_try.x_chem[s, k])
                        geom_ok = false
                        break
                    end
                end
                for i in 1:L.ny
                    if !(st_try.Y_nuc[i, k] > 0.0) || !isfinite(st_try.Y_nuc[i, k])
                        geom_ok = false
                        break
                    end
                end
                geom_ok || break
            end
            if geom_ok
                sc_try = compute_scales(st_try, cfg)
                residual!(nk.R_try, δ_zero, st_try, old, sc_try, cfg, bc, L, dt, θ; u_grid_prescribed)
                if all(isfinite, nk.R_try)
                    merit1 = 0.0
                    @inbounds for i in 1:n
                        s = row_jmax[i]
                        r_sc = w_row[i] * (s > 0.0 ? nk.R_try[i] / s : nk.R_try[i])
                        merit1 += r_sc * r_sc
                    end
                    merit1 = sqrt(merit1)
                    if merit1 <= (1.0 - 1e-4 * α) * merit0 || merit1 <= 1e-12 * max(1.0, merit0) || dmax <= tol
                        copyto!(st, st_try)
                        accepted = true
                        break
                    end
                end
            end
            α *= 0.5
        end
        if !accepted
            return (converged = false, niters = it, dmax = dmax, trueres = trueres)
        end

        # Recompute true residual at updated state if step is small
        if α * dmax <= tol
            sc_f = compute_scales(st, cfg)
            residual!(nk.R_try, δ_zero, st, old, sc_f, cfg, bc, L, dt, θ; u_grid_prescribed)
            tr_f = 0.0
            @inbounds for j in 1:nk.nb
                off = (j - 1) * L.neqn
                Etot_k = 0.0
                if j <= st.nz && L.ng > 0
                    for g in 1:L.ng; Etot_k += st.E[g, j]; end
                end
                efloor = 1e-10 * max(Etot_k, 1e-30)
                for i in 1:L.neqn
                    idx = off + i
                    s = row_jmax[idx]
                    v = s > 0.0 ? abs(nk.R_try[idx]) / s : abs(nk.R_try[idx])
                    if j <= st.nz
                        if L.ng > 0 && L.iE0 < i <= L.iE0 + 2 * L.ng && isodd(i - L.iE0)
                            g = (i - L.iE0 + 1) >> 1
                            v *= st.E[g, j] / max(st.E[g, j], efloor)
                        elseif L.ns > 0 && L.ix0 < i <= L.ix0 + L.ns
                            xs = st.x_chem[i - L.ix0, j]
                            v *= xs / max(xs, trace_x_weight)
                        elseif L.ny > 0 && L.iy0 < i <= L.iy0 + L.ny
                            Yi = st.Y_nuc[i - L.iy0, j]
                            v *= Yi / max(Yi, trace_x_weight)
                        end
                    end
                    v > tr_f && (tr_f = v)
                end
            end
            if tr_f <= max(10.0 * tol, 1e-8)
                return (converged = true, niters = it, dmax = α * dmax, trueres = tr_f)
            end
        end
    end
    return (converged = false, niters = maxit, dmax = dmax, trueres = trueres)
end

"""
Hard CI Gate 1 (`nkcheck`): verify ForwardDiff `J·v` against central finite differences
`(R(ε v) - R(-ε v)) / (2ε)` on EVERY equation and EVERY zone, plus AD repeatability!

- Evaluates `jv_ad!` 3× on the same state and measures `ad_repeat_err` (must be `0.0` bit-identical).
- Scans `eps_list` (default `(1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9)`), taking the per-row
  minimum over `ε` (`max_rel_err`, v1 `mineps` gate) AND verifying that every row reaches
  `< plateau_tol` (default `1e-5`) across at least two consecutive `ε` decades (`plateau_ok`,
  `two_dec_err`), distinguishing genuine AD defects from isolated FD cancellation.

Returns `(max_rel_err, worst_eq, worst_block, per_eq_max, ad_repeat_err, two_dec_err, plateau_ok)`.
"""
function nkcheck(st::SimState, old::OldStageData, cfg::TitanConfig, bc::BoundarySpec,
                 dt::Float64, θ::Float64;
                 eps_list = (1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9),
                 plateau_tol::Float64 = 1e-5,
                 u_grid_prescribed = nothing)
    L = EqLayout(cfg)
    nb = st.nz + 1
    n = L.neqn * nb
    sc = compute_scales(st, cfg)

    # Deterministic smooth non-zero probe direction v
    v = [0.7 * sin(1.3 * i + 0.5) + 0.3 * cos(0.7 * i) for i in 1:n]
    v ./= norm(v)

    # AD repeatability check: 3 identical calls must be bit-identical (zero state leakage!)
    Jv_ad  = zeros(Float64, n)
    Jv_ad2 = zeros(Float64, n)
    Jv_ad3 = zeros(Float64, n)
    jv_ad!(Jv_ad,  v, st, old, sc, cfg, bc, L, dt, θ; u_grid_prescribed)
    jv_ad!(Jv_ad2, v, st, old, sc, cfg, bc, L, dt, θ; u_grid_prescribed)
    jv_ad!(Jv_ad3, v, st, old, sc, cfg, bc, L, dt, θ; u_grid_prescribed)
    ad_repeat_err = 0.0
    @inbounds for i in 1:n
        d = max(abs(Jv_ad[i] - Jv_ad2[i]), abs(Jv_ad2[i] - Jv_ad3[i]))
        d > ad_repeat_err && (ad_repeat_err = d)
    end

    Rp = zeros(Float64, n)
    Rm = zeros(Float64, n)
    neps = length(eps_list)
    row_errs = Matrix{Float64}(undef, n, neps)
    best_row_err = fill(Inf, n)
    per_eq_scale = zeros(Float64, L.neqn)
    for kb in 1:nb, eq in 1:L.neqn
        idx = (kb - 1) * L.neqn + eq
        s = abs(Jv_ad[idx])
        s > per_eq_scale[eq] && (per_eq_scale[eq] = s)
    end

    for (ie, eps) in enumerate(eps_list)
        residual!(Rp,  eps .* v, st, old, sc, cfg, bc, L, dt, θ; u_grid_prescribed)
        residual!(Rm, -eps .* v, st, old, sc, cfg, bc, L, dt, θ; u_grid_prescribed)
        @inbounds for kb in 1:nb, eq in 1:L.neqn
            idx = (kb - 1) * L.neqn + eq
            jv_fd = (Rp[idx] - Rm[idx]) / (2.0 * eps)
            denom = max(abs(Jv_ad[idx]), abs(jv_fd), 1e-10 * per_eq_scale[eq], 1e-30)
            err = abs(Jv_ad[idx] - jv_fd) / denom
            row_errs[idx, ie] = err
            err < best_row_err[idx] && (best_row_err[idx] = err)
        end
    end

    per_eq_max = zeros(Float64, L.neqn)
    max_err = 0.0
    worst_eq = 0
    worst_kb = 0
    two_dec_err = 0.0
    for kb in 1:nb, eq in 1:L.neqn
        idx = (kb - 1) * L.neqn + eq
        err = best_row_err[idx]
        err > per_eq_max[eq] && (per_eq_max[eq] = err)
        if err > max_err
            max_err = err
            worst_eq = eq
            worst_kb = kb
        end
        # Best two-consecutive-decade plateau error for this row
        best_pair = neps >= 2 ? minimum(max(row_errs[idx, ie], row_errs[idx, ie + 1]) for ie in 1:(neps - 1)) : err
        best_pair > two_dec_err && (two_dec_err = best_pair)
    end
    plateau_ok = (two_dec_err <= plateau_tol) && (ad_repeat_err == 0.0)
    return (max_rel_err = max_err, worst_eq = worst_eq, worst_block = worst_kb,
            per_eq_max = per_eq_max, ad_repeat_err = ad_repeat_err,
            two_dec_err = two_dec_err, plateau_ok = plateau_ok)
end

export NKWorkspace, jv_ad!, assemble_band!, gmres_solve!, newton_solve!, nkcheck

end # module NewtonKrylov
