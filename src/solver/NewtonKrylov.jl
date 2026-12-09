"""
Matrix-free Newton-Krylov solver with colored ForwardDiff block-pentadiagonal
preconditioner (`BlockSolver.PentaSolver`) and per-equation AD-vs-FD Jacobian gate (`nkcheck`).

Design invariants:
- Exact directional derivative `J·v` via single ForwardDiff dual-number pass.
- Colored 5-color ForwardDiff assembly of the block-pentadiagonal preconditioner `J_b`
  (zero hand-coded analytical Jacobian bugs!).
- Right-preconditioned GMRES with Ruiz-equilibrated `PentaSolver`, plus Armijo/backtracking
  line search on scaled residual norm, with a Cauchy (steepest-descent) step when Newton backtracking is exhausted.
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
using ..FreeEnergyEOS: EOSConvergenceError
using ..LinearResponse: LRespCache
using ..Residuals: BoundarySpec, EqLayout, NewtonScales, OldStageData,
                   compute_scales, posmap, apply_update!, precomp_nuc_eos, residual!

struct _NKJvTag end
struct _NKBandTag end
struct _NKBandFastTag end
const _BAND_CHUNK = 43
const _BAND_FAST_CHUNK = 25
const _NKJvDual       = Dual{ForwardDiff.Tag{_NKJvTag,Float64},Float64,1}
const _NKBandDual     = Dual{ForwardDiff.Tag{_NKBandTag,Float64},Float64,_BAND_CHUNK}
const _NKBandFastDual = Dual{ForwardDiff.Tag{_NKBandFastTag,Float64},Float64,_BAND_FAST_CHUNK}

"""Preallocated workspace for colored ForwardDiff Jacobian assembly and GMRES."""
mutable struct NKWorkspace
    neqn::Int
    nb::Int
    n::Int
    R0::Vector{Float64}
    R_try::Vector{Float64}
    δ::Vector{Float64}
    E::NTuple{5,Array{Float64,3}}
    Fjmax::Vector{Float64}   # max_c |∂F_tdc[j]/∂δ_c| (TDC operator inside the FB row j), from the band assembly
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
    # Cauchy-step buffers (filled before use)
    ωr::Vector{Float64}
    gdir::Vector{Float64}
    Jg::Vector{Float64}
    ωm::Vector{Float64}      # merit-norm row factors of the current Newton iteration
    ωe::Vector{Float64}      # regularized positive-definite GMRES row factors (floor on zero-weight rows)
    # Preallocated AD residual buffers for jv_ad! and assemble_band!
    δd_jv::Vector{_NKJvDual}
    Rd_jv::Vector{_NKJvDual}
    δd_band::Vector{_NKBandDual}
    Rd_band::Vector{_NKBandDual}
    Fd_band::Vector{_NKBandDual}
    δd_band25::Vector{_NKBandFastDual}
    Rd_band25::Vector{_NKBandFastDual}
    Fd_band25::Vector{_NKBandFastDual}
    # Shamanskii preconditioner scale-ratio buffers, cross-stage Bank+85 state & assembly diagnostics
    s_band::Vector{Float64}
    s_cur::Vector{Float64}
    p_scale::Vector{Float64}
    r_scale::Vector{Float64}
    row_mer_saved::Vector{Float64}
    w_reg_saved::Vector{UInt8}
    w_val_saved::Vector{Float64}
    have_saved_band::Bool
    saved_theta_dt::Float64
    saved_theta::Float64
    n_band_assem::Int
    n_band_reuse::Int
end

"""Process-wide count of Cauchy-step fallbacks entered (diagnostic only; read after a run)."""
const NCAUCHY_TOTAL = Threads.Atomic{Int}(0)

function NKWorkspace(neqn::Int, nb::Int; max_gmres::Int = 40)
    n = neqn * nb
    E = ntuple(_ -> zeros(Float64, neqn, neqn, nb), 5)
    return NKWorkspace(
        neqn, nb, n,
        zeros(n), zeros(n), zeros(n),
        E, zeros(nb), PentaSolver(neqn, nb),
        zeros(n, max_gmres + 1), zeros(n, max_gmres),
        zeros(max_gmres + 1, max_gmres),
        zeros(max_gmres), zeros(max_gmres),
        zeros(max_gmres + 1), zeros(n), zeros(max_gmres),
        zeros(n), zeros(n), zeros(n), zeros(n), zeros(n),
        Vector{_NKJvDual}(undef, n), Vector{_NKJvDual}(undef, n),
        Vector{_NKBandDual}(undef, n), Vector{_NKBandDual}(undef, n), Vector{_NKBandDual}(undef, nb),
        Vector{_NKBandFastDual}(undef, n), Vector{_NKBandFastDual}(undef, n), Vector{_NKBandFastDual}(undef, nb),
        ones(n), ones(n), ones(n), ones(n), zeros(n), zeros(UInt8, nb), zeros(nb),
        false, 0.0, 0.0, 0, 0,
    )
end

"""
Exact directional derivative `Jv = (∂R/∂δ)|_{δ=0} · v` via a single ForwardDiff pass.
"""
function jv_ad!(Jv::AbstractVector{Float64}, v::AbstractVector{Float64},
                st::SimState, old::OldStageData, sc::NewtonScales,
                cfg::TitanConfig, bc::BoundarySpec, L::EqLayout,
                dt::Float64, θ::Float64;
                u_grid_prescribed = nothing,
                eos_nuc_pre = nothing,
                lresp_mode::Int = 2,
                nk::Union{Nothing,NKWorkspace} = nothing)
    n = length(v)
    D = Dual{ForwardDiff.Tag{_NKJvTag,Float64},Float64,1}
    δd = (nk !== nothing && length(nk.δd_jv) == n) ? (nk.δd_jv::Vector{D}) : Vector{D}(undef, n)
    @inbounds for i in 1:n
        δd[i] = D(0.0, ForwardDiff.Partials((v[i],)))
    end
    Rd = (nk !== nothing && length(nk.Rd_jv) == n) ? (nk.Rd_jv::Vector{D}) : Vector{D}(undef, n)
    residual!(Rd, δd, st, old, sc, cfg, bc, L, dt, θ; u_grid_prescribed, eos_nuc_pre, lresp_mode)
    @inbounds for i in 1:n
        Jv[i] = partials(Rd[i], 1)
    end
    return Jv
end

const _BAND_ZERO_P = ForwardDiff.Partials{_BAND_CHUNK,Float64}(ntuple(_ -> 0.0, Val(_BAND_CHUNK)))
const _BAND_UNIT_P = ntuple(j -> ForwardDiff.Partials{_BAND_CHUNK,Float64}(ntuple(i -> i == j ? 1.0 : 0.0, Val(_BAND_CHUNK))), Val(_BAND_CHUNK))
const _BAND_FAST_ZERO_P = ForwardDiff.Partials{_BAND_FAST_CHUNK,Float64}(ntuple(_ -> 0.0, Val(_BAND_FAST_CHUNK)))
const _BAND_FAST_UNIT_P = ntuple(j -> ForwardDiff.Partials{_BAND_FAST_CHUNK,Float64}(ntuple(i -> i == j ? 1.0 : 0.0, Val(_BAND_FAST_CHUNK))), Val(_BAND_FAST_CHUNK))

"""
Assemble the block-pentadiagonal preconditioner `E = (Em2, Em1, E00, Ep1, Ep2)`
at `δ = 0` using 5-color ForwardDiff with fixed chunk width `_BAND_CHUNK = 43`
(or `_BAND_FAST_CHUNK = 25` when `precond_only = true` and coupled nuclear isotopes are passive below nuclear burning).
"""
function assemble_band!(nk::NKWorkspace, st::SimState, old::OldStageData, sc::NewtonScales,
                        cfg::TitanConfig, bc::BoundarySpec, L::EqLayout,
                        dt::Float64, θ::Float64;
                        u_grid_prescribed = nothing,
                        eos_nuc_pre = nothing,
                        precond_only::Bool = false)
    neqn, nb, n = nk.neqn, nk.nb, nk.n
    for m in 1:5
        fill!(nk.E[m], 0.0)
    end
    pre_loc = eos_nuc_pre === nothing ? precomp_nuc_eos(st, old, cfg, θ) : eos_nuc_pre
    lresp_mode = (precond_only && cfg.solver.precond_first_order_lresp) ? 1 : 0

    ltdc = cfg.convection.enabled && L.iw > 0
    fill!(nk.Fjmax, 0.0)
    recorded_R0 = false

    use_fast25 = precond_only &&
                 cfg.solver.precond_schur_nuc &&
                 cfg.microphysics.kinetics == :primordial_coupled &&
                 L.ny > 0 &&
                 (neqn - L.ny) <= (_BAND_FAST_CHUNK - 1) &&
                 max(maximum(st.T), maximum(old.T)) < 9.5e4

    if use_fast25
        mc = neqn - L.ny
        core_eqs = Vector{Int}(undef, mc)
        ic = 0
        @inbounds for eq in 1:neqn
            if !(L.iy0 < eq <= L.iy0 + L.ny)
                ic += 1
                core_eqs[ic] = eq
            end
        end
        D25 = _NKBandFastDual
        δd25 = nk.δd_band25
        Rd25 = nk.Rd_band25
        Fd25 = nk.Fd_band25
        zero_p25 = _BAND_FAST_ZERO_P
        unit_p25 = _BAND_FAST_UNIT_P
        p_lane = _BAND_FAST_CHUNK

        for color in 1:5
            @inbounds for i in 1:n
                δd25[i] = D25(0.0, zero_p25)
            end
            @inbounds for cb in color:5:nb
                off = (cb - 1) * neqn
                for jc in 1:mc
                    δd25[off + core_eqs[jc]] = D25(0.0, unit_p25[jc])
                end
                for iy in 1:L.ny
                    δd25[off + L.iy0 + iy] = D25(0.0, unit_p25[p_lane])
                end
            end
            residual!(Rd25, δd25, st, old, sc, cfg, bc, L, dt, θ;
                      u_grid_prescribed, freeze_nonlocal = true, lresp_mode,
                      eos_nuc_pre = pre_loc, tdc_F_out = Fd25)
            if ltdc
                @inbounds for cb in color:5:nb, o in -2:2
                    kb = cb - o
                    (1 <= kb <= nb) || continue
                    p = partials(Fd25[kb])
                    mx = nk.Fjmax[kb]
                    for jc in 1:mc
                        a = abs(p[jc]); a > mx && (mx = a)
                    end
                    a_p = abs(p[p_lane]); a_p > mx && (mx = a_p)
                    nk.Fjmax[kb] = mx
                end
            end
            if !recorded_R0
                @inbounds for i in 1:n
                    nk.R0[i] = value(Rd25[i])
                end
                recorded_R0 = true
            end
            @inbounds for cb in color:5:nb
                for o in -2:2
                    kb = cb - o
                    (1 <= kb <= nb) || continue
                    M = nk.E[o + 3]
                    roff = (kb - 1) * neqn
                    for i in 1:neqn
                        p = partials(Rd25[roff + i])
                        for jc in 1:mc
                            M[i, core_eqs[jc], kb] = p[jc]
                        end
                    end
                    for iy in (L.iy0 + 1):(L.iy0 + L.ny)
                        M[iy, iy, kb] = partials(Rd25[roff + iy])[p_lane]
                    end
                end
            end
        end
        return nk.R0
    end

    C = _BAND_CHUNK
    D = _NKBandDual
    δd = nk.δd_band
    Rd = nk.Rd_band
    Fd = nk.Fd_band
    zero_p = _BAND_ZERO_P
    unit_p = _BAND_UNIT_P

    # The FB row phi(w, F) of node j: its own partials are those of the CURRENT generalized-Jacobian element (on the
    # active branch w = 0 < F that is (1, 0): the F-dependence is invisible).  The partials of the TDC operator F_j
    # itself are recorded too, for the branch-independent row scale of the line-search merit (newton_solve!).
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
                      u_grid_prescribed, freeze_nonlocal = true, lresp_mode,
                      eos_nuc_pre = pre_loc, tdc_F_out = Fd)
            if ltdc
                @inbounds for cb in color:5:nb, o in -2:2
                    kb = cb - o
                    (1 <= kb <= nb) || continue
                    p = partials(Fd[kb])
                    mx = nk.Fjmax[kb]
                    for jj in 1:nch
                        a = abs(p[jj]); a > mx && (mx = a)
                    end
                    nk.Fjmax[kb] = mx
                end
            end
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
Right-preconditioned GMRES solving `J δ = -R0` in the Newton merit norm.

`ω` are the row factors of the merit norm of `newton_solve!`: `‖R‖_ω = ‖ω ∘ R‖₂` with `ω_i = w_row[i] / row_mer[i]`
(the trace/Wien-tail weights and the row scales of the line-search merit and of `trueres`, frozen for the Newton
iteration).  GMRES builds its Krylov basis orthonormal in the `ω`-inner product and tests `relres ≤ gmres_tol` on
`‖ω ∘ (R0 + J δ)‖ / ‖ω ∘ R0‖`, so the inexact-Newton condition `‖J δ + R0‖ ≤ η ‖R0‖` holds in the norm in which the line
search measures the step.  The Krylov space `K(J P, R0)` of the right-preconditioned operator is independent of `ω`
(the basis vectors live in the unscaled residual space, so a row with `ω_i = 0` needs no division); only the
minimized norm is `ω`.  `P = J_b⁻¹` is the band solve of the Ruiz-equilibrated `PentaSolver`; the Ruiz scales act
only inside that factorisation.
"""
function gmres_solve!(δ::Vector{Float64}, nk::NKWorkspace,
                      st::SimState, old::OldStageData, sc::NewtonScales,
                      cfg::TitanConfig, bc::BoundarySpec, L::EqLayout,
                      dt::Float64, θ::Float64, ω::Vector{Float64};
                      row_mer::Union{Nothing,Vector{Float64}} = nothing,
                      precond_scale::Union{Nothing,Vector{Float64}} = nothing,
                      row_precond_scale::Union{Nothing,Vector{Float64}} = nothing,
                      rtol_override::Float64 = -1.0,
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
    @inbounds for i in 1:n
        V[i, 1] = -nk.R0[i]
    end
    β = sqrt(dotω(view(V, :, 1), view(V, :, 1)))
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
        # Right precondition: z_k = D_s J_b^{-1} D_r v_k (with D_s = s_band ./ s_cur, D_r = cross-stage row ratio)
        if row_precond_scale === nothing
            solve!(view(Z, :, k), nk.penta, view(V, :, k))
        else
            @inbounds @simd for i in 1:n
                w[i] = row_precond_scale[i] * V[i, k]
            end
            solve!(view(Z, :, k), nk.penta, w)
        end
        if precond_scale !== nothing
            @inbounds @simd for i in 1:n
                Z[i, k] *= precond_scale[i]
            end
        end
        if !all(isfinite, view(Z, :, k))
            fill!(δ, 0.0)
            return (ok = false, iters = k, relres = Inf)
        end

        # Exact matrix-vector product w = J * z_k
        jv_ad!(w, view(Z, :, k), st, old, sc, cfg, bc, L, dt, θ; u_grid_prescribed, eos_nuc_pre, nk)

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

function _measure_step_dmax(st::SimState, δ::Vector{Float64}, w_row::Vector{Float64},
                            L::EqLayout, trace_x_weight::Float64, α::Float64 = 1.0)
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
                dE_rel = abs(posmap(α * δ[idx]) - 1.0)
                dmax = max(dmax, w_row[idx] * dE_rel)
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
                    dmax = max(dmax, w_x * abs(dxs))
                end
            end
            if L.ny > 0
                for i in 1:L.ny
                    dYi = α * δ[off + L.iy0 + i]
                    Yi  = st.Y_nuc[i, j]
                    w_y = Yi / max(Yi, trace_x_weight)
                    dmax = max(dmax, w_y * abs(dYi))
                end
            end
        end
        for g in 1:L.ng
            idx = off + L.iF0 + 2 * g
            dmax = max(dmax, w_row[idx] * α * abs(δ[idx]))
        end
        if L.iw > 0
            dmax = max(dmax, α * abs(δ[off + L.iw]))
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
function _pack_scale_vec!(out::Vector{Float64}, sc::NewtonScales, L::EqLayout, nb::Int)
    fill!(out, 1.0)
    @inbounds for j in 1:nb
        off = (j - 1) * L.neqn
        out[off + L.ir] = sc.s_r[j]
        out[off + L.im] = sc.s_m[j]
        out[off + L.iu] = sc.s_u[j]
        for g in 1:L.ng
            out[off + L.iF0 + 2 * g] = sc.s_F[g, j]
        end
        if L.iw > 0
            out[off + L.iw] = sc.s_w[j]
        end
    end
    return out
end

function _trial_merit!(st_try::SimState, st::SimState, nk::NKWorkspace, δ_zero::Vector{Float64},
                       sc_it::NewtonScales, old::OldStageData, cfg::TitanConfig, bc::BoundarySpec,
                       L::EqLayout, dt::Float64, θ::Float64, α::Float64, underflow_guard::Float64,
                       u_grid_prescribed, tpre_it, row_mer::Vector{Float64}, w_row::Vector{Float64})
    copyto!(st_try, st)
    apply_update!(st_try, nk.δ, sc_it, L; α = α, underflow_guard = underflow_guard)
    @inbounds for k in 1:st.nz
        (st_try.r[k + 1] > st_try.r[k] && isfinite(st_try.rho[k]) && isfinite(st_try.T[k])) || return Inf
        for g in 1:L.ng
            (st_try.E[g, k] > 0.0 && isfinite(st_try.E[g, k])) || return Inf
        end
        for s in 1:L.ns
            (st_try.x_chem[s, k] > 0.0 && isfinite(st_try.x_chem[s, k])) || return Inf
        end
        for i in 1:L.ny
            (st_try.Y_nuc[i, k] > 0.0 && isfinite(st_try.Y_nuc[i, k])) || return Inf
        end
    end
    try
        residual!(nk.R_try, δ_zero, st_try, old, sc_it, cfg, bc, L, dt, θ;
                  u_grid_prescribed, eos_nuc_pre = tpre_it)
    catch e
        e isa EOSConvergenceError && return Inf
        rethrow()
    end
    all(isfinite, nk.R_try) || return Inf
    m = 0.0
    n = nk.n
    @inbounds for i in 1:n
        s = row_mer[i]
        r_sc = w_row[i] * (s > 0.0 ? nk.R_try[i] / s : nk.R_try[i])
        m += r_sc * r_sc
    end
    return sqrt(m)
end

@inline _w_reg(wj::Float64, swj::Float64)::UInt8 =
    wj <= 0.0 ? UInt8(0) : (wj < swj ? UInt8(1) : UInt8(2))

function _fill_cross_stage_scales!(r_scale::Vector{Float64}, row_mer::Vector{Float64},
                                   row_mer_saved::Vector{Float64}, w_reg_saved::Vector{UInt8},
                                   L::EqLayout, nb::Int, θ_ratio::Float64)
    inv_ratio = 1.0 / θ_ratio
    nz = nb - 1
    @inbounds for j in 1:nb
        off = (j - 1) * L.neqn
        for eq in 1:L.neqn
            r_scale[off + eq] = 1.0
            row_mer[off + eq] = row_mer_saved[off + eq]
        end
        if j >= 2
            r_scale[off + L.ir] = inv_ratio; row_mer[off + L.ir] *= θ_ratio
            r_scale[off + L.iu] = inv_ratio; row_mer[off + L.iu] *= θ_ratio
        end
        if j <= nz
            r_scale[off + L.it] = inv_ratio; row_mer[off + L.it] *= θ_ratio
            for g in 1:L.ng
                ie = off + L.iE0 + 2 * g - 1
                r_scale[ie] = inv_ratio; row_mer[ie] *= θ_ratio
            end
            for s in 1:L.ns
                ix = off + L.ix0 + s
                r_scale[ix] = inv_ratio; row_mer[ix] *= θ_ratio
            end
            for i in 1:L.ny
                iy = off + L.iy0 + i
                r_scale[iy] = inv_ratio; row_mer[iy] *= θ_ratio
            end
        end
        if 2 <= j <= nz
            for g in 1:L.ng
                iF = off + L.iF0 + 2 * g
                r_scale[iF] = inv_ratio; row_mer[iF] *= θ_ratio
            end
            if L.iw > 0 && w_reg_saved[j] > UInt8(0)
                iw = off + L.iw
                r_scale[iw] = inv_ratio; row_mer[iw] *= θ_ratio
            end
        end
    end
    return nothing
end

function newton_solve!(st::SimState, old::OldStageData, nk::NKWorkspace,
                             cfg::TitanConfig, bc::BoundarySpec, L::EqLayout,
                             dt::Float64, θ::Float64;
                             u_grid_prescribed = nothing,
                             trace_x_weight::Float64 = 1e-8,
                             underflow_guard::Float64 = 1e-250,
                             allow_cross_stage_reuse::Bool = false)
    tol    = cfg.solver.newton_tol
    maxit  = cfg.solver.newton_max_iter
    n      = nk.n
    δ_zero = zeros(Float64, n)
    st_try = copy(st)

    dmax    = Inf
    trueres = Inf
    ncauchy = 0
    nk.n_band_assem = 0
    nk.n_band_reuse = 0
    warm_pre::Any = nothing
    trial_pre_cur::Union{Nothing,LRespCache} = let p0 = precomp_nuc_eos(st, old, cfg, θ)
        p0 isa LRespCache ? p0 : nothing
    end
    use_lcache = trial_pre_cur !== nothing

    have_band        = false
    cross_stage_band = false
    reuse_cnt        = 0
    force_reassemble = true
    prev_alpha       = 0.0
    prev_dmax        = Inf
    prev_merit_ratio = 1.0
    prev_gmres_iters = 999
    row_jmax         = zeros(Float64, n)
    row_mer          = zeros(Float64, n)
    w_reg_prev       = (L.iw > 0 && cfg.convection.enabled) ? zeros(UInt8, st.nz + 1) : UInt8[]
    w_val_prev       = (L.iw > 0 && cfg.convection.enabled) ? zeros(Float64, st.nz + 1) : Float64[]
    has_heavy_eos    = (cfg.microphysics.eos != :ideal) || (L.ns > 0) || (L.ny > 0)

    # Bank et al. (1985) TR-BDF2 Stage-1 -> Stage-2 band reuse (`θ₁ γ dt == θ₂ C₂ dt`)
    if allow_cross_stage_reuse && cfg.solver.use_krylov && has_heavy_eos &&
       cfg.solver.precond_reuse_max > 0 && nk.have_saved_band && nk.saved_theta > 0.0 &&
       isapprox(nk.saved_theta_dt, θ * dt; rtol = 1.0e-6)
        _fill_cross_stage_scales!(nk.r_scale, row_mer, nk.row_mer_saved, nk.w_reg_saved,
                                  L, nk.nb, θ / nk.saved_theta)
        if L.iw > 0 && cfg.convection.enabled
            copyto!(w_reg_prev, nk.w_reg_saved)
            copyto!(w_val_prev, nk.w_val_saved)
        end
        have_band        = true
        cross_stage_band = true
        force_reassemble = false
        prev_alpha       = 1.0
        prev_dmax        = 0.0
        prev_merit_ratio = 0.0
        prev_gmres_iters = 1
    end

    for it in 1:maxit
        sc_it = compute_scales(st, cfg)
        eos_nuc_pre = (use_lcache && warm_pre !== nothing) ? warm_pre : precomp_nuc_eos(st, old, cfg, θ)
        tpre_it = trial_pre_cur
        w_row = _row_weights(st, L, trace_x_weight)   # frozen across trueres, dmax, merit0 and merit1

        fb_switched = false
        if have_band && L.iw > 0 && cfg.convection.enabled
            @inbounds for j in 2:st.nz
                if _w_reg(st.w[j], sc_it.s_w[j]) != w_reg_prev[j]
                    fb_switched = true
                    break
                end
            end
        end

        try_reuse = cfg.solver.use_krylov &&
                    has_heavy_eos &&
                    cfg.solver.precond_reuse_max > 0 &&
                    have_band &&
                    !force_reassemble &&
                    !fb_switched &&
                    reuse_cnt < cfg.solver.precond_reuse_max &&
                    prev_alpha == 1.0 &&
                    prev_dmax <= 0.15 &&
                    prev_merit_ratio <= 0.30 &&
                    prev_gmres_iters <= 6

        accepted   = false
        did_cauchy = false
        dmax_acc   = Inf
        α_acc      = 0.0
        merit0     = 0.0
        merit1_acc = Inf
        gmres_it   = 1

        for attempt in 1:2
            used_reuse = (attempt == 1) && try_reuse
            p_scale::Union{Nothing,Vector{Float64}} = nothing
            r_scale::Union{Nothing,Vector{Float64}} = nothing
            if !used_reuse
                assemble_band!(nk, st, old, sc_it, cfg, bc, L, dt, θ;
                               u_grid_prescribed, eos_nuc_pre, precond_only = cfg.solver.use_krylov)
                nk.n_band_assem += 1
                if !all(isfinite, nk.R0)
                    nk.have_saved_band = false
                    return (converged = false, niters = it, dmax = Inf, trueres = Inf, ncauchy = ncauchy)
                end

                ok_lu = factorize!(nk.penta, nk.E)
                if !ok_lu
                    nk.have_saved_band = false
                    return (converged = false, niters = it, dmax = Inf, trueres = Inf, ncauchy = ncauchy)
                end

                # Row Jacobian max-norm max_c |J_b[r, c]| (column-major SIMD sweep)
                fill!(row_jmax, 0.0)
                @inbounds for o in -2:2
                    M = nk.E[o + 3]
                    kb_lo = max(1, 1 - o)
                    kb_hi = min(nk.nb, nk.nb - o)
                    for kb in kb_lo:kb_hi
                        r0 = (kb - 1) * nk.neqn
                        for j in 1:nk.neqn
                            @simd for i in 1:nk.neqn
                                a = abs(M[i, j, kb])
                                row_jmax[r0 + i] = ifelse(a > row_jmax[r0 + i], a, row_jmax[r0 + i])
                            end
                        end
                    end
                end

                copyto!(row_mer, row_jmax)
                if L.iw > 0 && cfg.convection.enabled
                    @inbounds for j in 2:st.nz
                        idx = (j - 1) * L.neqn + L.iw
                        row_mer[idx] = max(row_jmax[idx], nk.Fjmax[j])
                        w_reg_prev[j] = _w_reg(st.w[j], sc_it.s_w[j])
                        w_val_prev[j] = st.w[j]
                    end
                end
                _pack_scale_vec!(nk.s_band, sc_it, L, nk.nb)
                copyto!(nk.row_mer_saved, row_mer)
                if L.iw > 0 && cfg.convection.enabled
                    copyto!(nk.w_reg_saved, w_reg_prev)
                    copyto!(nk.w_val_saved, w_val_prev)
                end
                nk.have_saved_band = true
                nk.saved_theta_dt  = θ * dt
                nk.saved_theta     = θ
                have_band        = true
                cross_stage_band = false
                reuse_cnt        = 0
            else
                if it == 1
                    try
                        residual!(nk.R0, δ_zero, st, old, sc_it, cfg, bc, L, dt, θ;
                                  u_grid_prescribed, eos_nuc_pre)
                    catch e
                        if e isa EOSConvergenceError
                            continue
                        end
                        rethrow()
                    end
                    all(isfinite, nk.R0) || continue
                else
                    # `nk.R_try` from the accepted step at the end of `it - 1` is already the exact R(st, δ = 0)
                    copyto!(nk.R0, nk.R_try)
                end
                _pack_scale_vec!(nk.s_cur, sc_it, L, nk.nb)
                @inbounds @simd for i in 1:n
                    nk.p_scale[i] = nk.s_band[i] / nk.s_cur[i]
                end
                p_scale = nk.p_scale
                if cross_stage_band
                    r_scale = nk.r_scale
                end
            end

            trueres = 0.0
            @inbounds for idx in 1:n
                s = row_mer[idx]
                v = (s > 0.0 ? abs(nk.R0[idx]) / s : abs(nk.R0[idx])) * w_row[idx]
                v > trueres && (trueres = v)
            end

            ω_mer = nk.ωm
            @inbounds for i in 1:n
                s = row_mer[i]
                ω_mer[i] = w_row[i] / (s > 0.0 ? s : 1.0)
            end

            # Linear solve for Newton step δ
            if cfg.solver.use_krylov
                rtol_gm = if used_reuse
                    rt_cap = (it == 1 && cross_stage_band) ? min(cfg.solver.gmres_tol, 1.0e-4) : min(cfg.solver.gmres_tol, 1.0e-6)
                    clamp(min(rt_cap, 0.01 * tol / max(trueres, 1.0e-30)), 1.0e-10, cfg.solver.gmres_tol)
                elseif trueres <= tol
                    min(cfg.solver.gmres_tol, tol)
                elseif trueres < 1.0e-2
                    min(cfg.solver.gmres_tol, clamp(0.1 * tol / max(trueres, 1.0e-30), 1.0e-4, cfg.solver.gmres_tol))
                else
                    cfg.solver.gmres_tol
                end
                gres = gmres_solve!(nk.δ, nk, st, old, sc_it, cfg, bc, L, dt, θ, ω_mer;
                                    row_mer, precond_scale = p_scale, row_precond_scale = r_scale,
                                    rtol_override = rtol_gm,
                                    u_grid_prescribed, eos_nuc_pre)
                if !gres.ok
                    used_reuse && continue
                    return (converged = false, niters = it, dmax = Inf, trueres = trueres, ncauchy = ncauchy)
                end
                if used_reuse && (gres.relres > rtol_gm || (cross_stage_band && gres.iters > 10))
                    continue
                end
                gmres_it = gres.iters
            else
                @inbounds for i in 1:n
                    nk.w[i] = -nk.R0[i]
                end
                solve!(nk.δ, nk.penta, nk.w)
                if !all(isfinite, nk.δ)
                    return (converged = false, niters = it, dmax = Inf, trueres = trueres, ncauchy = ncauchy)
                end
                gmres_it = 1
            end

            dmax, dmax_exp = _measure_step_dmax(st, nk.δ, w_row, L, trace_x_weight, 1.0)
            if !isfinite(dmax) || !isfinite(dmax_exp)
                used_reuse && continue
                return (converged = false, niters = it, dmax = Inf, trueres = trueres, ncauchy = ncauchy)
            end

            merit0 = 0.0
            @inbounds for i in 1:n
                s = row_mer[i]
                r_sc = w_row[i] * (s > 0.0 ? nk.R0[i] / s : nk.R0[i])
                merit0 += r_sc * r_sc
            end
            merit0 = sqrt(merit0)

            # (1) Newton direction, Armijo backtracking (12 trials on fresh band; strict α = 1 contraction on reused band).
            α = min(1.0, 4.0 / max(dmax_exp, 4.0))
            if used_reuse && α < 1.0
                continue
            end
            n_ls = used_reuse ? 1 : 12
            for _ in 1:n_ls
                ls_thr = used_reuse ? (0.5 * merit0) : ((1.0 - 1e-4 * α) * merit0)
                merit1 = _trial_merit!(st_try, st, nk, δ_zero, sc_it, old, cfg, bc, L, dt, θ,
                                       α, underflow_guard, u_grid_prescribed, tpre_it, row_mer, w_row)
                if isfinite(merit1) && (merit1 <= ls_thr || merit1 <= 1e-12 * max(1.0, merit0) || dmax <= tol)
                    dmax_acc, _ = _measure_step_dmax(st, nk.δ, w_row, L, trace_x_weight, α)
                    copyto!(st, st_try)
                    accepted = true
                    α_acc = α
                    merit1_acc = merit1
                    if used_reuse
                        reuse_cnt += 1
                        nk.n_band_reuse += 1
                    end
                    break
                end
                α *= 0.5
            end
            if accepted
                break
            end
            # If Armijo rejected a reused-band step, immediately retry iteration `it` with a fresh band!
            if used_reuse
                continue
            end

            # (2) Newton backtracking exhausted on a fresh band: Cauchy steepest-descent fallback
            Threads.atomic_add!(NCAUCHY_TOTAL, 1)
            ncauchy += 1
            did_cauchy = true
            ωr = nk.ωr; fill!(ωr, 0.0)
            @inbounds for i in 1:n
                ωr[i] = ω_mer[i] * nk.R0[i]
            end
            gdir = nk.gdir; fill!(gdir, 0.0)
            @inbounds for kb in 1:nk.nb, o in -2:2
                cb = kb + o
                (1 <= cb <= nk.nb) || continue
                M = nk.E[o + 3]
                r0 = (kb - 1) * nk.neqn
                c0 = (cb - 1) * nk.neqn
                for i in 1:nk.neqn
                    r_sc = ωr[r0 + i]
                    r_sc == 0.0 && continue
                    ωi = ω_mer[r0 + i]
                    for j in 1:nk.neqn
                        gdir[c0 + j] -= (ωi * M[i, j, kb]) * r_sc
                    end
                end
            end
            Jg = nk.Jg; fill!(Jg, 0.0)
            jv_ad!(Jg, gdir, st, old, sc_it, cfg, bc, L, dt, θ; u_grid_prescribed, eos_nuc_pre, nk)
            slope = 0.0
            curv = 0.0
            @inbounds for i in 1:n
                jg_sc = ω_mer[i] * Jg[i]
                slope += ωr[i] * jg_sc
                curv  += jg_sc * jg_sc
            end
            if slope < 0.0 && curv > 0.0 && isfinite(slope) && isfinite(curv)
                tc = -slope / curv
                @. nk.δ = tc * gdir
                dmax, _ = _measure_step_dmax(st, nk.δ, w_row, L, trace_x_weight, 1.0)
                α = 1.0
                Psi0 = 0.5 * merit0^2
                for _ in 1:12
                    merit1 = _trial_merit!(st_try, st, nk, δ_zero, sc_it, old, cfg, bc, L, dt, θ,
                                           α, underflow_guard, u_grid_prescribed, tpre_it, row_mer, w_row)
                    if isfinite(merit1) && 0.5 * merit1^2 <= Psi0 + 1e-4 * α * tc * slope
                        dmax_acc, _ = _measure_step_dmax(st, nk.δ, w_row, L, trace_x_weight, α)
                        copyto!(st, st_try)
                        accepted = true
                        α_acc = α
                        merit1_acc = merit1
                        break
                    end
                    α *= 0.5
                end
            end
            break
        end

        if !accepted
            return (converged = false, niters = it, dmax = dmax, trueres = trueres, ncauchy = ncauchy)
        end
        if use_lcache
            warm_pre, trial_pre_cur = trial_pre_cur, (eos_nuc_pre::LRespCache)
        end

        prev_alpha       = α_acc
        prev_dmax        = dmax_acc
        prev_merit_ratio = merit1_acc / max(merit0, 1.0e-300)
        prev_gmres_iters = gmres_it
        force_reassemble = did_cauchy

        # `nk.R_try` already holds the exact residual at the accepted `st` (`δ = 0`, independent of `sc`)
        if dmax_acc <= tol
            w_fin = _row_weights(st, L, trace_x_weight)
            tr_f = 0.0
            @inbounds for idx in 1:n
                s = row_mer[idx]
                v = (s > 0.0 ? abs(nk.R_try[idx]) / s : abs(nk.R_try[idx])) * w_fin[idx]
                v > tr_f && (tr_f = v)
            end
            if tr_f <= max(10.0 * tol, 1e-8)
                return (converged = true, niters = it, dmax = dmax_acc, trueres = tr_f, ncauchy = ncauchy)
            end
            force_reassemble = true
        end
    end
    return (converged = false, niters = maxit, dmax = dmax, trueres = trueres, ncauchy = ncauchy)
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
                 fixed_dofs::AbstractVector{Int} = Int[],
                 u_grid_prescribed = nothing)
    L = EqLayout(cfg)
    nb = st.nz + 1
    n = L.neqn * nb
    sc = compute_scales(st, cfg)

    # Deterministic smooth non-zero probe direction v
    v = [0.7 * sin(1.3 * i + 0.5) + 0.3 * cos(0.7 * i) for i in 1:n]
    # Dirichlet unknowns (e.g. u_1 at a regular centre) are not perturbed: the probe direction has no component on them
    v[fixed_dofs] .= 0.0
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
            two_dec_err = two_dec_err, plateau_ok = plateau_ok, row_err = best_row_err)
end

export NKWorkspace, jv_ad!, assemble_band!, gmres_solve!, newton_solve!, nkcheck

end # module NewtonKrylov
