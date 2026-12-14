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
using ..NucNet: NS as NNUC_NS, I_P, I_D, I_HE3, I_HE4
using ..PrimordialNet: I_HP, I_H2, I_HEP, I_HEPP, I_DP, I_HD, unpack_species_softmax
using ..LinearResponse: LRespCache
using ..Residuals: BoundarySpec, EqLayout, NewtonScales, OldStageData,
                   SIMPLEX_COMP_MIN, _clamp_simplex_pair,
                   compute_scales, posmap, apply_update!, precomp_nuc_eos, residual!,
                   polish_ynuc_at_trial!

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
    ωg::Vector{Float64}      # Jacobian-row-max (`1/row_jmax`) GMRES row factors (prevents Fjmax/s_w dilution on TDC w=0 rows)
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
    row_jmax_saved::Vector{Float64}
    w_reg_saved::Vector{UInt8}
    w_val_saved::Vector{Float64}
    rad_therm_saved::Vector{Bool}
    floor_mask::Vector{Bool}
    floor_mask_saved::Vector{Bool}
    have_saved_band::Bool
    saved_theta_dt::Float64
    saved_theta::Float64
    n_band_assem::Int
    n_band_reuse::Int
    used_cross_stage_step::Bool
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
        zeros(n), zeros(n), zeros(n), zeros(n), zeros(n), zeros(n),
        Vector{_NKJvDual}(undef, n), Vector{_NKJvDual}(undef, n),
        Vector{_NKBandDual}(undef, n), Vector{_NKBandDual}(undef, n), Vector{_NKBandDual}(undef, nb),
        Vector{_NKBandFastDual}(undef, n), Vector{_NKBandFastDual}(undef, n), Vector{_NKBandFastDual}(undef, nb),
        ones(n), ones(n), ones(n), ones(n), zeros(n), zeros(n), zeros(UInt8, nb), zeros(nb),
        Vector{Bool}(falses(max(nb - 1, 0))),
        falses(n), falses(n),
        false, 0.0, 0.0, 0, 0, false,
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
                 L.ny <= _BAND_FAST_CHUNK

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
        @inline function is_hot_nuc(cb::Int)
            cb <= st.nz || return false
            max(st.T[cb], old.T[cb]) >= 5.0e5 && return true
            if st.nnuc >= 4 && size(old.Y_nuc, 1) >= 4
                Xp = cfg.microphysics.x_primordial
                Yp = cfg.microphysics.y_primordial
                X_s = st.Y_nuc[1, cb] + 2.0 * st.Y_nuc[2, cb]
                Y_s = 3.0 * st.Y_nuc[3, cb] + 4.0 * st.Y_nuc[4, cb]
                X_o = old.Y_nuc[1, cb] + 2.0 * old.Y_nuc[2, cb]
                Y_o = 3.0 * old.Y_nuc[3, cb] + 4.0 * old.Y_nuc[4, cb]
                (abs(X_s - Xp) > 1.0e-3 || abs(Y_s - Yp) > 1.0e-3 ||
                 abs(X_o - Xp) > 1.0e-3 || abs(Y_o - Yp) > 1.0e-3) && return true
            end
            return false
        end
        any_hot_nuc = false
        @inbounds for k in 1:st.nz
            if is_hot_nuc(k)
                any_hot_nuc = true
                break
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
                if !is_hot_nuc(cb)
                    for iy in 1:L.ny
                        δd25[off + L.iy0 + iy] = D25(0.0, unit_p25[p_lane])
                    end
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
                    if !is_hot_nuc(cb)
                        a_p = abs(p[p_lane]); a_p > mx && (mx = a_p)
                    end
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
                hot_cb = is_hot_nuc(cb)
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
                    if !hot_cb
                        for iy in (L.iy0 + 1):(L.iy0 + L.ny)
                            M[iy, iy, kb] = partials(Rd25[roff + iy])[p_lane]
                        end
                    end
                end
            end
        end

        if any_hot_nuc
            for color in 1:5
                has_hot_color = false
                @inbounds for cb in color:5:st.nz
                    if is_hot_nuc(cb)
                        has_hot_color = true
                        break
                    end
                end
                has_hot_color || continue
                @inbounds for i in 1:n
                    δd25[i] = D25(0.0, zero_p25)
                end
                @inbounds for cb in color:5:st.nz
                    is_hot_nuc(cb) || continue
                    off = (cb - 1) * neqn
                    for iy in 1:L.ny
                        δd25[off + L.iy0 + iy] = D25(0.0, unit_p25[iy])
                    end
                end
                residual!(Rd25, δd25, st, old, sc, cfg, bc, L, dt, θ;
                          u_grid_prescribed, freeze_nonlocal = true, lresp_mode,
                          eos_nuc_pre = pre_loc, tdc_F_out = Fd25)
                if ltdc
                    @inbounds for cb in color:5:st.nz
                        is_hot_nuc(cb) || continue
                        for o in -2:2
                            kb = cb - o
                            (1 <= kb <= nb) || continue
                            p = partials(Fd25[kb])
                            mx = nk.Fjmax[kb]
                            for iy in 1:L.ny
                                a = abs(p[iy]); a > mx && (mx = a)
                            end
                            nk.Fjmax[kb] = mx
                        end
                    end
                end
                @inbounds for cb in color:5:st.nz
                    is_hot_nuc(cb) || continue
                    for o in -2:2
                        kb = cb - o
                        (1 <= kb <= nb) || continue
                        M = nk.E[o + 3]
                        roff = (kb - 1) * neqn
                        for i in 1:neqn
                            p = partials(Rd25[roff + i])
                            for iy in 1:L.ny
                                M[i, L.iy0 + iy, kb] = p[iy]
                            end
                        end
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
        if has_fmask
            @inbounds for i in 1:n
                fmask[i] && (Z[i, k] = 0.0)
            end
        end
        if row_mer !== nothing
            res_flr = 0.05 * rtol * β
            @inbounds for i in 1:n
                zik = Z[i, k]
                if (!isfinite(zik) || abs(zik) > 1.0e100) &&
                   (ω[i] * max(row_mer[i], 1.0e-300) <= 1.0e-50) &&
                   (ω[i] * abs(nk.R0[i]) <= res_flr)
                    Z[i, k] = 0.0
                end
            end
        end
        if !all(isfinite, view(Z, :, k))
            fill!(δ, 0.0)
            return (ok = false, iters = k, relres = Inf)
        end

        # Exact matrix-vector product w = J * z_k (lresp_mode = 3 skips nested-Dual dJ in strictly inactive w=0, F_tdc>0 zones)
        jv_ad!(w, view(Z, :, k), st, old, sc, cfg, bc, L, dt, θ;
               u_grid_prescribed, eos_nuc_pre, lresp_mode = 3, nk)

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
                            sc::Union{Nothing,NewtonScales} = nothing;
                            θdt::Float64 = 0.0)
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
                δx_t = ntuple(s -> (s <= L.ns ? α * δ[off + L.ix0 + s] : 0.0), Val(6))
                sp_new = unpack_species_softmax(view(st.x_chem, :, j), δx_t, inc_D)
                x_new_t = (sp_new.xHp, sp_new.xH2, sp_new.xHep, sp_new.xHepp, sp_new.xDp, sp_new.xHD)
                for s in 1:L.ns
                    x0_s = st.x_chem[s, j]
                    w_el = s <= 2 ? w_H : (s <= 4 ? w_He : (s == 5 ? w_D : w_HD))
                    dx_w = w_el * abs(x_new_t[s] - x0_s) / max(x0_s, trace_x_weight, 1.0e-300)
                    dj       = max(dj, dx_w)
                    dmax_exp = max(dmax_exp, log1p(dx_w))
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
                s_pair = isodd(s) ? (s + 1) : (s - 1)
                xc = (s_pair <= L.ns && xs >= st.x_chem[s_pair, j]) ?
                     max(1.0 - xs - st.x_chem[s_pair, j], 0.0) : max(1.0 - xs, 0.0)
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

function _trial_merit!(st_try::SimState, st::SimState, nk::NKWorkspace, δ_zero::Vector{Float64},
                       sc_it::NewtonScales, old::OldStageData, cfg::TitanConfig, bc::BoundarySpec,
                       L::EqLayout, dt::Float64, θ::Float64, α::Float64, underflow_guard::Float64,
                       u_grid_prescribed, tpre_it, row_mer::Vector{Float64}, w_row::Vector{Float64})
    copyto!(st_try, st)
    apply_update!(st_try, nk.δ, sc_it, L; α = α, underflow_guard = underflow_guard)
    if L.iw > 0 && cfg.convection.enabled
        @inbounds for j in 1:(st.nz + 1)
            w_min = st.w[j] > 0.0 ? 0.0 : -1.0e-11 * sc_it.s_w[j]
            st_try.w[j] < w_min && (st_try.w[j] = w_min)
        end
    end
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
                                   row_mer_saved::Vector{Float64}, row_jmax::Vector{Float64},
                                   row_jmax_saved::Vector{Float64}, w_reg_saved::Vector{UInt8},
                                   cfg::TitanConfig, bc::BoundarySpec,
                                   L::EqLayout, nb::Int, θ_ratio::Float64)
    inv_ratio = 1.0 / θ_ratio
    nz = nb - 1
    hs = cfg.hydro.hydrostatic
    mov_mesh = cfg.mesh.mode in (:lagrangian, :prescribed)
    free_out = bc.outer_kind in (:free, :constant_p)
    fix_r_out = bc.outer_kind in (:wall, :inflow)
    @inbounds for j in 1:nb
        off = (j - 1) * L.neqn
        for eq in 1:L.neqn
            r_scale[off + eq]  = 1.0
            row_mer[off + eq]  = row_mer_saved[off + eq]
            row_jmax[off + eq] = row_jmax_saved[off + eq]
        end
        if j >= 2
            scale_ir = j <= nz ? (hs || mov_mesh) : ((hs && free_out) || (!hs && !fix_r_out && mov_mesh))
            if scale_ir
                r_scale[off + L.ir] = inv_ratio; row_mer[off + L.ir] *= θ_ratio; row_jmax[off + L.ir] *= θ_ratio
            end
            scale_iu = j <= nz || free_out
            if scale_iu
                r_scale[off + L.iu] = inv_ratio; row_mer[off + L.iu] *= θ_ratio; row_jmax[off + L.iu] *= θ_ratio
            end
        end
        if j <= nz
            r_scale[off + L.id] = inv_ratio; row_mer[off + L.id] *= θ_ratio; row_jmax[off + L.id] *= θ_ratio
            r_scale[off + L.it] = inv_ratio; row_mer[off + L.it] *= θ_ratio; row_jmax[off + L.it] *= θ_ratio
            for g in 1:L.ng
                ie = off + L.iE0 + 2 * g - 1
                r_scale[ie] = inv_ratio; row_mer[ie] *= θ_ratio; row_jmax[ie] *= θ_ratio
            end
            for s in 1:L.ns
                ix = off + L.ix0 + s
                r_scale[ix] = inv_ratio; row_mer[ix] *= θ_ratio; row_jmax[ix] *= θ_ratio
            end
            for i in 1:L.ny
                iy = off + L.iy0 + i
                r_scale[iy] = inv_ratio; row_mer[iy] *= θ_ratio; row_jmax[iy] *= θ_ratio
            end
        end
        if 2 <= j <= nz
            for g in 1:L.ng
                iF = off + L.iF0 + 2 * g
                r_scale[iF] = inv_ratio; row_mer[iF] *= θ_ratio; row_jmax[iF] *= θ_ratio
            end
            if L.iw > 0 && w_reg_saved[j] > UInt8(0)
                iw = off + L.iw
                r_scale[iw] = inv_ratio; row_mer[iw] *= θ_ratio; row_jmax[iw] *= θ_ratio
            end
        end
    end
    return nothing
end

function _decouple_floor_mask_band!(nk::NKWorkspace, L::EqLayout)
    fmask = nk.floor_mask
    @inbounds for cb in 1:nk.nb, eq_c in 1:L.neqn
        fmask[(cb - 1) * L.neqn + eq_c] || continue
        for o in -2:2
            kb = cb - o
            (1 <= kb <= nk.nb) || continue
            for i in 1:L.neqn
                nk.E[o + 3][i, eq_c, kb] = 0.0
            end
        end
        for o in 1:5, j in 1:L.neqn
            nk.E[o][eq_c, j, cb] = 0.0
        end
        nk.E[3][eq_c, eq_c, cb] = 1.0
    end
    return nothing
end

"""
Lift Newton starting guesses (`st` only — `old::OldStageData` is never modified, so the discrete PDE
`R(st, old) = 0` is 100% unchanged!) out of the deep `<= 1e-100` underflow well whenever the exact stage
residual `nk.R0 < 0` shows active net creation/emission (`Δq_prod > 1e-16`), escaping vanishing `10⁻²⁵⁰`
column/row weights and transient `x_Hep < S_p x_Hepp` slope inversions on shock/ionization/burning fronts.
"""
function _lift_waking_floor_guesses!(st::SimState, old::OldStageData, nk::NKWorkspace,
                                     L::EqLayout, dt::Float64, underflow_guard::Float64)
    underflow_guard > 0.0 || return false
    has_ny = L.ny > 0 && st.nnuc == L.ny
    lifted = false
    @inbounds for k in 1:st.nz
        off = (k - 1) * L.neqn
        if L.ng > 0
            Etot_k = 0.0
            for g in 1:L.ng; Etot_k += st.E[g, k]; end
            escl = max(Etot_k, 1.0e-30)
            dv_dt = max(old.dV[k], 1.0e-30) / dt
            for g in 1:L.ng
                if st.E[g, k] <= 1.0e-100 * escl
                    r_e = nk.R0[off + L.iE0 + 2 * g - 1]
                    if r_e < 0.0
                        dE = (-r_e) / dv_dt
                        if dE > 1.0e-16 * escl
                            st.E[g, k] = clamp(dE, 1.0e-15 * escl, 1.0e-12 * escl)
                            lifted = true
                        end
                    end
                end
            end
        end
        dm_dt = max(old.dm[k], 1.0e-30) / dt
        lifted_x = false
        for s in 1:L.ns
            if st.x_chem[s, k] <= 1.0e-16
                ((s == I_H2 || s == I_HD) && st.x_chem[I_HP, k] > 0.99) && continue
                ((s == I_DP || s == I_HD) && has_ny && L.ny == NNUC_NS && st.Y_nuc[I_D, k] <= 1.0e-12) && continue
                r_x = nk.R0[off + L.ix0 + s]
                if r_x < 0.0
                    dx = (-r_x) / dm_dt
                    if dx > max(1.0e-16, 100.0 * st.x_chem[s, k])
                        x_lo = (s == I_HEP && L.ns >= I_HEPP) ? max(1.0e-15, 10.0 * min(st.x_chem[I_HEPP, k], 1.0e-11)) : 1.0e-15
                        st.x_chem[s, k] = clamp(dx, x_lo, 1.0e-10)
                        lifted = true
                        lifted_x = true
                    end
                end
            end
        end
        if lifted_x && L.ns >= 4
            st.x_chem[I_HP, k],  st.x_chem[I_H2, k]   = _clamp_simplex_pair(st.x_chem[I_HP, k],  st.x_chem[I_H2, k],   underflow_guard)
            st.x_chem[I_HEP, k], st.x_chem[I_HEPP, k] = _clamp_simplex_pair(st.x_chem[I_HEP, k], st.x_chem[I_HEPP, k], underflow_guard)
            if L.ns >= 6
                st.x_chem[I_DP, k], st.x_chem[I_HD, k] = _clamp_simplex_pair(st.x_chem[I_DP, k], st.x_chem[I_HD, k], underflow_guard)
            end
        end
        if has_ny
            for i in 1:L.ny
                if st.Y_nuc[i, k] <= 1.0e-100
                    r_y = nk.R0[off + L.iy0 + i]
                    if r_y < 0.0
                        dY = (-r_y) / dm_dt
                        if dY > 1.0e-16
                            st.Y_nuc[i, k] = clamp(dY, 1.0e-15, 1.0e-12)
                            lifted = true
                        end
                    end
                end
            end
        end
    end
    return lifted
end

"""
Post-GMRES active-set check: if any unmasked positive-mapped unknown sitting on `<= 1.01 * underflow_guard`
received a negative Krylov step `nk.δ[idx] < 0` (trying to step into the clamped `underflow_guard` wall),
add it to `nk.floor_mask` and return `true` so the step is re-solved in the exact feasible tangent subspace.
"""
function _augment_active_floor_mask!(nk::NKWorkspace, st::SimState, L::EqLayout, underflow_guard::Float64;
                                     old::Union{Nothing,OldStageData} = nothing,
                                     w_row::Union{Nothing,Vector{Float64}} = nothing,
                                     row_mer::Union{Nothing,Vector{Float64}} = nothing,
                                     tol::Float64 = 0.0,
                                     trueres::Float64 = 0.0)
    underflow_guard > 0.0 || return false
    q_thr = 1.01 * underflow_guard
    c_thr = (1.0 - (1.0 - SIMPLEX_COMP_MIN)) + eps(1.0)
    fmask = nk.floor_mask
    has_ny = L.ny > 0 && st.nnuc == L.ny
    has_ext = (old !== nothing) && (w_row !== nothing) && (row_mer !== nothing) && (tol > 0.0)
    res_cap = 0.05 * max(tol, trueres)
    res_tol = 0.05 * tol
    added = false
    @inbounds for k in 1:st.nz
        off = (k - 1) * L.neqn
        for g in 1:L.ng
            idx = off + L.iE0 + 2 * g - 1
            fmask[idx] && continue
            d = nk.δ[idx]
            rm = has_ext ? (row_mer[idx] > 0.0 ? row_mer[idx] : 1.0) : 1.0
            wr = has_ext ? w_row[idx] * abs(nk.R0[idx]) : Inf
            if (st.E[g, k] <= q_thr && d < 0.0) ||
               (has_ext && nk.R0[idx] > 0.0 && d < -2.0 && old.E_vol[g, k] <= 0.0 && wr <= res_tol * rm) ||
               (has_ext && ((nk.R0[idx] > 0.0 && w_row[idx] < 1.0 && d < -50.0) || (w_row[idx] <= 1.0e-8 && d < -50.0)) && wr <= res_cap * rm)
                fmask[idx] = true; added = true
            end
        end
        for s in 1:L.ns
            idx = off + L.ix0 + s
            fmask[idx] && continue
            d = nk.δ[idx]
            xs = st.x_chem[s, k]
            s_pair = isodd(s) ? (s + 1) : (s - 1)
            at_ceil = (s_pair <= L.ns && xs >= st.x_chem[s_pair, k] && (1.0 - xs - st.x_chem[s_pair, k]) <= c_thr)
            dead_trace = ((s == I_H2 || s == I_HD) && st.x_chem[I_HP, k] > 0.99) ||
                         ((s == I_DP || s == I_HD) && has_ny && L.ny == NNUC_NS && st.Y_nuc[I_D, k] <= 1.0e-12)
            rm = has_ext ? (row_mer[idx] > 0.0 ? row_mer[idx] : 1.0) : 1.0
            wr = has_ext ? w_row[idx] * abs(nk.R0[idx]) : Inf
            if (xs <= q_thr && d < 0.0) ||
               (at_ceil && d > 0.0) ||
               (has_ext && nk.R0[idx] > 0.0 && d < -2.0 && old.x_chem[s, k] <= 0.0 && wr <= res_tol * rm) ||
               (has_ext &&
                ((nk.R0[idx] > 0.0 && w_row[idx] < 1.0 && d < -50.0) ||
                 (xs < 0.5 && w_row[idx] <= 1.0e-8 && d < -50.0) ||
                 (xs > 0.99 && w_row[idx] < 1.0 && d > 50.0) ||
                 (dead_trace && w_row[idx] < 1.0 && abs(d) > 50.0)) &&
                wr <= res_cap * rm)
                fmask[idx] = true; added = true
            end
        end
        if has_ny
            for i in 1:L.ny
                idx = off + L.iy0 + i
                fmask[idx] && continue
                d = nk.δ[idx]
                rm = has_ext ? (row_mer[idx] > 0.0 ? row_mer[idx] : 1.0) : 1.0
                wr = has_ext ? w_row[idx] * abs(nk.R0[idx]) : Inf
                if (st.Y_nuc[i, k] <= q_thr && d < 0.0) ||
                   (has_ext && nk.R0[idx] > 0.0 && d < -2.0 && old.Y_nuc[i, k] <= 0.0 && wr <= res_tol * rm) ||
                   (has_ext &&
                    ((nk.R0[idx] > 0.0 && w_row[idx] < 1.0 && d < -50.0) ||
                     (st.Y_nuc[i, k] <= 1.0e-100 && w_row[idx] <= 1.0e-8 && d < -50.0)) &&
                    wr <= res_cap * rm)
                    fmask[idx] = true; added = true
                end
            end
        end
    end
    return added
end

"""
Project positive-mapped unknowns (`E_g`, `x_chem`, `Y_nuc`) sitting on the active `underflow_guard`
bound (`q <= 1.01 * underflow_guard`) whose unprojected band step `J_b⁻¹ (-R0)` attempts to push them
further negative (`z <= 0`, where `d/dα max(q * posmap(α δ), underflow_guard)|_{α=0⁺} === 0`) onto
their feasible tangent subspace (`δ_i = 0`). Waking-up variables (`z > 0`) remain 100% unconstrained,
and `nk.R0`, `row_mer`, `trueres`, and `merit0` remain completely unmodified.
"""
function _regularize_inward_rtie_precond!(nk::NKWorkspace, st::SimState, L::EqLayout)
    L.ng > 0 || return nothing
    Em1 = nk.E[2]
    E0  = nk.E[3]
    @inbounds for j in 2:st.nz, g in 1:L.ng
        ie = L.iE0 + 2 * g - 1
        iF = L.iF0 + 2 * g
        e0_fe = E0[iF, ie, j]
        if e0_fe > 0.0 && st.E[g, j] > 0.0
            sym_em1 = -e0_fe * (st.E[g, j - 1] / st.E[g, j])
            if Em1[iF, ie, j] > 0.05 * sym_em1
                Em1[iF, ie, j] = sym_em1
            end
        end
    end
    return nothing
end

function _apply_active_floor_projection!(nk::NKWorkspace, st::SimState, L::EqLayout, underflow_guard::Float64;
                                         fb_eps::Float64 = -1.0,
                                         old::Union{Nothing,OldStageData} = nothing,
                                         w_row::Union{Nothing,Vector{Float64}} = nothing,
                                         row_mer::Union{Nothing,Vector{Float64}} = nothing,
                                         tol::Float64 = 0.0,
                                         trueres::Float64 = 0.0)
    fmask = nk.floor_mask
    fill!(fmask, false)
    n_proj = 0
    has_ext = (old !== nothing) && (w_row !== nothing) && (row_mer !== nothing) && (tol > 0.0)
    if underflow_guard <= 0.0 && !has_ext
        return false
    end
    q_thr = underflow_guard > 0.0 ? 1.01 * underflow_guard : -1.0
    c_thr = underflow_guard > 0.0 ? ((1.0 - (1.0 - SIMPLEX_COMP_MIN)) + eps(1.0)) : -1.0
    has_cand = false
    has_ny = L.ny > 0 && st.nnuc == L.ny
    @inbounds for k in 1:st.nz
        off = (k - 1) * L.neqn
        for g in 1:L.ng
            if st.E[g, k] <= q_thr || (has_ext && (old.E_vol[g, k] <= 0.0 || w_row[off + L.iE0 + 2 * g - 1] < 1.0))
                has_cand = true; break
            end
        end
        has_cand && break
        for s in 1:L.ns
            xs = st.x_chem[s, k]
            s_pair = isodd(s) ? (s + 1) : (s - 1)
            at_ceil = (c_thr > 0.0 && s_pair <= L.ns && xs >= st.x_chem[s_pair, k] && (1.0 - xs - st.x_chem[s_pair, k]) <= c_thr)
            if xs <= q_thr || at_ceil || (has_ext && (w_row[off + L.ix0 + s] < 1.0 || old.x_chem[s, k] <= 0.0))
                has_cand = true; break
            end
        end
        has_cand && break
        if has_ny
            for i in 1:L.ny
                if st.Y_nuc[i, k] <= q_thr || (has_ext && (w_row[off + L.iy0 + i] < 1.0 || old.Y_nuc[i, k] <= 0.0))
                    has_cand = true; break
                end
            end
            has_cand && break
        end
    end
    if !has_cand
        n_proj > 0 && _decouple_floor_mask_band!(nk, L)
        return n_proj > 0
    end
    if n_proj > 0
        _decouple_floor_mask_band!(nk, L)
        factorize!(nk.penta, nk.E) || return true
    end

    n = nk.n
    res_cap = 0.05 * max(tol, trueres)
    res_tol = 0.05 * tol
    for pass in 1:5
        @inbounds @simd for i in 1:n
            nk.w[i] = fmask[i] ? 0.0 : -nk.R0[i]
        end
        solve!(nk.gdir, nk.penta, nk.w)
        n_added = 0
        @inbounds for k in 1:st.nz
            off = (k - 1) * L.neqn
            for g in 1:L.ng
                eq = L.iE0 + 2 * g - 1; idx = off + eq
                fmask[idx] && continue
                gd = nk.gdir[idx]
                d_bad = !isfinite(gd)
                d_neg = (d_bad && nk.R0[idx] > 0.0 && nk.E[3][eq, eq, k] >= 0.0)
                rm = has_ext ? (row_mer[idx] > 0.0 ? row_mer[idx] : 1.0) : 1.0
                wr = has_ext ? w_row[idx] * abs(nk.R0[idx]) : Inf
                if (st.E[g, k] <= q_thr && (d_neg || gd <= 0.0)) ||
                   (has_ext && nk.R0[idx] > 0.0 && (d_neg || gd < -2.0) && old.E_vol[g, k] <= 0.0 && wr <= res_tol * rm) ||
                   (has_ext &&
                    ((nk.R0[idx] > 0.0 && w_row[idx] < 1.0 && (d_neg || gd < -50.0)) ||
                     (w_row[idx] <= 1.0e-8 && (d_neg || gd < -50.0))) &&
                    wr <= res_cap * rm)
                    fmask[idx] = true; n_proj += 1; n_added += 1
                end
            end
            for s in 1:L.ns
                eq = L.ix0 + s; idx = off + eq
                fmask[idx] && continue
                gd = nk.gdir[idx]
                d_bad = !isfinite(gd)
                d_neg = (d_bad && nk.R0[idx] > 0.0 && nk.E[3][eq, eq, k] >= 0.0)
                d_pos = (d_bad && nk.R0[idx] < 0.0 && nk.E[3][eq, eq, k] >= 0.0)
                xs = st.x_chem[s, k]
                s_pair = isodd(s) ? (s + 1) : (s - 1)
                at_ceil = (c_thr > 0.0 && s_pair <= L.ns && xs >= st.x_chem[s_pair, k] && (1.0 - xs - st.x_chem[s_pair, k]) <= c_thr)
                dead_trace = ((s == I_H2 || s == I_HD) && st.x_chem[I_HP, k] > 0.99) ||
                             ((s == I_DP || s == I_HD) && has_ny && L.ny == NNUC_NS && st.Y_nuc[I_D, k] <= 1.0e-12)
                rm = has_ext ? (row_mer[idx] > 0.0 ? row_mer[idx] : 1.0) : 1.0
                wr = has_ext ? w_row[idx] * abs(nk.R0[idx]) : Inf
                if (xs <= q_thr && (d_neg || gd <= 0.0)) ||
                   (at_ceil && (d_pos || gd >= 0.0)) ||
                   (has_ext && nk.R0[idx] > 0.0 && (d_neg || gd < -2.0) && old.x_chem[s, k] <= 0.0 && wr <= res_tol * rm) ||
                   (has_ext &&
                    ((nk.R0[idx] > 0.0 && w_row[idx] < 1.0 && (d_neg || gd < -50.0)) ||
                     (xs < 0.5 && w_row[idx] <= 1.0e-8 && (d_neg || gd < -50.0)) ||
                     (xs > 0.99 && w_row[idx] < 1.0 && (d_pos || gd > 50.0)) ||
                     (dead_trace && w_row[idx] < 1.0 && (d_bad || abs(gd) > 50.0))) &&
                    wr <= res_cap * rm)
                    fmask[idx] = true; n_proj += 1; n_added += 1
                end
            end
            if has_ny
                for i in 1:L.ny
                    eq = L.iy0 + i; idx = off + eq
                    fmask[idx] && continue
                    gd = nk.gdir[idx]
                    d_bad = !isfinite(gd)
                    d_neg = (d_bad && nk.R0[idx] > 0.0 && nk.E[3][eq, eq, k] >= 0.0)
                    rm = has_ext ? (row_mer[idx] > 0.0 ? row_mer[idx] : 1.0) : 1.0
                    wr = has_ext ? w_row[idx] * abs(nk.R0[idx]) : Inf
                    if (st.Y_nuc[i, k] <= q_thr && (d_neg || gd <= 0.0)) ||
                       (has_ext && nk.R0[idx] > 0.0 && (d_neg || gd < -2.0) && old.Y_nuc[i, k] <= 0.0 && wr <= res_tol * rm) ||
                       (has_ext &&
                        ((nk.R0[idx] > 0.0 && w_row[idx] < 1.0 && (d_neg || gd < -50.0)) ||
                         (st.Y_nuc[i, k] <= 1.0e-100 && w_row[idx] <= 1.0e-8 && (d_bad || gd < -50.0))) &&
                        wr <= res_cap * rm)
                        fmask[idx] = true; n_proj += 1; n_added += 1
                    end
                end
            end
        end
        n_added == 0 && break
        _decouple_floor_mask_band!(nk, L)
        if pass < 5
            factorize!(nk.penta, nk.E) || break
        end
    end
    return n_proj > 0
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
    if underflow_guard > 0.0 && L.ns >= 4
        inc_D_0 = L.ns >= 6
        @inbounds for k in 1:st.nz
            st.x_chem[I_HP, k],  st.x_chem[I_H2, k]   = _clamp_simplex_pair(st.x_chem[I_HP, k],  st.x_chem[I_H2, k],   underflow_guard)
            st.x_chem[I_HEP, k], st.x_chem[I_HEPP, k] = _clamp_simplex_pair(st.x_chem[I_HEP, k], st.x_chem[I_HEPP, k], underflow_guard)
            if inc_D_0
                st.x_chem[I_DP, k], st.x_chem[I_HD, k] = _clamp_simplex_pair(st.x_chem[I_DP, k], st.x_chem[I_HD, k], underflow_guard)
            end
        end
    end
    st_try = copy(st)

    dmax    = Inf
    trueres = Inf
    ncauchy = 0
    n_stag_cauchy = 0
    n_crease_releases = 0
    nk.n_band_assem = 0
    nk.n_band_reuse = 0
    nk.used_cross_stage_step = false
    warm_pre::Any = nothing
    trial_pre_cur::Union{Nothing,LRespCache} = let p0 = precomp_nuc_eos(st, old, cfg, θ)
        p0 isa LRespCache ? p0 : nothing
    end
    use_lcache = trial_pre_cur !== nothing

    have_band         = false
    cross_stage_band  = false
    did_wake_lift     = false
    reuse_cnt         = 0
    force_reassemble  = true
    prev_alpha        = 0.0
    prev_prev_dmax    = Inf
    prev_dmax         = Inf
    prev_prev_dmax_qs = Inf
    prev_dmax_qs      = Inf
    prev_polish_dmax  = Inf
    prev_merit_ratio  = 1.0
    prev_merit1       = Inf
    prev_gmres_iters  = 999
    row_jmax          = zeros(Float64, n)
    row_mer           = zeros(Float64, n)
    w_reg_prev        = (L.iw > 0 && cfg.convection.enabled) ? zeros(UInt8, st.nz + 1) : UInt8[]
    w_val_prev        = (L.iw > 0 && cfg.convection.enabled) ? zeros(Float64, st.nz + 1) : Float64[]
    has_heavy_eos     = (cfg.microphysics.eos != :ideal) || (L.ns > 0) || (L.ny > 0)

    # Bank et al. (1985) TR-BDF2 Stage-1 -> Stage-2 band reuse (`θ₁ γ dt == θ₂ C₂ dt`)
    rad_therm_solve::Union{Nothing,Vector{Bool}} = nothing
    if allow_cross_stage_reuse && cfg.solver.use_krylov && has_heavy_eos &&
       cfg.solver.precond_reuse_max > 0 && nk.have_saved_band && nk.saved_theta > 0.0 &&
       isapprox(nk.saved_theta_dt, θ * dt; rtol = 1.0e-6)
        _fill_cross_stage_scales!(nk.r_scale, row_mer, nk.row_mer_saved, row_jmax, nk.row_jmax_saved,
                                  nk.w_reg_saved, cfg, bc, L, nk.nb, θ / nk.saved_theta)
        if L.iw > 0 && cfg.convection.enabled
            copyto!(w_reg_prev, nk.w_reg_saved)
            copyto!(w_val_prev, nk.w_val_saved)
        end
        rad_therm_solve  = copy(nk.rad_therm_saved)
        have_band        = true
        cross_stage_band = true
        force_reassemble = false
        prev_alpha       = 1.0
        prev_dmax        = 0.0
        prev_dmax_qs     = 0.0
        prev_merit_ratio = 0.0
        prev_gmres_iters = 1
    end

    sc_prev::Union{Nothing,NewtonScales} = nothing
    for it in 1:maxit
        cs_reuse = (sc_prev !== nothing && prev_dmax_qs <= 0.05) ? sc_prev.cs : nothing
        sc_it = compute_scales(st, cfg; dt = dt, rad_therm_fixed = rad_therm_solve, cs_cached = cs_reuse)
        sc_prev = sc_it
        if rad_therm_solve === nothing
            rad_therm_solve = copy(sc_it.rad_therm)
        end
        eos_nuc_pre = (use_lcache && warm_pre !== nothing) ? warm_pre : precomp_nuc_eos(st, old, cfg, θ)
        tpre_it = trial_pre_cur
        w_row = _row_weights(st, L, trace_x_weight)   # frozen across trueres, dmax, merit0 and merit1

        fb_switched = false
        if have_band && L.iw > 0 && cfg.convection.enabled
            @inbounds for j in 2:st.nz
                if _w_reg(st.w[j], sc_it.s_w[j]) != w_reg_prev[j] ||
                   (cfg.convection.fb_eps == 0.0 && st.w[j] <= 0.0 && it > 1 &&
                    nk.E[3][L.iw, L.id, j] == 0.0 && nk.R_try[(j - 1) * L.neqn + L.iw] != 0.0)
                    fb_switched = true
                    break
                end
            end
        end

        try_reuse = cfg.solver.use_krylov &&
                    has_heavy_eos &&
                    cfg.solver.precond_reuse_max > 0 &&
                    have_band &&
                    (!cross_stage_band || it == 1) &&
                    !force_reassemble &&
                    !fb_switched &&
                    reuse_cnt < cfg.solver.precond_reuse_max &&
                    prev_alpha == 1.0 &&
                    prev_dmax_qs <= 0.15 &&
                    prev_dmax <= 0.60 &&
                    (prev_dmax_qs <= tol || prev_dmax_qs <= 0.40 * prev_prev_dmax_qs || prev_dmax <= 0.40 * prev_prev_dmax) &&
                    (prev_merit_ratio <= 0.30 || prev_merit1 <= max(1.0e-4 * tol, 1.0e-12)) &&
                    prev_gmres_iters <= 12

        accepted        = false
        did_cauchy      = false
        did_crease      = false
        did_ynuc_polish = false
        dmax_acc        = Inf
        dmax_qs_acc     = Inf
        α_acc       = 0.0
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
                if it == 1 && !did_wake_lift && _lift_waking_floor_guesses!(st, old, nk, L, dt, underflow_guard)
                    did_wake_lift = true
                    sc_it = compute_scales(st, cfg; dt = dt, rad_therm_fixed = rad_therm_solve, cs_cached = sc_it.cs)
                    sc_prev = sc_it
                    eos_nuc_pre = precomp_nuc_eos(st, old, cfg, θ)
                    if use_lcache && eos_nuc_pre isa LRespCache
                        trial_pre_cur = eos_nuc_pre
                        tpre_it = trial_pre_cur
                    end
                    w_row = _row_weights(st, L, trace_x_weight)
                    assemble_band!(nk, st, old, sc_it, cfg, bc, L, dt, θ;
                                   u_grid_prescribed, eos_nuc_pre, precond_only = cfg.solver.use_krylov)
                    nk.n_band_assem += 1
                    if !all(isfinite, nk.R0)
                        nk.have_saved_band = false
                        return (converged = false, niters = it, dmax = Inf, trueres = Inf, ncauchy = ncauchy)
                    end
                end

                # Row Jacobian max-norm max_c |J_b[r, c]| (column-major SIMD sweep, before preconditioner regularization).
                # - Flux columns `iF` on radiation/total-thermal energy rows (`iE_g`, and `L.it` when `sc_it.rad_therm[kb]`)
                #   are weighted by their local radiation-momentum Schur factor `min(1, max_{c≠iF}|J[iF,c]| / |J[iF,iF]|)`
                #   so free-streaming flux scales `A_j * s_F` cannot dilute `row_jmax[iE_g]` or `row_jmax[L.it]`.
                # - Velocity columns `L.iu` (`s_u = max(|u|, c_s)`) on zone conservation & energy rows (`L.id`, `L.ix`, `L.iy`,
                #   `L.it`, `L.iE_g`) are weighted by `min(1, max(|u_adv|, s_r/(θ dt)) / s_u)` so subsonic quasi-hydrostatic
                #   steps (`c_s θ dt / Δr >> 1`, `|u| << c_s`) measure conservation in physical mass/energy turnover `dm/dt`
                #   rather than artificial `c_s θ dt / Δr ~ 10⁵–10⁶` acoustic Courant multiples (`w_u == 1` whenever
                #   `|u| >= c_s` or `c_s θ dt <= s_r`).
                # - TDC velocity columns `L.iw` on zone conservation & energy rows are weighted by their local FB Schur factor
                #   `min(1, max_{c≠iw}|J[iw,c]| / |J[iw,iw]|)` (`0` on locked inactive `(1, 0)` faces, `1` on active faces).
                fill!(row_jmax, 0.0)
                has_rad = L.ng > 0
                has_tdc = L.iw > 0 && cfg.convection.enabled
                E0 = nk.E[3]
                f_schur = if has_rad
                    fs = ones(Float64, L.ng, nk.nb)
                    @inbounds for cb in 1:nk.nb, g in 1:L.ng
                        iF = L.iF0 + 2 * g
                        dF = abs(E0[iF, iF, cb])
                        if dF > 0.0
                            nF = 0.0
                            for o2 in -2:2
                                c2 = cb + o2
                                (1 <= c2 <= nk.nb) || continue
                                M2 = nk.E[o2 + 3]
                                for jc in 1:nk.neqn
                                    jc == iF && continue
                                    a2 = abs(M2[iF, jc, cb])
                                    a2 > nF && (nF = a2)
                                end
                            end
                            fs[g, cb] = min(1.0, nF / dF)
                        end
                    end
                    fs
                else
                    Matrix{Float64}(undef, 0, 0)
                end
                w_schur = if has_tdc
                    ws = ones(Float64, nk.nb)
                    @inbounds for cb in 1:nk.nb
                        dW = abs(E0[L.iw, L.iw, cb])
                        if dW > 0.0
                            nW = 0.0
                            for o2 in -2:2
                                c2 = cb + o2
                                (1 <= c2 <= nk.nb) || continue
                                M2 = nk.E[o2 + 3]
                                for jc in 1:nk.neqn
                                    jc == L.iw && continue
                                    a2 = abs(M2[L.iw, jc, cb])
                                    a2 > nW && (nW = a2)
                                end
                            end
                            ws[cb] = min(1.0, nW / dW)
                        end
                    end
                    ws
                else
                    Float64[]
                end
                u_adv_w = Vector{Float64}(undef, nk.nb)
                u_pdv_w = Vector{Float64}(undef, nk.nb)
                inv_θdt = 1.0 / max(θ * dt, 1.0e-30)
                is_lag  = cfg.mesh.mode == :lagrangian
                @inbounds for cb in 1:nk.nb
                    ug_cb = if is_lag
                        st.u[cb]
                    elseif u_grid_prescribed !== nothing && cb <= length(u_grid_prescribed)
                        Float64(u_grid_prescribed[cb])
                    else
                        0.0
                    end
                    u_turn = sc_it.s_r[cb] * inv_θdt
                    su_cb  = max(sc_it.s_u[cb], 1.0e-30)
                    u_adv_w[cb] = min(1.0, max(abs(st.u[cb] - ug_cb), u_turn) / su_cb)
                    u_pdv_w[cb] = min(1.0, max(abs(st.u[cb]),         u_turn) / su_cb)
                end
                @inbounds for o in -2:2
                    M = nk.E[o + 3]
                    kb_lo = max(1, 1 - o)
                    kb_hi = min(nk.nb, nk.nb - o)
                    for kb in kb_lo:kb_hi
                        r0 = (kb - 1) * nk.neqn
                        if kb <= st.nz
                            cb = kb + o
                            rt_k = sc_it.rad_therm[kb]
                            wa_u = u_adv_w[cb]
                            we_u = max(wa_u, u_pdv_w[cb])
                            ww_c = has_tdc ? w_schur[cb] : 1.0
                            for j in 1:nk.neqn
                                is_fcol = has_rad && (j > L.iF0) && (j <= L.iF0 + 2 * L.ng) && iseven(j - L.iF0)
                                w_f = is_fcol ? f_schur[(j - L.iF0) >>> 1, cb] : 1.0
                                is_ucol = (j == L.iu)
                                is_wcol = has_tdc && (j == L.iw)
                                for i in 1:nk.neqn
                                    a = abs(M[i, j, kb])
                                    is_rad_e = has_rad && (i > L.iE0) && (i <= L.iE0 + 2 * L.ng) && isodd(i - L.iE0)
                                    is_erow = (i == L.it) || is_rad_e
                                    is_crow = (i == L.id) ||
                                              (L.ns > 0 && i > L.ix0 && i <= L.ix0 + L.ns) ||
                                              (L.ny > 0 && i > L.iy0 && i <= L.iy0 + L.ny)
                                    if is_fcol && ((rt_k && i == L.it) || is_rad_e)
                                        a *= w_f
                                    elseif is_ucol
                                        if is_crow
                                            a *= wa_u
                                        elseif is_erow
                                            a *= we_u
                                        end
                                    elseif is_wcol && (is_crow || is_erow)
                                        a *= ww_c
                                    end
                                    row_jmax[r0 + i] = ifelse(a > row_jmax[r0 + i], a, row_jmax[r0 + i])
                                end
                            end
                        else
                            for j in 1:nk.neqn
                                @simd for i in 1:nk.neqn
                                    a = abs(M[i, j, kb])
                                    row_jmax[r0 + i] = ifelse(a > row_jmax[r0 + i], a, row_jmax[r0 + i])
                                end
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

                if cfg.solver.use_krylov && has_rad
                    _regularize_inward_rtie_precond!(nk, st, L)
                end
                ok_lu = factorize!(nk.penta, nk.E)
                if !ok_lu
                    nk.have_saved_band = false
                    return (converged = false, niters = it, dmax = Inf, trueres = Inf, ncauchy = ncauchy)
                end
                tr_assem = 0.0
                @inbounds for idx in 1:n
                    s = row_mer[idx]
                    v = (s > 0.0 ? abs(nk.R0[idx]) / s : abs(nk.R0[idx])) * w_row[idx]
                    v > tr_assem && (tr_assem = v)
                end
                fb_eps_arg = (L.iw > 0 && cfg.convection.enabled) ? cfg.convection.fb_eps : -1.0
                did_floor_proj = _apply_active_floor_projection!(nk, st, L, underflow_guard;
                                                                 fb_eps = fb_eps_arg, old = old,
                                                                 w_row = w_row, row_mer = row_mer,
                                                                 tol = tol, trueres = tr_assem)
                if did_floor_proj
                    ok_lu = factorize!(nk.penta, nk.E)
                    if !ok_lu
                        nk.have_saved_band = false
                        return (converged = false, niters = it, dmax = Inf, trueres = Inf, ncauchy = ncauchy)
                    end
                end
                _pack_scale_vec!(nk.s_band, st, sc_it, L, nk.nb)
                copyto!(nk.row_mer_saved, row_mer)
                copyto!(nk.row_jmax_saved, row_jmax)
                copyto!(nk.floor_mask_saved, nk.floor_mask)
                copyto!(nk.rad_therm_saved, sc_it.rad_therm)
                if L.iw > 0 && cfg.convection.enabled
                    copyto!(nk.w_reg_saved, w_reg_prev)
                    copyto!(nk.w_val_saved, w_val_prev)
                end
                nk.have_saved_band = true
                nk.saved_theta_dt  = θ * dt
                nk.saved_theta     = θ
                have_band          = true
                cross_stage_band   = false
                reuse_cnt          = 0
            else
                copyto!(nk.floor_mask, nk.floor_mask_saved)
                if !cross_stage_band
                    copyto!(row_mer, nk.row_mer_saved)
                    copyto!(row_jmax, nk.row_jmax_saved)
                end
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
                    if L.iw > 0 && cfg.convection.enabled && cfg.convection.fb_eps == 0.0
                        fb_wake_bad = false
                        @inbounds for j in 2:st.nz
                            idx_w = (j - 1) * L.neqn + L.iw
                            if (nk.floor_mask[idx_w] || (nk.E[3][L.iw, L.id, j] == 0.0 && nk.E[3][L.iw, L.it, j] == 0.0)) &&
                               st.w[j] <= 0.0 && nk.R0[idx_w] < -1.0e-9 * sc_it.s_w[j]
                                fb_wake_bad = true
                                break
                            end
                        end
                        fb_wake_bad && continue
                    end
                    if !did_wake_lift && _lift_waking_floor_guesses!(st, old, nk, L, dt, underflow_guard)
                        did_wake_lift = true
                        sc_it = compute_scales(st, cfg; dt = dt, rad_therm_fixed = rad_therm_solve, cs_cached = sc_it.cs)
                        sc_prev = sc_it
                        eos_nuc_pre = precomp_nuc_eos(st, old, cfg, θ)
                        if use_lcache && eos_nuc_pre isa LRespCache
                            trial_pre_cur = eos_nuc_pre
                            tpre_it = trial_pre_cur
                        end
                        w_row = _row_weights(st, L, trace_x_weight)
                        continue
                    end
                else
                    # `nk.R_try` from the accepted step at the end of `it - 1` is already the exact R(st, δ = 0)
                    copyto!(nk.R0, nk.R_try)
                end
                _pack_scale_vec!(nk.s_cur, st, sc_it, L, nk.nb)
                scale_drift_bad = false
                @inbounds for i in 1:n
                    ratio_i = nk.s_band[i] / nk.s_cur[i]
                    if !nk.floor_mask[i] && (ratio_i < 1.0e-3 || ratio_i > 1.0e3)
                        scale_drift_bad = true
                        break
                    end
                    nk.p_scale[i] = clamp(ratio_i, 1.0e-6, 1.0e6)
                end
                scale_drift_bad && continue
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

            # Linear solve for Newton step δ (Eisenstat-Walker schedule: loose far from root, continuous across tol).
            # GMRES uses `ω_gmres[i] = w_row[i] / row_jmax[i]` (keeping exact `w_row` Wien-tail/trace weights while
            # preventing `Fjmax / row_jmax ~ 10⁶` dilution on subsonic convective `L.iw` rows so `δ_w` converges cleanly!).
            if cfg.solver.use_krylov
                rtol_gm = if trueres < 1.0e-2
                    min(cfg.solver.gmres_tol, clamp(0.05 * trueres, 1.0e-9, cfg.solver.gmres_tol))
                else
                    used_reuse ? min(cfg.solver.gmres_tol, 5.0e-4) : cfg.solver.gmres_tol
                end
                ω_gmres = nk.ωg
                has_fm_r = any(nk.floor_mask)
                norm_mer2 = 0.0
                norm_gm2  = 0.0
                @inbounds for i in 1:n
                    sj = row_jmax[i]
                    ωg_i = w_row[i] / (sj > 0.0 ? sj : 1.0)
                    ω_gmres[i] = ωg_i
                    if !(has_fm_r && nk.floor_mask[i])
                        ri = nk.R0[i]
                        rm = ω_mer[i] * ri
                        rg = ωg_i * ri
                        norm_mer2 += rm * rm
                        norm_gm2  += rg * rg
                    end
                end
                rtol_gm_eff = (norm_gm2 > norm_mer2 && norm_gm2 > 0.0) ?
                    clamp(rtol_gm * sqrt(norm_mer2 / norm_gm2), 1.0e-9, cfg.solver.gmres_tol) : rtol_gm
                gres = gmres_solve!(nk.δ, nk, st, old, sc_it, cfg, bc, L, dt, θ, ω_gmres;
                                    row_mer = row_jmax, precond_scale = p_scale, row_precond_scale = r_scale,
                                    rtol_override = rtol_gm_eff,
                                    u_grid_prescribed, eos_nuc_pre)
                if !gres.ok
                    used_reuse && continue
                    return (converged = false, niters = it, dmax = Inf, trueres = trueres, ncauchy = ncauchy)
                end
                if _augment_active_floor_mask!(nk, st, L, underflow_guard;
                                               old = old, w_row = w_row, row_mer = row_mer,
                                               tol = tol, trueres = trueres)
                    used_reuse && continue
                    _decouple_floor_mask_band!(nk, L)
                    ok_lu = factorize!(nk.penta, nk.E)
                    if !ok_lu
                        nk.have_saved_band = false
                        return (converged = false, niters = it, dmax = Inf, trueres = trueres, ncauchy = ncauchy)
                    end
                    copyto!(nk.floor_mask_saved, nk.floor_mask)
                    norm_mer2 = 0.0
                    norm_gm2  = 0.0
                    @inbounds for i in 1:n
                        if !nk.floor_mask[i]
                            ri = nk.R0[i]
                            rm = ω_mer[i] * ri
                            rg = ω_gmres[i] * ri
                            norm_mer2 += rm * rm
                            norm_gm2  += rg * rg
                        end
                    end
                    rtol_gm_eff = (norm_gm2 > norm_mer2 && norm_gm2 > 0.0) ?
                        clamp(rtol_gm * sqrt(norm_mer2 / norm_gm2), 1.0e-9, cfg.solver.gmres_tol) : rtol_gm
                    gres = gmres_solve!(nk.δ, nk, st, old, sc_it, cfg, bc, L, dt, θ, ω_gmres;
                                        row_mer = row_jmax, precond_scale = p_scale, row_precond_scale = r_scale,
                                        rtol_override = rtol_gm_eff,
                                        u_grid_prescribed, eos_nuc_pre)
                    if !gres.ok
                        return (converged = false, niters = it, dmax = Inf, trueres = trueres, ncauchy = ncauchy)
                    end
                end
                if used_reuse && (gres.relres > rtol_gm_eff || (cross_stage_band && gres.iters > 14))
                    continue
                end
                gmres_it = gres.iters
            else
                has_fm = any(nk.floor_mask)
                @inbounds for i in 1:n
                    nk.w[i] = (has_fm && nk.floor_mask[i]) ? 0.0 : -nk.R0[i]
                end
                solve!(nk.δ, nk.penta, nk.w)
                if has_fm
                    @inbounds for i in 1:n
                        nk.floor_mask[i] && (nk.δ[i] = 0.0)
                    end
                end
                if !all(isfinite, nk.δ)
                    return (converged = false, niters = it, dmax = Inf, trueres = trueres, ncauchy = ncauchy)
                end
                gmres_it = 1
            end

            if L.iw > 0 && cfg.convection.enabled && cfg.convection.fb_eps == 0.0
                @inbounds for j in 1:(st.nz + 1)
                    idx_w = (j - 1) * L.neqn + L.iw
                    if st.w[j] == 0.0 && nk.R0[idx_w] == 0.0 &&
                       (j == 1 || j == st.nz + 1 ||
                        (!used_reuse && nk.E[3][L.iw, L.id, j] == 0.0 && nk.E[3][L.iw, L.it, j] == 0.0) ||
                        (used_reuse && w_reg_prev[j] == UInt8(0)))
                        nk.δ[idx_w] = 0.0
                    end
                end
            end

            # Save raw linear step in `nk.gdir` (unused until any Cauchy fallback after line search): if the first
            # 3 `_linear_to_posmap_step` trials reject (e.g. when `δ_raw ∈ (-9, -0.9)` maps to `δ_pm ≈ -9000` and
            # distorts small-α slopes), trials `4..12` fall back to `posmap(α * δ_raw)` with exact tangent `δ_raw`.
            copyto!(nk.gdir, nk.δ)
            has_ny_pm = L.ny > 0 && st.nnuc == L.ny
            did_pm_remap = false
            if L.ng > 0 || has_ny_pm
                @inbounds for k in 1:st.nz
                    off = (k - 1) * L.neqn
                    for g in 1:L.ng
                        idx = off + L.iE0 + 2 * g - 1
                        if !nk.floor_mask[idx] && (L.ns == 0 || nk.δ[idx] < -0.5)
                            d_old = nk.δ[idx]
                            d_new = _linear_to_posmap_step(d_old)
                            nk.δ[idx] = d_new
                            d_new != d_old && (did_pm_remap = true)
                        end
                    end
                    if has_ny_pm
                        for yi in 1:L.ny
                            idx = off + L.iy0 + yi
                            if !nk.floor_mask[idx]
                                d_old = nk.δ[idx]
                                d_new = _linear_to_posmap_step(d_old)
                                nk.δ[idx] = d_new
                                d_new != d_old && (did_pm_remap = true)
                            end
                        end
                    end
                end
            end

            dmax, dmax_exp = _measure_step_dmax(st, nk.δ, w_row, L, trace_x_weight, 1.0, sc_it; θdt = θ * dt)
            if !isfinite(dmax) || !isfinite(dmax_exp)
                used_reuse && continue
                return (converged = false, niters = it, dmax = Inf, trueres = trueres, ncauchy = ncauchy)
            end
            if used_reuse
                max_raw_reuse = 0.0
                @inbounds for i in 1:n
                    if !nk.floor_mask[i]
                        ai = max(w_row[i] * abs(nk.δ[i]), 0.1 * abs(nk.δ[i]))
                        ai > max_raw_reuse && (max_raw_reuse = ai)
                    end
                end
                if max_raw_reuse > 2.0
                    continue
                end
            end

            merit0 = 0.0
            @inbounds for i in 1:n
                s = row_mer[i]
                r_sc = w_row[i] * (s > 0.0 ? nk.R0[i] / s : nk.R0[i])
                merit0 += r_sc * r_sc
            end
            merit0 = sqrt(merit0)

            # (1) Newton direction, Armijo backtracking (12 trials on fresh band; strict α = 1 contraction on reused band).
            # `_linear_to_posmap_step` is exact at `α = 1.0` (`q₀ posmap(δ_pm) = q₀(1 + δ_raw)`), whereas for any damped
            # step `α < 1.0` (`dmax_exp > 4` or `tr_ls >= 2`) restoring `nk.gdir` preserves the exact Jacobian tangent
            # `d/dα R(x ⊕ α δ)|_{α=0} = -R0` (keeping `E_g` and `T⁴` synchronized during radiative LTE backtracking).
            α = min(1.0, 4.0 / max(dmax_exp, 4.0))
            if used_reuse && α < 1.0
                continue
            end
            if α < 1.0
                copyto!(nk.δ, nk.gdir)
                did_pm_remap = false
            end
            n_ls = used_reuse ? 1 : 12
            noise_flr  = max(1.0e-4 * tol, 1.0e-12 * max(1.0, merit0))
            polish_flr = max(2.50 * tol, 1.0e-10)
            α_last = α
            merit_last = Inf
            max_g = 0.0
            if !used_reuse
                @inbounds for i in 1:n
                    if !nk.floor_mask[i]
                        ag = w_row[i] * abs(nk.gdir[i])
                        ag > max_g && (max_g = ag)
                    end
                end
            end
            n_ls_tot = if used_reuse
                n_ls
            elseif merit0 <= noise_flr && max_g <= 1.5 && prev_alpha < 0.125
                6
            elseif max_g > 1.5 || merit0 < 1.0e-2
                18
            else
                n_ls
            end
            tried_raw_alpha1 = false
            tried_ynuc_polish = false
            tr_ls = 1
            has_crumb_shut_w = false
            st_crumb = st_try
            R_crumb = Float64[]
            δ_crumb = Float64[]
            gdir_crumb = Float64[]
            while tr_ls <= n_ls_tot
                if tr_ls == 13 && max_g > 2.0 / α
                    α = 2.0 / max_g
                end
                ls_thr = used_reuse ? (0.5 * merit0) : ((1.0 - 1e-4 * α) * merit0)
                merit1 = _trial_merit!(st_try, st, nk, δ_zero, sc_it, old, cfg, bc, L, dt, θ,
                                       α, underflow_guard, u_grid_prescribed, tpre_it, row_mer, w_row)
                α_last = α
                merit_last = merit1
                polish_ok = (tr_ls == 1) && (dmax < 0.5 * prev_polish_dmax) &&
                            ((dmax <= 1.0e-2 && merit0 <= polish_flr && merit1 <= 2.0 * polish_flr) ||
                             (dmax <= 0.25   && merit0 <= noise_flr  && merit1 <= 2.0 * noise_flr))
                if !used_reuse && tr_ls <= 6 && !tried_ynuc_polish && (!did_pm_remap || tried_raw_alpha1) &&
                   !(isfinite(merit1) && (merit1 <= ls_thr || polish_ok || (merit0 > noise_flr && merit1 <= noise_flr) || dmax <= tol)) &&
                   isfinite(merit1) && has_ny_pm && cfg.microphysics.include_nucnet && α > 0.0
                    m2_other = 0.0
                    @inbounds for kb in 1:nk.nb
                        r0 = (kb - 1) * L.neqn
                        for eq in 1:L.neqn
                            (kb <= st.nz && eq > L.iy0 && eq <= L.iy0 + L.ny) && continue
                            idx = r0 + eq
                            s = row_mer[idx]
                            r_sc = w_row[idx] * (s > 0.0 ? nk.R_try[idx] / s : nk.R_try[idx])
                            m2_other += r_sc * r_sc
                        end
                    end
                    if sqrt(m2_other) <= ls_thr
                        tried_ynuc_polish = true
                        if polish_ynuc_at_trial!(st_try, old, cfg, bc, L, dt, θ, ω_mer; underflow_guard)
                            ok_pol = try
                                residual!(nk.R_try, δ_zero, st_try, old, sc_it, cfg, bc, L, dt, θ;
                                          u_grid_prescribed, eos_nuc_pre = tpre_it)
                                all(isfinite, nk.R_try)
                            catch e
                                e isa EOSConvergenceError ? false : rethrow()
                            end
                            if ok_pol
                                m2_pol = 0.0
                                @inbounds for i in 1:n
                                    s = row_mer[i]
                                    r_sc = w_row[i] * (s > 0.0 ? nk.R_try[i] / s : nk.R_try[i])
                                    m2_pol += r_sc * r_sc
                                end
                                merit_pol = sqrt(m2_pol)
                                if isfinite(merit_pol) && merit_pol <= ls_thr
                                    @inbounds for k in 1:st.nz
                                        off = (k - 1) * L.neqn
                                        for yi in 1:L.ny
                                            y0 = max(st.Y_nuc[yi, k], underflow_guard, 1.0e-300)
                                            y1 = max(st_try.Y_nuc[yi, k], underflow_guard, 1.0e-300)
                                            nk.δ[off + L.iy0 + yi] = _posmap_inv(clamp(y1 / y0, 1.0e-100, 1.0e100)) / α
                                        end
                                    end
                                    merit1 = merit_pol
                                    merit_last = merit_pol
                                    did_ynuc_polish = true
                                end
                            end
                        end
                    end
                end
                if isfinite(merit1) && (merit1 <= ls_thr || (!used_reuse && (polish_ok || (merit0 > noise_flr && merit1 <= noise_flr) || dmax <= tol)))
                    if !used_reuse && !(merit1 <= ls_thr) && polish_ok
                        prev_polish_dmax = dmax
                    end
                    dmax_acc, _, dmax_qs_acc = _measure_step_dmax(st, nk.δ, w_row, L, trace_x_weight, α, sc_it; θdt = θ * dt)
                    if !used_reuse && α < 0.125 && cfg.solver.use_krylov && L.iw > 0 &&
                       cfg.convection.enabled && cfg.convection.fb_eps == 0.0
                        @inbounds for j in 2:st.nz
                            idx_w = (j - 1) * L.neqn + L.iw
                            if !nk.floor_mask[idx_w] && st.w[j] <= 0.0 &&
                               (nk.E[3][L.iw, L.id, j] != 0.0 || nk.E[3][L.iw, L.it, j] != 0.0) &&
                               nk.gdir[idx_w] < -1.0e-11
                                has_crumb_shut_w = true
                                break
                            end
                        end
                    end
                    if has_crumb_shut_w
                        st_crumb = copy(st_try)
                        R_crumb = copy(nk.R_try)
                        δ_crumb = copy(nk.δ)
                        gdir_crumb = copy(nk.gdir)
                    else
                        copyto!(st, st_try)
                    end
                    accepted = true
                    α_acc = α
                    merit1_acc = merit1
                    if used_reuse
                        reuse_cnt += 1
                        nk.n_band_reuse += 1
                        if cross_stage_band && it == 1
                            nk.used_cross_stage_step = true
                        end
                    end
                    break
                end
                if tr_ls == 1 && !used_reuse && did_pm_remap && !tried_raw_alpha1
                    copyto!(nk.δ, nk.gdir)
                    did_pm_remap = false
                    tried_raw_alpha1 = true
                    continue
                end
                did_pm_remap && (copyto!(nk.δ, nk.gdir); did_pm_remap = false)
                α *= 0.5
                tr_ls += 1
            end
            # Active-set feasible tangent re-solve for shutting-off `fb_eps == 0` TDC interfaces (`st.w <= 0` receiving
            # `δ_w < 0` on `(1, 2)` branch, where `_trial_merit!` clamping `w >= w_min` invalidates `∂D_if/∂w * δ_w` and
            # `∂F_tdc/∂w * δ_w`): runs ONLY if the unconstrained step rejected Armijo or was crushed to a tiny crumb
            # `α_acc < 0.125` on a fresh band, so waking faces (`gdir > 0`) are never gagged!
            if (!accepted || has_crumb_shut_w) && !used_reuse && cfg.solver.use_krylov && L.iw > 0 &&
               cfg.convection.enabled && cfg.convection.fb_eps == 0.0
                has_shut_w = false
                @inbounds for j in 2:st.nz
                    idx_w = (j - 1) * L.neqn + L.iw
                    if !nk.floor_mask[idx_w] && st.w[j] <= 0.0 &&
                       (nk.E[3][L.iw, L.id, j] != 0.0 || nk.E[3][L.iw, L.it, j] != 0.0) &&
                       nk.gdir[idx_w] < -1.0e-11
                        nk.floor_mask[idx_w] = true
                        has_shut_w = true
                    end
                end
                shut_improved = false
                if has_shut_w
                    E_bak = ntuple(o -> copy(nk.E[o]), 5)
                    fm_bak = copy(nk.floor_mask_saved)
                    _decouple_floor_mask_band!(nk, L)
                    if factorize!(nk.penta, nk.E)
                        copyto!(nk.floor_mask_saved, nk.floor_mask)
                        ω_gmres = nk.ωg
                        norm_mer2 = 0.0
                        norm_gm2  = 0.0
                        @inbounds for i in 1:n
                            if !nk.floor_mask[i]
                                ri = nk.R0[i]
                                rm = ω_mer[i] * ri
                                rg = ω_gmres[i] * ri
                                norm_mer2 += rm * rm
                                norm_gm2  += rg * rg
                            end
                        end
                        rtol_gm = if trueres < 1.0e-2
                            min(cfg.solver.gmres_tol, clamp(0.05 * trueres, 1.0e-9, cfg.solver.gmres_tol))
                        else
                            cfg.solver.gmres_tol
                        end
                        rtol_gm_eff = (norm_gm2 > norm_mer2 && norm_gm2 > 0.0) ?
                            clamp(rtol_gm * sqrt(norm_mer2 / norm_gm2), 1.0e-9, cfg.solver.gmres_tol) : rtol_gm
                        gres = gmres_solve!(nk.δ, nk, st, old, sc_it, cfg, bc, L, dt, θ, ω_gmres;
                                            row_mer = row_jmax, precond_scale = p_scale, row_precond_scale = r_scale,
                                            rtol_override = rtol_gm_eff,
                                            u_grid_prescribed, eos_nuc_pre)
                        if gres.ok
                            gmres_it += gres.iters
                            if L.iw > 0 && cfg.convection.enabled && cfg.convection.fb_eps == 0.0
                                @inbounds for j in 1:(st.nz + 1)
                                    idx_w = (j - 1) * L.neqn + L.iw
                                    if st.w[j] == 0.0 && nk.R0[idx_w] == 0.0 &&
                                       (j == 1 || j == st.nz + 1 ||
                                        (nk.E[3][L.iw, L.id, j] == 0.0 && nk.E[3][L.iw, L.it, j] == 0.0))
                                        nk.δ[idx_w] = 0.0
                                    end
                                end
                            end
                            copyto!(nk.gdir, nk.δ)
                            did_pm_shut = false
                            if L.ng > 0 || has_ny_pm
                                @inbounds for k in 1:st.nz
                                    off = (k - 1) * L.neqn
                                    for g in 1:L.ng
                                        idx = off + L.iE0 + 2 * g - 1
                                        if !nk.floor_mask[idx] && (L.ns == 0 || nk.δ[idx] < -0.5)
                                            d_old = nk.δ[idx]
                                            d_new = _linear_to_posmap_step(d_old)
                                            nk.δ[idx] = d_new
                                            d_new != d_old && (did_pm_shut = true)
                                        end
                                    end
                                    if has_ny_pm
                                        for yi in 1:L.ny
                                            idx = off + L.iy0 + yi
                                            if !nk.floor_mask[idx]
                                                d_old = nk.δ[idx]
                                                d_new = _linear_to_posmap_step(d_old)
                                                nk.δ[idx] = d_new
                                                d_new != d_old && (did_pm_shut = true)
                                            end
                                        end
                                    end
                                end
                            end
                            dmax_s, dmax_exp_s = _measure_step_dmax(st, nk.δ, w_row, L, trace_x_weight, 1.0, sc_it; θdt = θ * dt)
                            if isfinite(dmax_s) && isfinite(dmax_exp_s)
                                dmax = dmax_s; dmax_exp = dmax_exp_s
                                α = min(1.0, 4.0 / max(dmax_exp, 4.0))
                                if α < 1.0
                                    copyto!(nk.δ, nk.gdir)
                                    did_pm_shut = false
                                end
                                tried_raw_s = false
                                tr_s = 1
                                while tr_s <= 12
                                    ls_thr = has_crumb_shut_w ? min((1.0 - 1e-4 * α) * merit0, merit1_acc) : ((1.0 - 1e-4 * α) * merit0)
                                    merit1 = _trial_merit!(st_try, st, nk, δ_zero, sc_it, old, cfg, bc, L, dt, θ,
                                                           α, underflow_guard, u_grid_prescribed, tpre_it, row_mer, w_row)
                                    if !has_crumb_shut_w
                                        α_last = α
                                        merit_last = merit1
                                    end
                                    polish_ok = !has_crumb_shut_w && (tr_s == 1) && (dmax < 0.5 * prev_polish_dmax) &&
                                                ((dmax <= 1.0e-2 && merit0 <= polish_flr && merit1 <= 2.0 * polish_flr) ||
                                                 (dmax <= 0.25   && merit0 <= noise_flr  && merit1 <= 2.0 * noise_flr))
                                    if isfinite(merit1) && (merit1 <= ls_thr || polish_ok || (!has_crumb_shut_w && ((merit0 > noise_flr && merit1 <= noise_flr) || dmax <= tol)))
                                        if !(merit1 <= ls_thr) && polish_ok
                                            prev_polish_dmax = dmax
                                        end
                                        dmax_acc, _, dmax_qs_acc = _measure_step_dmax(st, nk.δ, w_row, L, trace_x_weight, α, sc_it; θdt = θ * dt)
                                        copyto!(st, st_try)
                                        accepted = true
                                        shut_improved = true
                                        α_acc = α
                                        merit1_acc = merit1
                                        break
                                    end
                                    if tr_s == 1 && did_pm_shut && !tried_raw_s
                                        copyto!(nk.δ, nk.gdir)
                                        did_pm_shut = false
                                        tried_raw_s = true
                                        continue
                                    end
                                    did_pm_shut && (copyto!(nk.δ, nk.gdir); did_pm_shut = false)
                                    α *= 0.5
                                    tr_s += 1
                                end
                            end
                        end
                    end
                    if !shut_improved
                        for o in 1:5; copyto!(nk.E[o], E_bak[o]); end
                        copyto!(nk.floor_mask, fm_bak)
                        copyto!(nk.floor_mask_saved, fm_bak)
                        if has_crumb_shut_w
                            copyto!(st, st_crumb)
                            copyto!(nk.R_try, R_crumb)
                            copyto!(nk.δ, δ_crumb)
                            copyto!(nk.gdir, gdir_crumb)
                        end
                    end
                elseif has_crumb_shut_w
                    copyto!(st, st_crumb)
                    copyto!(nk.R_try, R_crumb)
                    copyto!(nk.δ, δ_crumb)
                    copyto!(nk.gdir, gdir_crumb)
                end
            end
            # Semismooth active-set FB release (`fb_eps == 0`): when an inactive `(w <= 0, F >= 0)` interface locked on
            # generalized Jacobian `(1, 0)` (`δ_w ≈ 0`) crosses `F = 0` into `F_try < 0` along a genuine descent step on
            # all non-crease rows, accept the small crease-crossing step and reassemble so `it + 1` unlocks `(1, 2)`.
            if !accepted && !used_reuse && L.iw > 0 && cfg.convection.enabled &&
               cfg.convection.fb_eps == 0.0 && n_crease_releases < 3 && isfinite(merit_last)
                n_cr = 0
                m2_nocr = 0.0
                @inbounds for kb in 1:nk.nb
                    r0 = (kb - 1) * nk.neqn
                    idx_w = r0 + L.iw
                    rm_w = max(row_mer[idx_w], 1.0e-300)
                    is_cr_w = (2 <= kb <= st.nz) && (st.w[kb] <= 0.0) &&
                              (row_jmax[idx_w] <= 1.0e-4 * nk.Fjmax[kb]) &&
                              (w_row[idx_w] * abs(nk.R0[idx_w]) <= 1.0e-8 * rm_w) &&
                              (nk.R_try[idx_w] < -1.0e-6 * rm_w)
                    is_cr_w && (n_cr += 1)
                    for eq in 1:nk.neqn
                        (is_cr_w && eq == L.iw) && continue
                        idx = r0 + eq
                        s = row_mer[idx]
                        r_sc = w_row[idx] * (s > 0.0 ? nk.R_try[idx] / s : nk.R_try[idx])
                        m2_nocr += r_sc * r_sc
                    end
                end
                if n_cr > 0 && sqrt(m2_nocr) <= (1.0 - 1.0e-4 * α_last) * merit0 &&
                   merit_last <= max(4.0 * merit0, 1.0e-3)
                    dmax_acc, _, dmax_qs_acc = _measure_step_dmax(st, nk.δ, w_row, L, trace_x_weight, α_last, sc_it; θdt = θ * dt)
                    copyto!(st, st_try)
                    accepted = true
                    did_crease = true
                    n_crease_releases += 1
                    α_acc = α_last
                    merit1_acc = merit_last
                end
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
                    is_frow = L.ng > 0 && i > L.iF0 && i <= L.iF0 + 2 * L.ng && iseven(i - L.iF0)
                    rm_i = row_mer[r0 + i]
                    for j in 1:nk.neqn
                        m_ij = M[i, j, kb]
                        if is_frow && rm_i > 0.0
                            m_ij = clamp(m_ij, -rm_i, rm_i)
                        end
                        gdir[c0 + j] -= (ωi * m_ij) * r_sc
                    end
                end
            end
            if any(nk.floor_mask)
                @inbounds for i in 1:n
                    nk.floor_mask[i] && (gdir[i] = 0.0)
                end
            end
            if L.iw > 0 && cfg.convection.enabled && cfg.convection.fb_eps == 0.0
                @inbounds for j in 1:(st.nz + 1)
                    idx_w = (j - 1) * L.neqn + L.iw
                    if st.w[j] <= 0.0 && nk.R0[idx_w] >= 0.0 &&
                       (j == 1 || j == st.nz + 1 ||
                        (nk.E[3][L.iw, L.id, j] == 0.0 && nk.E[3][L.iw, L.it, j] == 0.0))
                        gdir[idx_w] = 0.0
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
                dmax, _ = _measure_step_dmax(st, nk.δ, w_row, L, trace_x_weight, 1.0, sc_it)
                α = 1.0
                Psi0 = 0.5 * merit0^2
                for _ in 1:12
                    merit1 = _trial_merit!(st_try, st, nk, δ_zero, sc_it, old, cfg, bc, L, dt, θ,
                                           α, underflow_guard, u_grid_prescribed, tpre_it, row_mer, w_row)
                    if isfinite(merit1) && 0.5 * merit1^2 <= Psi0 + 1e-4 * α * tc * slope
                        dmax_acc, _ = _measure_step_dmax(st, nk.δ, w_row, L, trace_x_weight, α, sc_it)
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
            if trueres <= max(0.5 * tol, 1.0e-10)
                w_ok = true
                if L.iw > 0 && cfg.convection.enabled
                    tol_w_rel = max(10.0 * tol, 1.0e-8)
                    @inbounds for j in 1:nk.nb
                        if st.w[j] < -tol_w_rel * sc_it.s_w[j]
                            w_ok = false
                            break
                        end
                    end
                end
                if w_ok
                    return (converged = true, niters = it, dmax = min(dmax, prev_dmax), trueres = trueres, ncauchy = ncauchy)
                end
            end
            return (converged = false, niters = it, dmax = dmax, trueres = trueres, ncauchy = ncauchy)
        end
        if use_lcache
            warm_pre, trial_pre_cur = trial_pre_cur, (eos_nuc_pre::LRespCache)
        end

        prev_prev_dmax    = (it == 1) ? Inf : prev_dmax
        prev_prev_dmax_qs = (it == 1) ? Inf : prev_dmax_qs
        prev_alpha        = α_acc
        prev_dmax         = dmax_acc
        prev_dmax_qs      = isfinite(dmax_qs_acc) ? dmax_qs_acc : dmax_acc
        prev_merit_ratio  = merit1_acc / max(merit0, 1.0e-300)
        prev_merit1       = merit1_acc
        prev_gmres_iters  = gmres_it
        force_reassemble  = did_cauchy || did_crease || did_ynuc_polish
        if did_cauchy && dmax_acc < 1.0e-9 && trueres > max(10.0 * tol, 1.0e-7)
            n_stag_cauchy += 1
            if n_stag_cauchy >= 2
                return (converged = false, niters = it, dmax = dmax_acc, trueres = trueres, ncauchy = ncauchy)
            end
        else
            n_stag_cauchy = 0
        end

        # `nk.R_try` already holds the exact residual at the accepted `st` (`δ = 0`, independent of `sc`).
        # Never declare step-size convergence (`dmax_acc <= tol`) on a Cauchy steepest-descent fallback or
        # tiny FB crease-release step unless the full undiluted residual norm itself is `<= max(0.5 * tol, 1e-10)`.
        is_rescue_step = did_cauchy || did_crease
        step_conv = (!is_rescue_step && dmax_acc <= tol)
        qs_conv   = (!is_rescue_step && it >= 2 && dmax_qs_acc <= tol && merit1_acc <= max(2.0 * tol, 1.0e-9))
        res_conv  = (is_rescue_step && merit1_acc <= max(2.0 * tol, 1.0e-9))
        if step_conv || qs_conv || res_conv
            w_fin = _row_weights(st, L, trace_x_weight)
            tr_f = 0.0
            @inbounds for idx in 1:n
                s = row_mer[idx]
                v = (s > 0.0 ? abs(nk.R_try[idx]) / s : abs(nk.R_try[idx])) * w_fin[idx]
                v > tr_f && (tr_f = v)
            end
            tr_cap = step_conv ? max(10.0 * tol, 1.0e-8) :
                     (qs_conv  ? max(0.25 * tol, 1.0e-12) : max(0.5 * tol, 1.0e-10))
            if tr_f <= tr_cap
                w_ok = true
                if L.iw > 0 && cfg.convection.enabled
                    tol_w_rel = max(10.0 * tol, 1.0e-8)
                    @inbounds for j in 1:nk.nb
                        if st.w[j] < -tol_w_rel * sc_it.s_w[j]
                            w_ok = false
                            break
                        end
                    end
                end
                if w_ok
                    return (converged = true, niters = it, dmax = (qs_conv && !step_conv ? dmax_qs_acc : dmax_acc), trueres = tr_f, ncauchy = ncauchy)
                end
            end
            if step_conv
                force_reassemble = true
            end
        end
    end
    return (converged = false, niters = maxit, dmax = (isfinite(prev_dmax) ? prev_dmax : dmax), trueres = trueres, ncauchy = ncauchy)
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
