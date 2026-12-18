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
                            g <= size(st.E_lo,1) && (st.E_lo[g,k] = 0.0)
                            lifted = true
                        end
                    end
                end
            end
        end
        dm_dt = max(old.dm[k], 1.0e-30) / dt
        lifted_x = false
        for s in 1:L.ns
            if st.x_chem[s, k] <= 1.0e-100
                ((s == I_H2 || s == I_HD) && st.x_chem[I_HP, k] > 0.99) && continue
                ((s == I_DP || s == I_HD) && has_ny && L.ny == NNUC_NS && st.Y_nuc[I_D, k] <= 1.0e-12) && continue
                r_x = nk.R0[off + L.ix0 + s]
                if r_x < 0.0
                    dx = (-r_x) / dm_dt
                    if dx > 1.0e-16
                        st.x_chem[s, k] = clamp(dx, 1.0e-15, 1.0e-12)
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

# The predictor includes zero and non-finite outward directions. After GMRES
# only a strictly negative correction can extend the active set.
@inline function _at_floor(q, threshold, d, residual, old_q, weight, scale, cap,
                           predictor, outward)
    if q <= threshold && (outward || (predictor ? d <= 0.0 : d < 0.0))
        return true
    end
    return old_q !== nothing && residual > 0.0 && (outward || d < -2.0) &&
        (old_q <= 0.0 || (weight < 1.0 && (outward || d < -50.0))) &&
        weight * abs(residual) <= cap * (scale > 0.0 ? scale : 1.0)
end

# A tiny fraction has a small Jacobian column in positive coordinates.
# A large positive correction can therefore be the ordinary response to
# net production. Suppressing it because the *old* fraction has little
# weight can keep an ion neutral through a heating front. Leave finite
# production steps to the nonlinear line search. The simplex and true
# floor constraints are checked separately in both callers.
@inline function _hold_weak_species(x, hp, d, residual, old_x, weight, scale, cap,
                                    bad, outward)
    isfinite(d) && d > 0.0 && residual < 0.0 && return false
    draining = residual > 0.0 && (outward || d < -2.0) &&
               (old_x <= 0.0 || (weight < 1.0 && (outward || d < -50.0)))
    extreme = (x > 0.99 || hp > 0.99 || weight <= 1.0e-8) &&
              weight < 1.0 && (bad || abs(d) > 50.0)
    return (draining || extreme) && weight * abs(residual) <= cap * (scale > 0.0 ? scale : 1.0)
end

"""
Post-GMRES active-set check: if any unmasked positive-mapped unknown sitting on `<= 1.01 * underflow_guard`
received a negative Krylov step `nk.δ[idx] < 0` (trying to step into the clamped `underflow_guard` wall),
add it to `nk.floor_mask` and return `true` so the step is re-solved in the exact feasible tangent subspace.
"""
function _augment_active_floor_mask!(nk::NKWorkspace, st::SimState, L::EqLayout, underflow_guard::Float64;
                                     extended_isotopes::Bool = true,
                                     old::Union{Nothing,OldStageData} = nothing,
                                     w_row::Union{Nothing,Vector{Float64}} = nothing,
                                     row_mer::Union{Nothing,Vector{Float64}} = nothing,
                                     tol::Float64 = 0.0,
                                     trueres::Float64 = 0.0)
    underflow_guard > 0.0 || return false
    q_thr = 1.01 * underflow_guard
    c_thr = 1.01 * SIMPLEX_COMP_MIN
    fmask = nk.floor_mask
    has_ny = L.ny > 0 && st.nnuc == L.ny
    has_ext = (old !== nothing) && (w_row !== nothing) && (row_mer !== nothing) && (tol > 0.0)
    res_cap = 0.05 * max(tol, trueres)
    added = false
    @inbounds for k in 1:st.nz
        off = (k - 1) * L.neqn
        for g in 1:L.ng
            idx = off + L.iE0 + 2 * g - 1
            fmask[idx] && continue
            d = nk.δ[idx]
            if _at_floor(st.E[g, k], q_thr, d, nk.R0[idx],
                        has_ext ? old.E_vol[g, k] : nothing, has_ext ? w_row[idx] : 0.0,
                        has_ext ? row_mer[idx] : 0.0, res_cap, false, false)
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
            if (xs <= q_thr && d < 0.0) ||
               (at_ceil && d > 0.0) ||
               (has_ext && _hold_weak_species(xs, st.x_chem[I_HP, k], d, nk.R0[idx],
                    old.x_chem[s, k], w_row[idx], row_mer[idx], res_cap, false, false))
                fmask[idx] = true; added = true
            end
        end
        if has_ny
            for i in 1:L.ny
                idx = off + L.iy0 + i
                fmask[idx] && continue
                d = nk.δ[idx]
                if _at_floor(st.Y_nuc[i, k], q_thr, d, nk.R0[idx],
                        has_ext && extended_isotopes ? old.Y_nuc[i, k] : nothing, has_ext ? w_row[idx] : 0.0,
                        has_ext ? row_mer[idx] : 0.0, res_cap, false, false)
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
                                         extended_isotopes::Bool = true,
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
    c_thr = underflow_guard > 0.0 ? 1.01 * SIMPLEX_COMP_MIN : -1.0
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
                if st.Y_nuc[i, k] <= q_thr || (has_ext && extended_isotopes &&
                        (w_row[off + L.iy0 + i] < 1.0 || old.Y_nuc[i, k] <= 0.0))
                    has_cand = true; break
                end
            end
            has_cand && break
        end
    end
    has_cand || return false

    n = nk.n
    res_cap = 0.05 * max(tol, trueres)
    for pass in 1:3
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
                d_neg = (!isfinite(gd) && nk.R0[idx] > 0.0 && nk.E[3][eq, eq, k] >= 0.0)
                if _at_floor(st.E[g, k], q_thr, gd, nk.R0[idx],
                        has_ext ? old.E_vol[g, k] : nothing, has_ext ? w_row[idx] : 0.0,
                        has_ext ? row_mer[idx] : 0.0, res_cap, true, d_neg)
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
                if (xs <= q_thr && (d_neg || gd <= 0.0)) ||
                   (at_ceil && (d_pos || gd >= 0.0)) ||
                   (has_ext && _hold_weak_species(xs, st.x_chem[I_HP, k], gd, nk.R0[idx],
                        old.x_chem[s, k], w_row[idx], row_mer[idx], res_cap, d_bad, d_neg))
                    fmask[idx] = true; n_proj += 1; n_added += 1
                end
            end
            if has_ny
                for i in 1:L.ny
                    eq = L.iy0 + i; idx = off + eq
                    fmask[idx] && continue
                    gd = nk.gdir[idx]
                    d_neg = (!isfinite(gd) && nk.R0[idx] > 0.0 && nk.E[3][eq, eq, k] >= 0.0)
                    if _at_floor(st.Y_nuc[i, k], q_thr, gd, nk.R0[idx],
                        has_ext && extended_isotopes ? old.Y_nuc[i, k] : nothing, has_ext ? w_row[idx] : 0.0,
                        has_ext ? row_mer[idx] : 0.0, res_cap, true, d_neg)
                        fmask[idx] = true; n_proj += 1; n_added += 1
                    end
                end
            end
        end
        n_added == 0 && break
        _decouple_floor_mask_band!(nk, L)
        if pass < 3
            factorize!(nk.penta, nk.E) || break
        end
    end
    return n_proj > 0
end
