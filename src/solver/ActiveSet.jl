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
`R(st, old) = 0` is 100% unchanged!) out of the deep `<= 1e-16` underflow well whenever the exact stage
residual `nk.R0 < 0` shows active net creation/emission (`Δq_prod > 1e-16`), escaping vanishing `10⁻²⁵⁰`
column/row weights and transient `x_Hep < S_p x_Hepp` slope inversions on shock/ionization/burning fronts.
"""
function _lift_waking_floor_guesses!(st::SimState, old::OldStageData, nk::NKWorkspace,
                                     L::EqLayout, dt::Float64, underflow_guard::Float64;
                                     fresh_band::Bool = true,
                                     spherical::Bool = true)
    underflow_guard > 0.0 || return false
    has_ny = L.ny > 0 && st.nnuc == L.ny
    if !fresh_band
        # On a reused/cross-stage band (`nk.E[3]` already decoupled to `1.0` on `floor_mask` rows),
        # never mutate `st` without the fresh destruction diagonal; only signal `true` if a floor-masked
        # unknown has potential net creation so `attempt = 2` assembles the fresh band and evaluates QSS `diag`.
        @inbounds for k in 1:st.nz
            off = (k - 1) * L.neqn
            if L.ng > 0
                Etot_k = 0.0
                for g in 1:L.ng; Etot_k += st.E[g, k]; end
                escl = max(Etot_k, 1.0e-30)
                dv_dt = max(old.dV[k], 1.0e-30) / dt
                for g in 1:L.ng
                    eq_e = L.iE0 + 2 * g - 1
                    if st.E[g, k] <= 1.0e-100 * escl && nk.floor_mask[off + eq_e] && (-nk.R0[off + eq_e]) > 1.0e-16 * escl * dv_dt
                        return true
                    end
                end
            end
            dm_dt = max(old.dm[k], 1.0e-30) / dt
            for s in 1:L.ns
                xs = st.x_chem[s, k]
                eq_x = L.ix0 + s
                if xs <= 1.0e-16 && nk.floor_mask[off + eq_x]
                    ((s == I_H2 || s == I_HD) && st.x_chem[I_HP, k] > 0.99) && continue
                    ((s == I_DP || s == I_HD) && has_ny && L.ny == NNUC_NS && st.Y_nuc[I_D, k] <= 1.0e-12) && continue
                    if (-nk.R0[off + eq_x]) > max(1.0e-16, 100.0 * xs) * dm_dt
                        return true
                    end
                end
            end
            if has_ny
                for i in 1:L.ny
                    eq_y = L.iy0 + i
                    yk = st.Y_nuc[i, k]
                    if yk <= 1.0e-16 && nk.floor_mask[off + eq_y] && (-nk.R0[off + eq_y]) > max(1.0e-16, 100.0 * yk) * dm_dt
                        return true
                    end
                end
            end
        end
        return false
    end
    lifted = false
    @inbounds for k in 1:st.nz
        off = (k - 1) * L.neqn
        if L.ng > 0
            Etot_k = 0.0
            for g in 1:L.ng; Etot_k += st.E[g, k]; end
            escl = max(Etot_k, 1.0e-30)
            dv_dt = max(old.dV[k], 1.0e-30) / dt
            for g in 1:L.ng
                eq_e = L.iE0 + 2 * g - 1
                r_e  = nk.R0[off + eq_e]
                if r_e < 0.0
                    if st.E[g, k] <= 1.0e-100 * escl
                        dE = (-r_e) / dv_dt
                        if dE > 1.0e-16 * escl
                            st.E[g, k] = clamp(dE, 1.0e-15 * escl, 1.0e-12 * escl)
                            g <= size(st.E_lo, 1) && (st.E_lo[g, k] = 0.0)
                            lifted = true
                        end
                    elseif st.E[g, k] <= 1.0e-18 * escl
                        A_esc  = face_area(st.r[k + 1], spherical)
                        e_dd   = nk.E[3][eq_e, eq_e, k]
                        diag_e = max((st.E[g, k] > 1.0e-290 && e_dd > 0.0) ? (e_dd / st.E[g, k]) : 0.0,
                                     0.25 * A_esc * C_LIGHT)
                        dE     = (-r_e) / max(dv_dt, diag_e)
                        if dE > max(1.0e-18 * escl, 100.0 * st.E[g, k])
                            st.E[g, k] = clamp(dE, 1.0e-18 * escl, 1.0e-12 * escl)
                            g <= size(st.E_lo, 1) && (st.E_lo[g, k] = 0.0)
                            lifted = true
                        end
                    end
                end
            end
        end
        dm_dt = max(old.dm[k], 1.0e-30) / dt
        lifted_x = false
        for s in 1:L.ns
            xs = st.x_chem[s, k]
            s_pair = isodd(s) ? (s + 1) : (s - 1)
            x_pair = s_pair <= L.ns ? st.x_chem[s_pair, k] : 0.0
            xc = max(1.0 - xs - x_pair, 0.0)
            if xs <= 1.0e-16
                ((s == I_H2 || s == I_HD) && st.x_chem[I_HP, k] > 0.99) && continue
                ((s == I_DP || s == I_HD) && has_ny && L.ny == NNUC_NS && st.Y_nuc[I_D, k] <= 1.0e-12) && continue
                eq_s = L.ix0 + s
                r_x  = nk.R0[off + eq_s]
                if r_x < 0.0
                    e_dd   = nk.E[3][eq_s, eq_s, k]
                    diag_x = (xs > 1.0e-100 && e_dd > 0.0) ? (e_dd / xs) : 0.0
                    dx     = (-r_x) / max(dm_dt, diag_x)
                    if dx > max(1.0e-16, 100.0 * xs)
                        x_hi = xs <= 1.0e-100 ? 1.0e-12 : 1.0e-10
                        x_lo = (s == I_HEP && L.ns >= I_HEPP) ? max(1.0e-15, 10.0 * min(st.x_chem[I_HEPP, k], 1.0e-13)) : 1.0e-15
                        st.x_chem[s, k] = clamp(dx, x_lo, x_hi)
                        lifted = true
                        lifted_x = true
                    end
                end
            elseif fresh_band && xs > 0.99 && xs >= x_pair && xc > 0.0 && xc <= 1.0e-9
                eq_s = L.ix0 + s
                r_x  = nk.R0[off + eq_s]
                e_dd = nk.E[3][eq_s, eq_s, k]
                if r_x > 0.0 && e_dd > 0.0
                    diag_xc = e_dd / (xs * xc)
                    dx_rec  = r_x / max(dm_dt, diag_xc)
                    if dx_rec > max(1.0e-7, 100.0 * xc)
                        xc_new = clamp(dx_rec, 1.0e-7, 1.0e-3)
                        st.x_chem[s, k] = max(1.0 - x_pair - xc_new, 0.5)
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
                yk = st.Y_nuc[i, k]
                if yk <= 1.0e-16
                    eq_y = L.iy0 + i
                    r_y  = nk.R0[off + eq_y]
                    if r_y < 0.0
                        e_dd   = nk.E[3][eq_y, eq_y, k]
                        diag_y = (yk > 1.0e-100 && e_dd > 0.0) ? (e_dd / yk) : 0.0
                        dY     = (-r_y) / max(dm_dt, diag_y)
                        if dY > max(1.0e-16, 100.0 * yk)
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
                                     trueres::Float64 = 0.0,
                                     spherical::Bool = true,
                                     angular_group::Int = 0)
    underflow_guard > 0.0 || return false
    q_thr = 1.01 * underflow_guard
    c_thr = 10.0 * SIMPLEX_COMP_WALL
    fmask = nk.floor_mask
    has_ny = L.ny > 0 && st.nnuc == L.ny
    has_ext = (old !== nothing) && (w_row !== nothing) && (row_mer !== nothing) && (tol > 0.0)
    res_cap  = 0.05 * max(tol, trueres)
    res_tol  = 0.05 * tol
    w_tr_cap = min(1.0e-4, res_cap)
    added = false
    @inbounds for k in 1:st.nz
        off = (k - 1) * L.neqn
        A_esc = face_area(st.r[k + 1], spherical)
        for g in 1:L.ng
            eq = L.iE0 + 2 * g - 1; idx = off + eq
            fmask[idx] && continue
            d = nk.δ[idx]
            has_ext_e = has_ext && (g != angular_group)
            rm = has_ext_e ? (row_mer[idx] > 0.0 ? row_mer[idx] : 1.0) : 1.0
            wr = has_ext_e ? w_row[idx] * abs(nk.R0[idx]) : Inf
            e_dd = max(nk.E[3][eq, eq, k], 0.25 * A_esc * C_LIGHT * st.E[g, k])
            can_wake_e = isfinite(d) && d > 0.0 && d <= 1.0e50 && nk.R0[idx] < 0.0 &&
                         (!has_ext_e || (w_row[idx] > 1.0e-150 && !(w_row[idx] <= 1.0e-8 && w_row[idx] * (1.0 + d) <= 1.0e-6))) &&
                         !(e_dd > 0.0 && d > max(50.0, 20.0 * (-nk.R0[idx]) / e_dd))
            if (st.E[g, k] <= q_thr && d < 0.0) ||
               (has_ext_e && !can_wake_e && nk.R0[idx] > 0.0 && d < -2.0 && old.E_vol[g, k] <= 0.0 && wr <= res_tol * rm) ||
               (has_ext_e && !can_wake_e && w_row[idx] <= w_tr_cap && (abs(d) > 50.0 || w_row[idx] <= 1.0e-150) && wr <= res_cap * rm)
                fmask[idx] = true; added = true
            end
        end
        for s in 1:L.ns
            eq = L.ix0 + s; idx = off + eq
            fmask[idx] && continue
            d = nk.δ[idx]
            xs = st.x_chem[s, k]
            s_pair = isodd(s) ? (s + 1) : (s - 1)
            x_pair = s_pair <= L.ns ? st.x_chem[s_pair, k] : 0.0
            is_dom = xs > x_pair || (xs == x_pair && isodd(s))
            rm = has_ext ? (row_mer[idx] > 0.0 ? row_mer[idx] : 1.0) : 1.0
            wr = has_ext ? w_row[idx] * abs(nk.R0[idx]) : Inf
            at_vertex = (1.0 - xs) <= c_thr
            at_edge   = (s_pair <= L.ns && is_dom && (1.0 - xs - x_pair) <= c_thr)
            d_pair    = (s_pair <= L.ns && !fmask[off + L.ix0 + s_pair] && isfinite(nk.δ[off + L.ix0 + s_pair])) ? nk.δ[off + L.ix0 + s_pair] : 0.0
            ceil_push = (at_vertex && isfinite(d) && (d > 0.0)) ||
                        (at_edge && isfinite(d) && (d > 0.0) && (xs * d + x_pair * d_pair > 1.0))
            dead_trace = ((s == I_H2 || s == I_HD) && st.x_chem[I_HP, k] > 0.99) ||
                         ((s == I_DP || s == I_HD) && has_ny && L.ny == NNUC_NS && st.Y_nuc[I_D, k] <= 1.0e-12)
            e_dd = nk.E[3][eq, eq, k]
            qss_wake = nk.R0[idx] < 0.0 && !(e_dd > 0.0 && (-nk.R0[idx]) < 1.0e-2 * e_dd && d > 50.0)
            can_wake = !dead_trace && xs <= 0.9999 && isfinite(d) && d > 0.0 && qss_wake &&
                       !(has_ext && w_row[idx] <= 1.0e-8 && w_row[idx] * (1.0 + d) <= 1.0e-6)
            d_tr_thr = (has_ext && w_row[idx] <= 1.0e-12) ? 5.0 : 50.0
            if (xs <= q_thr && d < 0.0) ||
               ceil_push ||
               (has_ext && !can_wake && nk.R0[idx] > 0.0 && d < -2.0 && old.x_chem[s, k] <= 0.0 && wr <= res_tol * rm) ||
               (has_ext && !can_wake && w_row[idx] <= 1.0e-4 && abs(d) > d_tr_thr && wr <= res_cap * rm)
                fmask[idx] = true; added = true
            end
        end
        if has_ny
            for i in 1:L.ny
                eq = L.iy0 + i; idx = off + eq
                fmask[idx] && continue
                d = nk.δ[idx]
                rm = has_ext ? (row_mer[idx] > 0.0 ? row_mer[idx] : 1.0) : 1.0
                wr = has_ext ? w_row[idx] * abs(nk.R0[idx]) : Inf
                e_dd = nk.E[3][eq, eq, k]
                can_wake_y = isfinite(d) && d > 0.0 && nk.R0[idx] < 0.0 && !(e_dd > 0.0 && (-nk.R0[idx]) < 1.0e-2 * e_dd && d > 50.0)
                dy_tr_thr = (has_ext && w_row[idx] <= 1.0e-12) ? 5.0 : 50.0
                if (st.Y_nuc[i, k] <= q_thr && d < 0.0) ||
                   (has_ext && extended_isotopes && !can_wake_y && nk.R0[idx] > 0.0 && d < -2.0 && old.Y_nuc[i, k] <= 0.0 && wr <= res_tol * rm) ||
                   (has_ext && extended_isotopes && !can_wake_y && w_row[idx] <= 1.0e-4 && abs(d) > dy_tr_thr && wr <= res_cap * rm)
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
their feasible tangent subspace (`δ_i = 0`). Waking-up variables (`z > 0` with `R0 < 0`) remain 100%
unconstrained, and `nk.R0`, `row_mer`, `trueres`, and `merit0` remain completely unmodified.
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
                                         trueres::Float64 = 0.0,
                                         spherical::Bool = true,
                                         angular_group::Int = 0)
    fmask = nk.floor_mask
    fill!(fmask, false)
    n_proj = 0
    has_ext = (old !== nothing) && (w_row !== nothing) && (row_mer !== nothing) && (tol > 0.0)
    if underflow_guard <= 0.0 && !has_ext
        return false
    end
    q_thr = underflow_guard > 0.0 ? 1.01 * underflow_guard : -1.0
    c_thr = underflow_guard > 0.0 ? 10.0 * SIMPLEX_COMP_WALL : -1.0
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
            x_pair = s_pair <= L.ns ? st.x_chem[s_pair, k] : 0.0
            is_dom = xs > x_pair || (xs == x_pair && isodd(s))
            at_ceil = (c_thr > 0.0 && ((1.0 - xs) <= c_thr || (s_pair <= L.ns && is_dom && (1.0 - xs - x_pair) <= c_thr)))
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
    res_cap  = 0.05 * max(tol, trueres)
    res_tol  = 0.05 * tol
    w_tr_cap = min(1.0e-4, res_cap)
    for pass in 1:5
        @inbounds @simd for i in 1:n
            nk.w[i] = fmask[i] ? 0.0 : -nk.R0[i]
        end
        solve!(nk.gdir, nk.penta, nk.w)
        n_added = 0
        @inbounds for k in 1:st.nz
            off = (k - 1) * L.neqn
            A_esc = face_area(st.r[k + 1], spherical)
            for g in 1:L.ng
                eq = L.iE0 + 2 * g - 1; idx = off + eq
                fmask[idx] && continue
                gd = nk.gdir[idx]
                d_bad = !isfinite(gd)
                d_neg = (d_bad && nk.R0[idx] > 0.0 && nk.E[3][eq, eq, k] >= 0.0)
                has_ext_e = has_ext && (g != angular_group)
                rm = has_ext_e ? (row_mer[idx] > 0.0 ? row_mer[idx] : 1.0) : 1.0
                wr = has_ext_e ? w_row[idx] * abs(nk.R0[idx]) : Inf
                e_dd = max(nk.E[3][eq, eq, k], 0.25 * A_esc * C_LIGHT * st.E[g, k])
                can_wake_e = isfinite(gd) && gd > 0.0 && gd <= 1.0e50 && nk.R0[idx] < 0.0 &&
                             (!has_ext_e || (w_row[idx] > 1.0e-150 && !(w_row[idx] <= 1.0e-8 && w_row[idx] * (1.0 + gd) <= 1.0e-6))) &&
                             !(e_dd > 0.0 && gd > max(50.0, 20.0 * (-nk.R0[idx]) / e_dd))
                if (st.E[g, k] <= q_thr && (d_neg || gd <= 0.0)) ||
                   (has_ext_e && !can_wake_e && nk.R0[idx] > 0.0 && (d_neg || gd < -2.0) && old.E_vol[g, k] <= 0.0 && wr <= res_tol * rm) ||
                   (has_ext_e && !can_wake_e && w_row[idx] <= w_tr_cap && (d_bad || abs(gd) > 50.0 || w_row[idx] <= 1.0e-150) && wr <= res_cap * rm)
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
                x_pair = s_pair <= L.ns ? st.x_chem[s_pair, k] : 0.0
                is_dom = xs > x_pair || (xs == x_pair && isodd(s))
                rm = has_ext ? (row_mer[idx] > 0.0 ? row_mer[idx] : 1.0) : 1.0
                wr = has_ext ? w_row[idx] * abs(nk.R0[idx]) : Inf
                at_vertex = (c_thr > 0.0 && (1.0 - xs) <= c_thr)
                at_edge   = (c_thr > 0.0 && s_pair <= L.ns && is_dom && (1.0 - xs - x_pair) <= c_thr)
                gd_pair   = (s_pair <= L.ns && !fmask[off + L.ix0 + s_pair] && isfinite(nk.gdir[off + L.ix0 + s_pair])) ? nk.gdir[off + L.ix0 + s_pair] : 0.0
                ceil_push = (at_vertex && (d_pos || (isfinite(gd) && gd >= 0.0))) ||
                            (at_edge && (d_pos || (isfinite(gd) && gd > 0.0 && (xs * gd + x_pair * gd_pair > 1.0))))
                dead_trace = ((s == I_H2 || s == I_HD) && st.x_chem[I_HP, k] > 0.99) ||
                             ((s == I_DP || s == I_HD) && has_ny && L.ny == NNUC_NS && st.Y_nuc[I_D, k] <= 1.0e-12)
                e_dd = nk.E[3][eq, eq, k]
                qss_wake = nk.R0[idx] < 0.0 && !(e_dd > 0.0 && (-nk.R0[idx]) < 1.0e-2 * e_dd && gd > 50.0)
                can_wake = !dead_trace && xs <= 0.9999 && isfinite(gd) && gd > 0.0 && qss_wake &&
                           !(has_ext && w_row[idx] <= 1.0e-8 && w_row[idx] * (1.0 + gd) <= 1.0e-6)
                gd_tr_thr = (has_ext && w_row[idx] <= 1.0e-12) ? 5.0 : 50.0
                if (xs <= q_thr && (d_neg || gd <= 0.0)) ||
                   ceil_push ||
                   (has_ext && !can_wake && nk.R0[idx] > 0.0 && (d_neg || gd < -2.0) && old.x_chem[s, k] <= 0.0 && wr <= res_tol * rm) ||
                   (has_ext && !can_wake && w_row[idx] <= 1.0e-4 && (d_bad || abs(gd) > gd_tr_thr) && wr <= res_cap * rm)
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
                    e_dd = nk.E[3][eq, eq, k]
                    can_wake_y = isfinite(gd) && gd > 0.0 && nk.R0[idx] < 0.0 && !(e_dd > 0.0 && (-nk.R0[idx]) < 1.0e-2 * e_dd && gd > 50.0)
                    gdy_tr_thr = (has_ext && w_row[idx] <= 1.0e-12) ? 5.0 : 50.0
                    if (st.Y_nuc[i, k] <= q_thr && (d_neg || gd <= 0.0)) ||
                       (has_ext && extended_isotopes && !can_wake_y && nk.R0[idx] > 0.0 && (d_neg || gd < -2.0) && old.Y_nuc[i, k] <= 0.0 && wr <= res_tol * rm) ||
                       (has_ext && extended_isotopes && !can_wake_y && w_row[idx] <= 1.0e-4 && (d_bad || abs(gd) > gdy_tr_thr) && wr <= res_cap * rm)
                        fmask[idx] = true; n_proj += 1; n_added += 1
                    end
                end
            end
        end
        n_added == 0 && break
        _decouple_floor_mask_band!(nk, L)
        factorize!(nk.penta, nk.E; warm = (pass >= 2), fmask = fmask) || break
    end
    return n_proj > 0
end

"""
Lift transient ground-state depletion overshoots (`n_sh[1] == 0` while `net_ion < 0`, i.e. `n_b <= S_p(ρ, T) n_i`
after a density-compression or cooling trial step where `S_p ∝ n_e²` grew faster than the linearized `1 - x_ion`
tangent) back to `1.05 * (α_eff_ne / S_eff)` so `ModelAtom` ground-state photoionization opacity `kap_E` retains
nonzero derivative `∂kap_E / ∂x_chem`. Modifies only the Newton iterate `st` (`old` and `residual!` are untouched).
"""
function _lift_gs_depletion_rws!(st::SimState, old::OldStageData, cfg::TitanConfig,
                                 L::EqLayout, θ::Float64, underflow_guard::Float64)
    (L.ns >= 4 && cfg.microphysics.kinetics == :primordial_coupled && θ > 0.0) || return false
    ny_ws = st.nnuc == NNUC_NS ? NNUC_NS : 0
    rws = _resid_ws(Float64, st.nz, L.ng, L.ns, ny_ws)
    length(rws.cr_trips) == st.nz || return false
    ug = max(underflow_guard, 1.0e-300)
    lifted = false
    @inbounds for k in 1:st.nz
        cr = rws.cr_trips[k]
        cr === nothing && continue
        abs(rws.dn[k] - st.rho[k]) <= 1.0e-12 * max(st.rho[k], 1.0e-300) || continue
        if cr.H.n_sh[1] == 0.0 && cr.H.S_eff > 0.0 && cr.H.net_ion < 0.0 && st.x_chem[I_HP, k] > 0.5
            r_eq  = 1.05 * (cr.H.α_eff_ne / cr.H.S_eff)
            c_req = r_eq / (1.0 + r_eq)
            c_old = max(1.0 - old.x_chem[I_HP, k] - old.x_chem[I_H2, k], 0.0)
            c_cur = max(1.0 - st.x_chem[I_HP, k]  - st.x_chem[I_H2, k], 0.0)
            c_new = _invert_stage_simplex_weight(c_req, c_old, θ, cfg)
            if c_req > 1.0e-7 && c_new > c_cur && c_new < 0.5
                st.x_chem[I_HP, k], st.x_chem[I_H2, k] = _clamp_simplex_pair(1.0 - st.x_chem[I_H2, k] - c_new, st.x_chem[I_H2, k], ug)
                if L.ns >= 6 && st.x_chem[I_DP, k] > 0.5
                    cD_cur = max(1.0 - st.x_chem[I_DP, k] - st.x_chem[I_HD, k], 0.0)
                    if c_new > cD_cur
                        st.x_chem[I_DP, k], st.x_chem[I_HD, k] = _clamp_simplex_pair(1.0 - st.x_chem[I_HD, k] - c_new, st.x_chem[I_HD, k], ug)
                    end
                end
                lifted = true
            end
        end
        if cr.He1.n_sh[1] == 0.0 && cr.He1.S_eff > 0.0 && cr.He1.net_ion < 0.0 && st.x_chem[I_HEPP, k] < 0.99 && rws.xθ[I_HEP, k] > 1.0e-6
            r_eq  = 1.05 * (cr.He1.α_eff_ne / cr.He1.S_eff)
            c_req = r_eq * rws.xθ[I_HEP, k]
            c_old = max(1.0 - old.x_chem[I_HEP, k] - old.x_chem[I_HEPP, k], 0.0)
            c_cur = max(1.0 - st.x_chem[I_HEP, k]  - st.x_chem[I_HEPP, k], 0.0)
            c_new = _invert_stage_simplex_weight(c_req, c_old, θ, cfg)
            if c_req > 1.0e-7 && c_new > c_cur && c_new < 0.5 * st.x_chem[I_HEP, k]
                fac = (1.0 - c_new) / max(1.0 - c_cur, 1.0e-30)
                st.x_chem[I_HEP, k], st.x_chem[I_HEPP, k] = _clamp_simplex_pair(st.x_chem[I_HEP, k] * fac, st.x_chem[I_HEPP, k] * fac, ug)
                lifted = true
            end
        end
        if cr.He2.n_sh[1] == 0.0 && cr.He2.S_eff > 0.0 && cr.He2.net_ion < 0.0 && st.x_chem[I_HEPP, k] > 0.5
            r_eq = 1.05 * (cr.He2.α_eff_ne / cr.He2.S_eff)
            cHe_θ = max(1.0 - rws.xθ[I_HEP, k] - rws.xθ[I_HEPP, k], 0.0)
            xHep_req = (1.0 - cHe_θ) * r_eq / (1.0 + r_eq)
            xHep_new = _invert_stage_simplex_weight(xHep_req, old.x_chem[I_HEP, k], θ, cfg)
            if xHep_req > 1.0e-7 && xHep_new > st.x_chem[I_HEP, k] && xHep_new < 0.5
                dx = xHep_new - st.x_chem[I_HEP, k]
                st.x_chem[I_HEP, k], st.x_chem[I_HEPP, k] = _clamp_simplex_pair(xHep_new, max(st.x_chem[I_HEPP, k] - dx, ug), ug)
                lifted = true
            end
        end
    end
    return lifted
end

@noinline function _balmer_cascade_factor(st::SimState, k::Int, dr_m::Float64, T_m::Float64,
                                          nH_m::Float64, nHe_m::Float64, ne_m::Float64,
                                          g_hi::Int, g_he1::Int, g_he2::Int, sp::Int)::Float64
    T_eff  = max(T_m, 1000.0)
    T4_inv = sqrt(1.0e4 / T_eff)
    if sp == 1
        E_opt  = g_hi >= 3 ? max(st.E[2, k], 0.0) : 0.0
        E_lw   = g_hi >= 4 ? max(st.E[3, k], 0.0) : 0.0
        cH_bl  = max(1.0 - st.x_chem[I_HP, k] - st.x_chem[I_H2, k], 5.0e-6)
        τ_lya  = 1.04e-13 * T4_inv * (cH_bl * nH_m * max(dr_m, 0.0))
        R_down = 2.06 + 4.70e8 / (1.0 + 3.0 * τ_lya)
        Γ_up   = 1.53e4 * E_opt + 3.02e2 * E_lw + 1.2e-7 * exp(-39455.0 / max(T_eff, 2000.0)) * ne_m
        return clamp(R_down / max(R_down + Γ_up, 1.0e-30), 1.0e-4, 1.0)
    elseif sp == 2
        E_opt  = g_hi >= 3 ? max(st.E[2, k], 0.0) : 0.0
        E_lw   = g_hi >= 4 ? max(st.E[3, k], 0.0) : 0.0
        E_lyc  = g_he1 > g_hi ? max(st.E[g_hi, k], 0.0) : 0.0
        cHe_bl = max(1.0 - st.x_chem[I_HEP, k] - st.x_chem[I_HEPP, k], 5.0e-6)
        τ_584  = 1.15e-13 * T4_inv * (cHe_bl * nHe_m * max(dr_m, 0.0))
        R_down = 12.8 + 4.50e8 / (1.0 + 3.0 * τ_584)
        Γ_up   = 9.0e3 * E_opt + 1.2e3 * E_lw + 4.0e2 * E_lyc + 8.0e-8 * exp(-48740.0 / max(T_eff, 2000.0)) * ne_m
        return clamp(R_down / max(R_down + Γ_up, 1.0e-30), 1.0e-4, 1.0)
    else
        E_lyc   = max(st.E[g_hi, k], 0.0)
        E_he1   = g_he2 > g_he1 ? max(st.E[g_he1, k], 0.0) : 0.0
        cHe2_bl = max(st.x_chem[I_HEP, k], 5.0e-6)
        τ_304   = 5.2e-14 * T4_inv * (cHe2_bl * nHe_m * max(dr_m, 0.0))
        R_down  = 131.8 + 7.52e9 / (1.0 + 3.0 * τ_304)
        Γ_up    = 4.2e2 * E_lyc + 1.1e2 * E_he1
        return clamp(R_down / max(R_down + Γ_up, 1.0e-30), 1.0e-4, 1.0)
    end
end

@noinline function _bleach_photon_supply(st::SimState, cfg::TitanConfig, L::EqLayout,
                                         k::Int, X_k::Float64, Y_k::Float64,
                                         g_hi::Int, g_he1::Int, g_he2::Int,
                                         h_in_ion::Bool, he_in_ion::Bool, he2_in_ion::Bool)::NTuple{4,Float64}
    edges = cfg.radiation.edges_ev
    sph   = is_spherical(cfg.mesh)
    j_cav_lo = k
    @inbounds while j_cav_lo > 2 && st.x_chem[I_HP, j_cav_lo - 1] > 0.99 &&
                    st.rho[j_cav_lo - 1] * (st.r[j_cav_lo] - st.r[j_cav_lo - 1]) < 1.0
        j_cav_lo -= 1
    end
    Ndot_in_H   = 0.0
    Ndot_in_He  = 0.0
    Ndot_in_He2 = 0.0
    f_rt_H_m1   = 1.0
    jm_rt       = (h_in_ion && k >= 3 && @inbounds(st.x_chem[I_HP, k - 2]) > 0.95) ? (k - 2) : 0
    @inbounds if jm_rt >= 1
        L_hi_m1 = face_area(st.r[jm_rt],     sph) * st.F[g_hi, jm_rt]
        L_hi_k  = face_area(st.r[jm_rt + 1], sph) * st.F[g_hi, jm_rt + 1]
        if L_hi_m1 > 0.0 && L_hi_k > 0.02 * L_hi_m1 && L_hi_m1 > L_hi_k
            elo_h  = g_hi == 1 ? 13.6 : max(edges[g_hi - 1], 13.6)
            ehi_h  = g_hi == L.ng ? 1.5 * elo_h : max(edges[g_hi], elo_h)
            hnu_h  = sqrt(elo_h * ehi_h) * EV_ERG
            dV_m1r = zone_volume(st.r[jm_rt], st.r[jm_rt + 1], sph)
            T_m4r  = clamp(st.T[jm_rt], 6.0e3, 6.0e4) / 1.0e4
            nHm1r  = st.rho[jm_rt] * X_k / M_H
            nHem1r = st.rho[jm_rt] * Y_k / M_HE
            nem1r  = nHm1r + (1.0 + st.x_chem[I_HEPP, jm_rt]) * nHem1r
            rec_nb = 2.59e-13 * (T_m4r ^ (-0.80)) * nHm1r * nem1r * dV_m1r
            if rec_nb > 0.0
                f_rt_H_m1 = clamp(((L_hi_m1 - L_hi_k) / hnu_h) / rec_nb, 1.0e-4, 1.0)
            end
        end
    end
    @inbounds for g in g_hi:L.ng
        elo_g = g == 1 ? 13.6 : max(edges[g - 1], 13.6)
        ehi_g = g == L.ng ? 1.5 * elo_g : max(edges[g], elo_g)
        hnu_g = sqrt(elo_g * ehi_g) * EV_ERG
        sp_g  = g >= g_he2 ? 3 : (g >= g_he1 ? 2 : 1)
        nd_ub = 0.0
        for jc in j_cav_lo:k
            (g >= g_he2 && jc < k && st.x_chem[I_HEPP, jc] < 0.90) && continue
            (g >= g_he1 && g < g_he2 && jc < k && (st.x_chem[I_HEP, jc] + st.x_chem[I_HEPP, jc]) < 0.90) && continue
            L_jc = face_area(st.r[jc], sph) * st.F[g, jc]
            L_jc > 0.0 || continue
            nd_jc = L_jc / hnu_g
            if jc < k
                for jm in jc:(k - 1)
                    dr_jm = st.r[jm + 1] - st.r[jm]
                    dVm   = zone_volume(st.r[jm], st.r[jm + 1], sph)
                    T_m4  = clamp(st.T[jm], 6.0e3, 6.0e4) / 1.0e4
                    nHm   = st.rho[jm] * X_k / M_H
                    nHem  = st.rho[jm] * Y_k / M_HE
                    nem   = nHm + (1.0 + st.x_chem[I_HEPP, jm]) * nHem
                    fc_m  = _balmer_cascade_factor(st, jm, dr_jm, st.T[jm], nHm, nHem, nem, g_hi, g_he1, g_he2, sp_g)
                    rec_m = fc_m * (g >= g_he2 ? (1.54e-12 * (T_m4 ^ (-0.80)) * nHem * nem * dVm) :
                                   (g >= g_he1 ? (2.72e-13 * (T_m4 ^ (-0.78)) * nHem * nem * dVm) :
                                                 (2.59e-13 * (T_m4 ^ (-0.80)) * nHm  * nem * dVm)))
                    nd_jc -= rec_m
                end
            end
            nd_jc > nd_ub && (nd_ub = nd_jc)
        end
        if h_in_ion && (g < g_he1 || (g < g_he2 ? he_in_ion : he2_in_ion))
            L_adj = 0.95 * face_area(st.r[k - 1], sph) * st.F[g, k - 1]
            if L_adj > 0.0
                dr_m1 = st.r[k] - st.r[k - 1]
                dV_m1 = zone_volume(st.r[k - 1], st.r[k], sph)
                T_m4  = clamp(st.T[k - 1], 6.0e3, 6.0e4) / 1.0e4
                nHm1  = st.rho[k - 1] * X_k / M_H
                nHem1 = st.rho[k - 1] * Y_k / M_HE
                nem1  = nHm1 + (1.0 + st.x_chem[I_HEPP, k - 1]) * nHem1
                fc_m1 = _balmer_cascade_factor(st, k - 1, dr_m1, st.T[k - 1], nHm1, nHem1, nem1, g_hi, g_he1, g_he2, sp_g)
                sp_g == 1 && (fc_m1 = min(fc_m1, max(1.1 * f_rt_H_m1, 1.0e-4)))
                rec1  = fc_m1 * (g >= g_he2 ? (1.54e-12 * (T_m4 ^ (-0.80)) * nHem1 * nem1 * dV_m1) :
                                (g >= g_he1 ? (2.72e-13 * (T_m4 ^ (-0.78)) * nHem1 * nem1 * dV_m1) :
                                              (2.59e-13 * (T_m4 ^ (-0.80)) * nHm1  * nem1 * dV_m1)))
                nd_adj = L_adj / hnu_g - rec1
                nd_adj > nd_ub && (nd_ub = nd_adj)
            end
        end
        nd_ub > 0.0 || continue
        Ndot_in_H += nd_ub
        g >= g_he1 && (Ndot_in_He  += nd_ub)
        g >= g_he2 && (Ndot_in_He2 += nd_ub)
    end
    return (Ndot_in_H, Ndot_in_He, Ndot_in_He2, f_rt_H_m1)
end

@noinline function _lift_bleaching_ifront_scan!(st::SimState, old::OldStageData, nk::NKWorkspace, cfg::TitanConfig,
                                                L::EqLayout, dt::Float64, θ::Float64, underflow_guard::Float64,
                                                rho_outer_bc::Float64,
                                                row_mer::Union{Nothing,Vector{Float64}},
                                                w_row::Union{Nothing,Vector{Float64}},
                                                bleach_lifted_mask::Union{Nothing,Vector{UInt8}},
                                                lifted_h_zones::Vector{Int},
                                                cH_pre_lift::Vector{Float64},
                                                he1_also_lifted::Vector{Bool},
                                                rate_H_adv_zs::Vector{Float64},
                                                rate_out_adv_zs::Vector{Float64},
                                                lifted_he_zones::Vector{Tuple{Int,Bool,Float64,Float64,Float64}})
    edges = cfg.radiation.edges_ev
    g_lw  = L.ng == 1 ? 1 : clamp(searchsortedlast(edges, 12.0) + 1, 1, L.ng)
    g_hi  = L.ng == 1 ? 1 : clamp(searchsortedlast(edges, 15.0) + 1, 1, L.ng)
    g_he1 = L.ng == 1 ? 1 : clamp(searchsortedlast(edges, 30.0) + 1, 1, L.ng)
    g_he2 = L.ng == 1 ? 1 : clamp(searchsortedlast(edges, 60.0) + 1, 1, L.ng)
    ug    = max(underflow_guard, 1.0e-300)
    sph   = is_spherical(cfg.mesh)
    dt_s  = max(dt, 1.0e-30)
    has_nuc = L.ny == NNUC_NS && st.nnuc == NNUC_NS
    rws     = _resid_ws(Float64, st.nz, L.ng, L.ns, has_nuc ? NNUC_NS : 0)
    has_rws = length(rws.cr_trips) == st.nz
    lifted    = false
    fold_seen = false
    st_pre_lift::Union{Nothing,SimState} = nothing
    @inbounds for k in 2:st.nz
        h_ion_already = st.x_chem[I_HP, k - 1] > 0.99 && (1.0 - st.x_chem[I_HP, k] - st.x_chem[I_H2, k]) <= 2.0e-2
        t_cap = h_ion_already ? 6.5e4 : 3.5e4
        dr_k  = st.r[k + 1] - st.r[k]
        (st.T[k] < t_cap && dr_k > 0.0 && st.rho[k] * dr_k < 25.0) || continue
        off     = (k - 1) * L.neqn
        eq_eh   = L.iE0 + 2 * g_hi  - 1
        eq_ehe  = L.iE0 + 2 * g_he1 - 1
        eq_ehe2 = L.iE0 + 2 * g_he2 - 1
        d_eh    = nk.gdir[off + eq_eh]
        d_xh    = nk.gdir[off + L.ix0 + I_HP]
        d_ehe   = nk.gdir[off + eq_ehe]
        d_xhe   = nk.gdir[off + L.ix0 + I_HEP]
        d_ehe2  = nk.gdir[off + eq_ehe2]
        d_xhe2  = nk.gdir[off + L.ix0 + I_HEPP]
        r_xh    = nk.R0[off + L.ix0 + I_HP]
        r_xhe   = nk.R0[off + L.ix0 + I_HEP]
        r_xhe2  = nk.R0[off + L.ix0 + I_HEPP]

        cH_cur   = max(1.0 - st.x_chem[I_HP, k]  - st.x_chem[I_H2, k],   0.0)
        cH_old   = clamp(1.0 - old.x_chem[I_HP, k] - old.x_chem[I_H2, k], 0.0, 1.0)
        cH_in    = max(1.0 - st.x_chem[I_HP, k - 1] - st.x_chem[I_H2, k - 1], 0.0)
        cHe_cur  = max(1.0 - st.x_chem[I_HEP, k] - st.x_chem[I_HEPP, k], 0.0)
        cHe2_cur = max(1.0 - st.x_chem[I_HEPP, k], 0.0)
        cHe_in0  = max(1.0 - st.x_chem[I_HEP, k - 1] - st.x_chem[I_HEPP, k - 1], 0.0)
        cHe2_in0 = max(1.0 - st.x_chem[I_HEPP, k - 1], 0.0)

        Yk = has_nuc ? view(st.Y_nuc, :, k) : nothing
        _, _, X_k, Y_k = comp_moments(cfg, Yk)
        nH_0  = max(st.rho[k] * X_k / M_H,  1.0e-30)
        nHe_0 = max(st.rho[k] * Y_k / M_HE, 1.0e-30)
        h_unbleached   = cH_cur   > 1.0e-4 || (cH_cur   * nH_0  * dr_k * 6.3e-18  > 2.0 && cH_cur   > 3.0 * max(cH_in,    1.0e-9))
        he_unbleached  = cHe_cur  > 1.0e-4 || (cHe_cur  * nHe_0 * dr_k * 7.4e-18  > 2.0 && cHe_cur  > 3.0 * max(cHe_in0,  1.0e-9))
        he2_unbleached = cHe2_cur > 1.0e-4 || (cHe2_cur * nHe_0 * dr_k * 1.58e-18 > 2.0 && cHe2_cur > 3.0 * max(cHe2_in0, 1.0e-9))

        dr_m1      = max(st.r[k] - st.r[k - 1], 0.0)
        nH_m1      = max(st.rho[k - 1] * X_k / M_H,  1.0e-30)
        nHe_m1     = max(st.rho[k - 1] * Y_k / M_HE, 1.0e-30)
        h_in_ion   = st.x_chem[I_HP, k - 1] > 0.95 &&
                     (cH_in   < 5.0e-3 || cH_in   * nH_m1  * dr_m1 * 6.3e-18  < 2.0)
        he_in_ion  = (st.x_chem[I_HEP, k - 1] + st.x_chem[I_HEPP, k - 1]) > 0.90 &&
                     (cHe_in0  < 5.0e-3 || cHe_in0  * nHe_m1 * dr_m1 * 7.4e-18  < 2.0)
        he2_in_ion = st.x_chem[I_HEPP, k - 1] > 0.90 &&
                     (cHe2_in0 < 5.0e-3 || cHe2_in0 * nHe_m1 * dr_m1 * 1.58e-18 < 2.0)

        d_he1_net = (d_xhe > 0.05 || d_xhe2 > 0.05)
        d_he1_inv = (d_xhe < -0.05 || d_xhe2 < -0.05)
        r_he1_ion = (r_xhe < 0.0 || r_xhe2 < 0.0)
        d_he2_net = (cHe_cur <= 1.0e-3) ? (d_xhe2 - d_xhe) : d_xhe2
        r_he2_ion = (r_xhe2 < 0.0) || (cHe_cur <= 1.0e-3 && r_xhe > 0.0)

        m_k      = (bleach_lifted_mask !== nothing && k <= length(bleach_lifted_mask)) ? bleach_lifted_mask[k] : 0x00
        h_cand   = (m_k & 0x01) == 0x00 && h_in_ion && h_unbleached && (
            (st.E[g_hi, k - 1] > 10.0 * max(st.E[g_hi, k], 1.0e-300) && (
                (d_eh > 0.15 && d_xh > 0.05) ||
                (d_eh < -0.05 && d_xh < -0.05 && st.E[g_hi, k - 1] > 25.0 * max(st.E[g_hi, k], 1.0e-300) && r_xh < 0.0)
            )) ||
            (cH_cur <= 0.25 && st.E[g_hi, k - 1] > 2.0 * max(st.E[g_hi, k], 1.0e-300) &&
             ((d_eh > 0.15 && d_xh > 0.05) || (d_xh < -0.05 && r_xh < 0.0)))
        )
        he_cand  = (m_k & 0x02) == 0x00 && he_in_ion && he_unbleached && (
            (st.E[g_he1, k - 1] > 10.0 * max(st.E[g_he1, k], 1.0e-300) && (
                (d_ehe > 0.15 && d_he1_net) ||
                (d_ehe < -0.05 && d_he1_inv && st.E[g_he1, k - 1] > 25.0 * max(st.E[g_he1, k], 1.0e-300) && r_he1_ion)
            )) ||
            (cHe_cur <= 0.25 && st.E[g_he1, k - 1] > 2.0 * max(st.E[g_he1, k], 1.0e-300) &&
             ((d_ehe > 0.15 && d_he1_net) || (d_he1_inv && r_he1_ion)))
        )
        he2_cand = (m_k & 0x04) == 0x00 && he2_in_ion && he2_unbleached && g_he2 > g_he1 && (
            (st.E[g_he2, k - 1] > 10.0 * max(st.E[g_he2, k], 1.0e-300) && (
                (d_ehe2 > 0.15 && d_he2_net > 0.05) ||
                (d_ehe2 < -0.05 && d_he2_net < -0.05 && st.E[g_he2, k - 1] > 25.0 * max(st.E[g_he2, k], 1.0e-300) && r_he2_ion)
            )) ||
            (cH_cur <= 2.0e-2 && cHe_cur <= 1.0e-3 && cHe2_cur <= 0.35 &&
             st.E[g_he2, k - 1] > 2.0 * max(st.E[g_he2, k], 1.0e-300) &&
             ((d_ehe2 > 0.15 && d_he2_net > 0.05) || (d_he2_net < -0.05 && r_he2_ion)))
        )
        (h_cand || he_cand || he2_cand) || continue
        if row_mer !== nothing && w_row !== nothing
            z_res = 0.0
            for eq_z in (L.it, eq_eh, eq_ehe, eq_ehe2, L.ix0 + I_HP, L.ix0 + I_HEP, L.ix0 + I_HEPP)
                (1 <= eq_z <= L.neqn) || continue
                idx_z = off + eq_z
                sz = row_mer[idx_z]
                vz = (sz > 0.0 ? abs(nk.R0[idx_z]) / sz : abs(nk.R0[idx_z])) * w_row[idx_z]
                vz > z_res && (z_res = vz)
            end
            z_res > 0.5 * cfg.solver.newton_tol || continue
        end

        Ak  = face_area(st.r[k], sph)
        dVk = zone_volume(st.r[k], st.r[k + 1], sph)
        rho_eff = st.rho[k]
        if sph && st.u[k + 1] > 0.0
            Ahi = face_area(st.r[k + 1], sph)
            dmdt_net = Ahi * st.u[k + 1] * st.rho[k] - (st.u[k] > 0.0 ? Ak * st.u[k] * st.rho[k - 1] : 0.0)
            if dmdt_net > 0.0
                rho_eff = max(st.rho[k] - (dmdt_net * dt_s) / max(dVk, 1.0e-30), 0.25 * st.rho[k])
            end
        end
        dm_eff   = rho_eff * dVk
        md_in_hi = 0.0
        md_in_lo = 0.0
        md_out   = 0.0
        cH_hi    = cH_cur
        cHe_hi   = cHe_cur
        cHe2_hi  = cHe2_cur
        if cfg.mesh.mode == :eulerian
            Ahi_e = face_area(st.r[k + 1], sph)
            if st.u[k + 1] < 0.0
                rho_hi = k < st.nz ? st.rho[k + 1] : (rho_outer_bc > 0.0 ? rho_outer_bc : st.rho[k])
                md_in_hi = Ahi_e * (-st.u[k + 1]) * rho_hi
                if k < st.nz
                    cH_hi   = max(1.0 - st.x_chem[I_HP, k + 1]  - st.x_chem[I_H2, k + 1],   0.0)
                    cHe_hi  = max(1.0 - st.x_chem[I_HEP, k + 1] - st.x_chem[I_HEPP, k + 1], 0.0)
                    cHe2_hi = max(1.0 - st.x_chem[I_HEPP, k + 1], 0.0)
                end
            elseif st.u[k + 1] > 0.0
                md_out += Ahi_e * st.u[k + 1] * st.rho[k]
            end
            if st.u[k] > 0.0
                md_in_lo = Ak * st.u[k] * st.rho[k - 1]
            elseif st.u[k] < 0.0
                md_out += Ak * (-st.u[k]) * st.rho[k]
            end
        end
        dN_H_adv     = (md_in_hi * cH_hi   + md_in_lo * cH_in)    * (X_k / M_H)
        dN_He_adv    = (md_in_hi * cHe_hi  + md_in_lo * cHe_in0)  * (Y_k / M_HE)
        dN_He2_adv   = (md_in_hi * cHe2_hi + md_in_lo * cHe2_in0) * (Y_k / M_HE)
        inv_dm_eff   = 1.0 / max(dm_eff, 1.0e-30)
        rate_H_adv   = (md_in_hi * cH_hi   + md_in_lo * cH_in)    * inv_dm_eff
        rate_He_adv  = (md_in_hi * cHe_hi  + md_in_lo * cHe_in0)  * inv_dm_eff
        rate_He2_adv = (md_in_hi * cHe2_hi + md_in_lo * cHe2_in0) * inv_dm_eff
        rate_out_adv = md_out * inv_dm_eff
        nH_k    = max(rho_eff * X_k / M_H,  1.0e-30)
        nHe_k   = max(rho_eff * Y_k / M_HE, 1.0e-30)
        ne_full = nH_k + 2.0 * nHe_k

        cr = has_rws ? rws.cr_trips[k] : nothing
        has_cr = cr !== nothing && abs(rws.dn[k] - st.rho[k]) <= 5.0e-2 * max(st.rho[k], 1.0e-300)

        Ndot_in_H, Ndot_in_He, Ndot_in_He2, f_rt_H_m1 =
            _bleach_photon_supply(st, cfg, L, k, X_k, Y_k, g_hi, g_he1, g_he2, h_in_ion, he_in_ion, he2_in_ion)

        old_dm_k   = old.dm[k] > 0.0 ? old.dm[k] : dm_eff
        old_xHp_k  = clamp(old.x_chem[I_HP, k], 0.0, 1.0)
        old_xHep_k = clamp(old.x_chem[I_HEP, k], 0.0, 1.0)
        old_xHe2_k = clamp(old.x_chem[I_HEPP, k], 0.0, 1.0)
        dN_H_st   = max(dm_eff - old_dm_k * old_xHp_k, 0.0) * (X_k / M_H) / dt_s
        dN_He_st  = max(dm_eff - old_dm_k * min(old_xHep_k + old_xHe2_k, 1.0), 0.0) * (Y_k / M_HE) / dt_s
        dN_He2_st = max(dm_eff - old_dm_k * old_xHe2_k, 0.0) * (Y_k / M_HE) / dt_s

        T_b_est  = max(st.T[k], 0.88 * st.T[k - 1])
        T_b4     = clamp(T_b_est, 6.0e3, 4.5e4) / 1.0e4
        fc_H_k   = min(_balmer_cascade_factor(st, k, dr_k, T_b_est, nH_k, nHe_k, nH_k + nHe_k, g_hi, g_he1, g_he2, 1),
                       max(2.5 * f_rt_H_m1, 1.0e-4))
        fc_He1_k = _balmer_cascade_factor(st, k, dr_k, T_b_est, nH_k, nHe_k, nH_k + nHe_k, g_hi, g_he1, g_he2, 2)
        fc_He2_k = _balmer_cascade_factor(st, k, dr_k, T_b_est, nH_k, nHe_k, ne_full,      g_hi, g_he1, g_he2, 3)
        aB_H     = fc_H_k   * 2.59e-13 * (T_b4 ^ (-0.80))
        aB_He1   = fc_He1_k * 2.72e-13 * (T_b4 ^ (-0.78))
        aB_He2   = fc_He2_k * 1.54e-12 * (T_b4 ^ (-0.80))
        Ndot_req_H   = θ * (aB_H   * nH_k  * (nH_k + nHe_k) * dVk + dN_H_adv)   + dN_H_st
        Ndot_req_He  = θ * (aB_He1 * nHe_k * (nH_k + nHe_k) * dVk + dN_He_adv)  + dN_He_st
        Ndot_req_He2 = θ * (aB_He2 * nHe_k * ne_full        * dVk + dN_He2_adv) + dN_He2_st

        cH_bleach_tar = min(5.0e-4, 0.25 * max(cH_cur, 1.0e-12))
        S_non_lyc_k   = has_cr ? max(cr.H.S_eff - cr.H.Γ_1, 0.0) : 0.0
        Ndot_bal_H    = θ * S_non_lyc_k * (cH_bleach_tar * nH_k) * dVk

        h_bleach   = h_cand   && ((Ndot_in_H + Ndot_bal_H) > Ndot_req_H)
        he_bleach  = he_cand  && (Ndot_in_He  > Ndot_req_He)
        he2_bleach = he2_cand && (Ndot_in_He2 > Ndot_req_He2)
        h_already_ion   = h_in_ion  && (!h_unbleached  || cH_cur  <= 2.0e-2)
        he1_already_ion = he_in_ion && (!he_unbleached || cHe_cur <= 2.0e-2)
        do_h   = h_bleach
        do_he1 = (do_h || h_already_ion) && (he_bleach || (he2_bleach && he_in_ion && Ndot_in_He > Ndot_req_He))
        do_he2 = (do_he1 || (h_already_ion && he1_already_ion)) && g_he2 > g_he1 && he2_bleach
        (do_h || do_he1 || do_he2) || continue

        if θ < 1.0
            Ndot_req_H_be   = (aB_H   * nH_k  * (nH_k + nHe_k) * dVk + dN_H_adv)   + dN_H_st
            Ndot_req_He_be  = (aB_He1 * nHe_k * (nH_k + nHe_k) * dVk + dN_He_adv)  + dN_He_st
            Ndot_req_He2_be = (aB_He2 * nHe_k * ne_full        * dVk + dN_He2_adv) + dN_He2_st
            Ndot_bal_H_be   = S_non_lyc_k * (cH_bleach_tar * nH_k) * dVk
            if do_h && (1.0 - θ) * cH_old * nH_0 * dr_k * 6.3e-18 > 2.0
                (Ndot_in_H + Ndot_bal_H_be) > 1.15 * Ndot_req_H_be && (fold_seen = true)
                do_h = false
                if !h_already_ion
                    do_he1 = false
                    do_he2 = false
                end
            end
            if do_he1
                cHe_old_k = clamp(1.0 - old_xHep_k - old_xHe2_k, 0.0, 1.0)
                if (1.0 - θ) * cHe_old_k * nHe_0 * dr_k * 7.4e-18 > 2.0
                    Ndot_in_He > 1.15 * Ndot_req_He_be && (fold_seen = true)
                    do_he1 = false
                    !he1_already_ion && (do_he2 = false)
                end
            end
            if do_he2 && (1.0 - θ) * (1.0 - old_xHe2_k) * nHe_0 * dr_k * 1.58e-18 > 2.0
                Ndot_in_He2 > 1.15 * Ndot_req_He2_be && (fold_seen = true)
                do_he2 = false
            end
            (do_h || do_he1 || do_he2) || continue
        end

        st_pre_lift === nothing && (st_pre_lift = copy(st))
        rk_m1  = st.r[k - 1]
        rk     = st.r[k]
        rk1    = max(st.r[k + 1], 1.0e-30)
        dil_in = (sph && rk_m1 > 0.0 && rk > 0.0) ? clamp((rk_m1 / rk)^2, 0.1, 1.0) : 1.0
        dil    = (sph && rk > 0.0) ? clamp((rk / rk1)^2, 0.1, 1.0) : 0.5
        if do_h
            for g in g_lw:min(g_he1 - 1, L.ng)
                if g < g_hi
                    st.E[g, k] = max(st.E[g, k], 0.85 * dil * st.E[g, k - 1])
                    g <= size(st.E_lo, 1) && (st.E_lo[g, k] = 0.0)
                else
                    F_orig_k  = st.F[g, k]
                    E_km1_old = st.E[g, k - 1]
                    E_k_new   = max(st.E[g, k], 0.45 * dil * E_km1_old)
                    st.E[g, k] = E_k_new
                    g <= size(st.E_lo, 1) && (st.E_lo[g, k] = 0.0)
                    if F_orig_k >= 0.0 && st.F[g, k - 1] > F_orig_k
                        F_k_new = max(F_orig_k, 0.70 * dil_in * st.F[g, k - 1])
                        st.F[g, k] = F_k_new
                        st.E[g, k - 1] = max(0.60 * E_km1_old, E_k_new)
                        g <= size(st.E_lo, 1) && (st.E_lo[g, k - 1] = 0.0)
                        if k < st.nz && (1.0 - st.x_chem[I_HP, k + 1] - st.x_chem[I_H2, k + 1]) > 1.0e-3
                            st.F[g, k + 1] = max(st.F[g, k + 1], min(dil * F_orig_k, 0.10 * dil * F_k_new))
                        end
                    end
                end
            end
        end
        if do_he1
            g_top1 = g_he2 > g_he1 ? (g_he2 - 1) : L.ng
            for g in g_he1:g_top1
                F_orig_k = st.F[g, k]
                st.E[g, k] = max(st.E[g, k], 0.55 * dil * st.E[g, k - 1])
                g <= size(st.E_lo, 1) && (st.E_lo[g, k] = 0.0)
                if F_orig_k >= 0.0 && st.F[g, k - 1] > F_orig_k
                    st.F[g, k] = max(F_orig_k, 0.70 * dil_in * st.F[g, k - 1])
                end
            end
        end
        if do_he2
            for g in g_he2:L.ng
                F_orig_k = st.F[g, k]
                st.E[g, k] = max(st.E[g, k], 0.55 * dil * st.E[g, k - 1])
                g <= size(st.E_lo, 1) && (st.E_lo[g, k] = 0.0)
                if F_orig_k >= 0.0 && st.F[g, k - 1] > F_orig_k
                    st.F[g, k] = max(F_orig_k, 0.70 * dil_in * st.F[g, k - 1])
                end
            end
        end

        T_hi    = max(st.T[k], do_he2 ? 3.8e4 : 2.2e4)
        T_b     = clamp(max(st.T[k], 0.88 * st.T[k - 1]), st.T[k], T_hi)
        T_b4    = T_b / 1.0e4
        aB_bH   = 2.59e-13 * (T_b4 ^ (-0.80))
        aB_bHe1 = 2.72e-13 * (T_b4 ^ (-0.78))
        aB_bHe2 = 1.54e-12 * (T_b4 ^ (-0.80))
        ne_b    = nH_0 + (do_he2 ? 2.0 : (do_he1 ? 1.0 : 0.0)) * nHe_0
        Gam_HI  = 0.0
        Gam_He1 = 0.0
        Gam_He2 = 0.0
        for g in g_hi:L.ng
            elo_g = g == 1 ? 13.6 : max(edges[g - 1], 13.6)
            ehi_g = g == L.ng ? 2.5 * elo_g : max(edges[g], elo_g)
            e_ev  = sqrt(elo_g * ehi_g)
            c_ng  = (C_LIGHT * st.E[g, k]) / (e_ev * EV_ERG)
            Gam_HI += c_ng * 6.3e-18 * ((13.6 / max(e_ev, 13.6)) ^ 3)
            g >= g_he1 && (Gam_He1 += c_ng * 7.4e-18 * ((24.6 / max(e_ev, 24.6)) ^ 2))
            g >= g_he2 && (Gam_He2 += c_ng * 1.58e-18 * ((54.4 / max(e_ev, 54.4)) ^ 3))
        end
        if do_h
            cH_eq = if has_cr && cr.H.α_eff_ne > 0.0
                S_non_lyc = max(cr.H.S_eff - cr.H.Γ_1, 0.0)
                max((cr.H.α_eff_ne + rate_H_adv) / max(S_non_lyc + Gam_HI + rate_out_adv, 1.0e-30), 0.75 * max(cH_in, 1.0e-8))
            else
                (aB_bH * ne_b + rate_H_adv) / max(Gam_HI + rate_out_adv, 1.0e-30)
            end
            cH_frac_cap = cH_cur < 1.0e-3 ? 0.50 : 0.25
            cH_up = clamp(cH_eq, 1.0e-12, min(5.0e-4, cH_frac_cap * max(cH_cur, 1.0e-12)))
            if cH_up < cH_cur && cH_eq < min(2.5e-3, cH_frac_cap * max(cH_cur, 1.0e-12))
                xH2_up = min(st.x_chem[I_H2, k], 1.0e-20)
                st.x_chem[I_HP, k], st.x_chem[I_H2, k] = _clamp_simplex_pair(1.0 - xH2_up - cH_up, xH2_up, ug)
                if L.ns >= 6
                    xHD_up = min(st.x_chem[I_HD, k], 1.0e-20)
                    st.x_chem[I_DP, k], st.x_chem[I_HD, k] = _clamp_simplex_pair(1.0 - xHD_up - cH_up, xHD_up, ug)
                end
            end
            if !do_he1 && st.x_chem[I_HEP, k - 1] > 1.0e-2 && st.x_chem[I_HEP, k] < 1.0e-3
                xHep_seed = clamp(0.04 * st.x_chem[I_HEP, k - 1], st.x_chem[I_HEP, k], 4.0e-2)
                xHepp_cur = min(st.x_chem[I_HEPP, k], 0.5)
                st.x_chem[I_HEP, k], st.x_chem[I_HEPP, k] = _clamp_simplex_pair(xHep_seed, xHepp_cur, ug)
            end
        end
        if do_he2
            cHe1_eq  = (aB_bHe1 * ne_b + rate_He_adv) / max(Gam_He1 + rate_out_adv, 1.0e-30)
            cHe2_eq  = (aB_bHe2 * ne_b + rate_He2_adv) / max(Gam_He2 + rate_out_adv, 1.0e-30)
            xHep_tar = _invert_stage_simplex_weight(cHe2_eq, old.x_chem[I_HEP, k], θ, cfg)
            xHep_cap = min(1.0e-3, 0.25 * max(st.x_chem[I_HEP, k], 1.0e-11))
            xHep_up  = clamp(xHep_tar, 1.0e-11, max(xHep_cap, 1.0e-11))
            cHe_up   = clamp(cHe1_eq * max(cHe2_eq, xHep_up), 1.0e-14, 1.0e-5)
            st.x_chem[I_HEP, k], st.x_chem[I_HEPP, k] = _clamp_simplex_pair(xHep_up, 1.0 - xHep_up - cHe_up, ug)
        elseif do_he1
            cHe_eq = (aB_bHe1 * ne_b + rate_He_adv) / max(Gam_He1 + rate_out_adv, 1.0e-30)
            cHe_up = clamp(cHe_eq, 1.0e-12, min(1.0e-4, 0.25 * max(cHe_cur, 1.0e-12)))
            if cHe_up < cHe_cur && cHe_eq < min(5.0e-4, 0.25 * max(cHe_cur, 1.0e-12))
                xHepp_cur = min(st.x_chem[I_HEPP, k], 1.0 - 2.0 * cHe_up)
                st.x_chem[I_HEP, k], st.x_chem[I_HEPP, k] = _clamp_simplex_pair(1.0 - xHepp_cur - cHe_up, xHepp_cur, ug)
            end
        end
        st.T[k] = max(st.T[k], T_b)
        if do_h
            push!(lifted_h_zones, k)
            push!(cH_pre_lift, cH_cur)
            push!(he1_also_lifted, do_he1 || do_he2)
            push!(rate_H_adv_zs, rate_H_adv)
            push!(rate_out_adv_zs, rate_out_adv)
        end
        if do_he2
            push!(lifted_he_zones, (k, true, cHe2_cur, rate_He2_adv, rate_out_adv))
        elseif do_he1
            push!(lifted_he_zones, (k, false, cHe_cur, rate_He_adv, rate_out_adv))
        end
        lifted = true
    end
    return (lifted, fold_seen, st_pre_lift)
end

@noinline function _refine_bleaching_ifront_qss!(st::SimState, old::OldStageData, L::EqLayout,
                                                 dt::Float64, θ::Float64, underflow_guard::Float64,
                                                 lifted_h_zones::Vector{Int},
                                                 cH_pre_lift::Vector{Float64},
                                                 he1_also_lifted::Vector{Bool},
                                                 rate_H_adv_zs::Vector{Float64},
                                                 rate_out_adv_zs::Vector{Float64},
                                                 lifted_he_zones::Vector{Tuple{Int,Bool,Float64,Float64,Float64}})::Tuple{Bool,Bool}
    (isempty(lifted_h_zones) && isempty(lifted_he_zones)) && return (true, false)
    has_nuc = L.ny == NNUC_NS && st.nnuc == NNUC_NS
    rws     = _resid_ws(Float64, st.nz, L.ng, L.ns, has_nuc ? NNUC_NS : 0)
    length(rws.cr_trips) == st.nz || return (true, false)
    ug          = max(underflow_guard, 1.0e-300)
    dt_s        = max(dt, 1.0e-30)
    θ_dt        = max(θ, 1.0e-6) * dt_s
    refined_qss = false
    @inbounds for idx_z in eachindex(lifted_h_zones)
        k    = lifted_h_zones[idx_z]
        cr_b = rws.cr_trips[k]
        cr_b === nothing && continue
        r_adv_h = rate_H_adv_zs[idx_z]
        r_out_k = rate_out_adv_zs[idx_z]
        if cr_b.H.S_eff > 0.0
            cH_old_k  = clamp(1.0 - old.x_chem[I_HP, k] - old.x_chem[I_H2, k], 0.0, 1.0)
            α_b       = max(cr_b.H.α_eff_ne, 0.0)
            cH_b      = (cH_old_k + θ_dt * (α_b + r_adv_h)) / (1.0 + θ_dt * (cr_b.H.S_eff + α_b + r_out_k))
            cH_pre_z  = cH_pre_lift[idx_z]
            cH_fcap_z = cH_pre_z < 1.0e-3 ? 0.50 : 0.25
            if !(cH_b < min(2.5e-3, cH_fcap_z * max(cH_pre_z, 1.0e-12)))
                return (false, false)
            end
            if θ == 1.0
                cH_up  = clamp(cH_b, 1.0e-12, 2.0e-3)
                xH2_up = min(st.x_chem[I_H2, k], 1.0e-20)
                st.x_chem[I_HP, k], st.x_chem[I_H2, k] = _clamp_simplex_pair(1.0 - xH2_up - cH_up, xH2_up, ug)
                if L.ns >= 6
                    xHD_up = min(st.x_chem[I_HD, k], 1.0e-20)
                    st.x_chem[I_DP, k], st.x_chem[I_HD, k] = _clamp_simplex_pair(1.0 - xHD_up - cH_up, xHD_up, ug)
                end
                refined_qss = true
            end
        end
        if θ == 1.0 && !he1_also_lifted[idx_z] && cr_b.He1.S_eff > 0.0 && st.x_chem[I_HEPP, k] < 1.0e-4
            xHep_old_k = clamp(old.x_chem[I_HEP, k], 0.0, 1.0)
            α_he_b     = max(cr_b.He1.α_eff_ne, 0.0)
            xHep_b     = (xHep_old_k + dt_s * cr_b.He1.S_eff) / (1.0 + dt_s * (cr_b.He1.S_eff + α_he_b + r_out_k))
            xHepp_cur  = min(st.x_chem[I_HEPP, k], 0.5)
            st.x_chem[I_HEP, k], st.x_chem[I_HEPP, k] = _clamp_simplex_pair(clamp(xHep_b, ug, 1.0 - xHepp_cur - ug), xHepp_cur, ug)
            refined_qss = true
        end
    end
    @inbounds for (k, is_he2, c_pre, r_adv_he, r_out_k) in lifted_he_zones
        cr_b = rws.cr_trips[k]
        cr_b === nothing && continue
        if is_he2 && cr_b.He2.S_eff > 0.0
            cHe2_old_k = clamp(1.0 - old.x_chem[I_HEPP, k], 0.0, 1.0)
            α_2        = max(cr_b.He2.α_eff_ne, 0.0)
            cHe2_b     = (cHe2_old_k + θ_dt * (α_2 + r_adv_he)) / (1.0 + θ_dt * (cr_b.He2.S_eff + α_2 + r_out_k))
            if !(cHe2_b < min(5.0e-3, 0.35 * max(c_pre, 1.0e-12)))
                return (false, false)
            end
            if θ == 1.0
                xHep_up = clamp(cHe2_b, 1.0e-11, 2.0e-3)
                cHe1_r  = cr_b.He1.S_eff > 0.0 ? clamp(max(cr_b.He1.α_eff_ne, 0.0) / cr_b.He1.S_eff, 1.0e-14, 1.0e-4) : 1.0e-12
                cHe_up  = clamp(cHe1_r * xHep_up, 1.0e-14, 1.0e-5)
                st.x_chem[I_HEP, k], st.x_chem[I_HEPP, k] = _clamp_simplex_pair(xHep_up, 1.0 - xHep_up - cHe_up, ug)
                refined_qss = true
            end
        elseif !is_he2 && cr_b.He1.S_eff > 0.0
            cHe_old_k = clamp(1.0 - old.x_chem[I_HEP, k] - old.x_chem[I_HEPP, k], 0.0, 1.0)
            α_1       = max(cr_b.He1.α_eff_ne, 0.0)
            cHe_b     = (cHe_old_k + θ_dt * (α_1 + r_adv_he)) / (1.0 + θ_dt * (cr_b.He1.S_eff + α_1 + r_out_k))
            if !(cHe_b < min(2.0e-3, 0.35 * max(c_pre, 1.0e-12)))
                return (false, false)
            end
            if θ == 1.0
                cHe_up    = clamp(cHe_b, 1.0e-12, 1.0e-3)
                xHepp_cur = min(st.x_chem[I_HEPP, k], 1.0 - 2.0 * cHe_up)
                st.x_chem[I_HEP, k], st.x_chem[I_HEPP, k] = _clamp_simplex_pair(1.0 - xHepp_cur - cHe_up, xHepp_cur, ug)
                refined_qss = true
            end
        end
    end
    return (true, refined_qss)
end

@noinline function _check_bleaching_ifront_merit(nk::NKWorkspace, L::EqLayout,
                                                 lifted_h_zones::Vector{Int},
                                                 lifted_he_zones::Vector{Tuple{Int,Bool,Float64,Float64,Float64}},
                                                 row_mer::Vector{Float64}, w_row::Vector{Float64},
                                                 merit0::Float64)::Bool
    skip_kb = falses(nk.nb)
    for kz in lifted_h_zones
        skip_kb[kz] = true
        kz + 1 <= nk.nb && (skip_kb[kz + 1] = true)
        kz > 1 && (skip_kb[kz - 1] = true)
        kz > 2 && (skip_kb[kz - 2] = true)
    end
    for (kz, _, _, _, _) in lifted_he_zones
        skip_kb[kz] = true
        kz + 1 <= nk.nb && (skip_kb[kz + 1] = true)
        kz > 1 && (skip_kb[kz - 1] = true)
        kz > 2 && (skip_kb[kz - 2] = true)
    end
    m2_lift = 0.0
    @inbounds for kb in 1:nk.nb
        skip_kb[kb] && continue
        r0 = (kb - 1) * L.neqn
        for eq in 1:L.neqn
            i = r0 + eq
            s = row_mer[i]
            r_sc = w_row[i] * (s > 0.0 ? nk.R_try[i] / s : nk.R_try[i])
            m2_lift += r_sc * r_sc
        end
    end
    merit_lift = sqrt(m2_lift)
    return isfinite(merit_lift) && merit_lift <= max(10.0 * merit0, 0.25)
end

@noinline function _lift_recomb_ifront_scan!(st::SimState, nk::NKWorkspace, cfg::TitanConfig, L::EqLayout,
                                             underflow_guard::Float64,
                                             row_mer::Union{Nothing,Vector{Float64}},
                                             w_row::Union{Nothing,Vector{Float64}},
                                             bleach_lifted_mask::Union{Nothing,Vector{UInt8}} = nothing,
                                             lifted_rec_zones::Union{Nothing,Vector{Int}} = nothing)
    edges = cfg.radiation.edges_ev
    g_hi  = L.ng == 1 ? 1 : clamp(searchsortedlast(edges, 15.0) + 1, 1, L.ng)
    ug    = max(underflow_guard, 1.0e-300)
    lifted = false
    st_pre_lift::Union{Nothing,SimState} = nothing
    @inbounds for k in 2:st.nz
        m_k = (bleach_lifted_mask !== nothing && k <= length(bleach_lifted_mask)) ? bleach_lifted_mask[k] : 0x00
        (m_k & 0x09) == 0x00 || continue
        in_neut  = st.x_chem[I_HP, k - 1] < 0.20 && st.T[k - 1] < 8500.0
        out_neut = k < st.nz && st.x_chem[I_HP, k + 1] < 0.20 && st.T[k + 1] < 8500.0
        if st.x_chem[I_HP, k] > 0.05 && (in_neut || out_neut) &&
           st.T[k] < 3.5e4 && st.rho[k] * (st.r[k + 1] - st.r[k]) < 1.0e3
            off   = (k - 1) * L.neqn
            eq_eh = L.iE0 + 2 * g_hi - 1
            if row_mer !== nothing && w_row !== nothing
                z_res = 0.0
                for eq_z in (L.it, eq_eh, L.ix0 + I_HP)
                    idx_z = off + eq_z
                    sz = row_mer[idx_z]
                    vz = (sz > 0.0 ? abs(nk.R0[idx_z]) / sz : abs(nk.R0[idx_z])) * w_row[idx_z]
                    vz > z_res && (z_res = vz)
                end
                z_res > 1.0e-3 || continue
            end
            d_eh = nk.gdir[off + eq_eh]
            d_xh = nk.gdir[off + L.ix0 + I_HP]
            fold_trig = in_neut ? (d_xh < -0.50 || d_eh < -1.50) :
                                  ((d_xh < -0.25 * st.x_chem[I_HP, k] && d_eh < -1.50) || d_xh < -1.50)
            if fold_trig
                st_pre_lift === nothing && (st_pre_lift = copy(st))
                kn      = in_neut ? (k - 1) : (k + 1)
                T_rec   = clamp(st.T[kn], 3500.0, 6500.0)
                xHp_rec = clamp(max(st.x_chem[I_HP, kn], 1.0e-3), 1.0e-4, min(2.0e-2, 0.25 * st.x_chem[I_HP, k]))
                st.T[k] = min(st.T[k], T_rec)
                st.x_chem[I_HP, k], st.x_chem[I_H2, k] = _clamp_simplex_pair(xHp_rec, min(st.x_chem[I_H2, k], 1.0e-6), ug)
                st.x_chem[I_HEP, k], st.x_chem[I_HEPP, k] = _clamp_simplex_pair(min(st.x_chem[I_HEP, k], 1.0e-8), min(st.x_chem[I_HEPP, k], 1.0e-16), ug)
                if L.ns >= 6
                    st.x_chem[I_DP, k], st.x_chem[I_HD, k] = _clamp_simplex_pair(xHp_rec, min(st.x_chem[I_HD, k], 1.0e-6), ug)
                end
                for g in g_hi:L.ng
                    st.E[g, k] = min(st.E[g, k], max(st.E[g, kn], 1.0e-5 * st.E[g, k], ug))
                    g <= size(st.E_lo, 1) && (st.E_lo[g, k] = 0.0)
                    if !in_neut && out_neut && st.F[g, k + 1] > 0.0
                        f_out_g = (k + 2 <= st.nz + 1) ? max(st.F[g, k + 2], 0.0) : 0.0
                        st.F[g, k + 1] = min(st.F[g, k + 1], max(f_out_g, 1.0e-4 * st.F[g, k + 1]))
                    end
                end
                lifted_rec_zones !== nothing && push!(lifted_rec_zones, k)
                lifted = true
            end
        end
    end
    return (lifted, st_pre_lift)
end

"""
Lift a zone stalled at a discrete Eulerian photoionization-bleaching S-curve fold (`α_acc ≪ 1`, `merit1 ≈ merit0`,
while the exact GMRES Newton direction `nk.gdir` commands simultaneous `> 12×` ionizing-radiation + ionization jump
from an already-ionized interior neighbor `k - 1`, AND the physical incoming ionizing photon supply across face `k`
exceeds Case-B recombination + neutral-column ionization over `θ dt`) across the half-ionized opacity barrier onto
the bleached upper branch. Modifies only the Newton iterate `st` (`old` and `residual!` are untouched).
"""
@noinline function _lift_bleaching_ifront_guess!(st::SimState, old::OldStageData, nk::NKWorkspace, cfg::TitanConfig,
                                                 L::EqLayout, dt::Float64, θ::Float64, underflow_guard::Float64;
                                                 sc_it::Union{Nothing,NewtonScales} = nothing,
                                                 bc::Union{Nothing,BoundarySpec} = nothing,
                                                 δ_zero::Union{Nothing,Vector{Float64}} = nothing,
                                                 u_grid_prescribed = nothing,
                                                 row_mer::Union{Nothing,Vector{Float64}} = nothing,
                                                 w_row::Union{Nothing,Vector{Float64}} = nothing,
                                                 merit0::Float64 = Inf,
                                                 bleach_lifted_mask::Union{Nothing,Vector{UInt8}} = nothing)
    (L.ng >= 3 && L.ns >= 4 && cfg.radiation.enabled && cfg.microphysics.kinetics == :primordial_coupled) || return false
    rho_outer_bc    = (bc !== nothing && bc.rho_outer > 0.0) ? bc.rho_outer : 0.0
    lifted_h_zones  = Int[]
    cH_pre_lift     = Float64[]
    he1_also_lifted = Bool[]
    rate_H_adv_zs   = Float64[]
    rate_out_adv_zs = Float64[]
    lifted_he_zones = Tuple{Int,Bool,Float64,Float64,Float64}[]

    lifted, fold_seen, st_pre_lift = _lift_bleaching_ifront_scan!(
        st, old, nk, cfg, L, dt, θ, underflow_guard, rho_outer_bc, row_mer, w_row, bleach_lifted_mask,
        lifted_h_zones, cH_pre_lift, he1_also_lifted, rate_H_adv_zs, rate_out_adv_zs, lifted_he_zones)

    if lifted && sc_it !== nothing && bc !== nothing && δ_zero !== nothing
        ok_qss = try
            residual!(nk.R_try, δ_zero, st, old, sc_it, cfg, bc, L, dt, θ; u_grid_prescribed)
            all(isfinite, nk.R_try)
        catch e
            e isa EOSConvergenceError ? false : rethrow()
        end
        if !ok_qss
            st_pre_lift !== nothing && copyto!(st, st_pre_lift)
            return false
        end
        keep_ok, refined_qss = _refine_bleaching_ifront_qss!(
            st, old, L, dt, θ, underflow_guard,
            lifted_h_zones, cH_pre_lift, he1_also_lifted, rate_H_adv_zs, rate_out_adv_zs, lifted_he_zones)
        if !keep_ok
            st_pre_lift !== nothing && copyto!(st, st_pre_lift)
            return false
        end
        if refined_qss
            ok_qss = try
                residual!(nk.R_try, δ_zero, st, old, sc_it, cfg, bc, L, dt, θ; u_grid_prescribed)
                all(isfinite, nk.R_try)
            catch e
                e isa EOSConvergenceError ? false : rethrow()
            end
            if !ok_qss
                st_pre_lift !== nothing && copyto!(st, st_pre_lift)
                return false
            end
        end
        if row_mer !== nothing && w_row !== nothing && isfinite(merit0) && merit0 > 0.0
            if !_check_bleaching_ifront_merit(nk, L, lifted_h_zones, lifted_he_zones, row_mer, w_row, merit0)
                st_pre_lift !== nothing && copyto!(st, st_pre_lift)
                return false
            end
        end
    end
    if lifted && bleach_lifted_mask !== nothing
        @inbounds for kz in lifted_h_zones
            kz <= length(bleach_lifted_mask) && (bleach_lifted_mask[kz] |= 0x01)
        end
        @inbounds for (kz, is_he2, _, _, _) in lifted_he_zones
            kz <= length(bleach_lifted_mask) && (bleach_lifted_mask[kz] |= (is_he2 ? 0x04 : 0x02))
        end
    end
    if !lifted
        lifted_rec_zones = Int[]
        lifted_rec, st_pre_rec = _lift_recomb_ifront_scan!(
            st, nk, cfg, L, underflow_guard, row_mer, w_row, bleach_lifted_mask, lifted_rec_zones)
        if lifted_rec
            lifted = true
            if sc_it !== nothing && bc !== nothing && δ_zero !== nothing
                ok_rec = try
                    residual!(nk.R_try, δ_zero, st, old, sc_it, cfg, bc, L, dt, θ; u_grid_prescribed)
                    all(isfinite, nk.R_try)
                catch e
                    e isa EOSConvergenceError ? false : rethrow()
                end
                if !ok_rec || (row_mer !== nothing && w_row !== nothing && isfinite(merit0) && merit0 > 0.0 &&
                               !_check_bleaching_ifront_merit(nk, L, lifted_rec_zones, lifted_he_zones, row_mer, w_row, merit0))
                    st_pre_rec !== nothing && copyto!(st, st_pre_rec)
                    return false
                end
            end
            if bleach_lifted_mask !== nothing
                @inbounds for kz in lifted_rec_zones
                    kz <= length(bleach_lifted_mask) && (bleach_lifted_mask[kz] |= 0x08)
                end
            end
        end
    end
    if !lifted && fold_seen && θ < 1.0
        nk.bleach_fold_detected = true
    end
    return lifted
end

precompile(_balmer_cascade_factor, (SimState, Int, Float64, Float64, Float64, Float64, Float64, Int, Int, Int, Int))
precompile(_bleach_photon_supply, (SimState, TitanConfig, EqLayout, Int, Float64, Float64, Int, Int, Int, Bool, Bool, Bool))
precompile(_lift_bleaching_ifront_scan!, (SimState, OldStageData, NKWorkspace, TitanConfig, EqLayout, Float64, Float64, Float64, Float64, Vector{Float64}, Vector{Float64}, Vector{UInt8}, Vector{Int}, Vector{Float64}, Vector{Bool}, Vector{Float64}, Vector{Float64}, Vector{Tuple{Int,Bool,Float64,Float64,Float64}}))
precompile(_lift_bleaching_ifront_scan!, (SimState, OldStageData, NKWorkspace, TitanConfig, EqLayout, Float64, Float64, Float64, Float64, Nothing, Nothing, Nothing, Vector{Int}, Vector{Float64}, Vector{Bool}, Vector{Float64}, Vector{Float64}, Vector{Tuple{Int,Bool,Float64,Float64,Float64}}))
precompile(_refine_bleaching_ifront_qss!, (SimState, OldStageData, EqLayout, Float64, Float64, Float64, Vector{Int}, Vector{Float64}, Vector{Bool}, Vector{Float64}, Vector{Float64}, Vector{Tuple{Int,Bool,Float64,Float64,Float64}}))
precompile(_check_bleaching_ifront_merit, (NKWorkspace, EqLayout, Vector{Int}, Vector{Tuple{Int,Bool,Float64,Float64,Float64}}, Vector{Float64}, Vector{Float64}, Float64))
precompile(_lift_recomb_ifront_scan!, (SimState, NKWorkspace, TitanConfig, EqLayout, Float64, Vector{Float64}, Vector{Float64}, Vector{UInt8}, Vector{Int}))
precompile(_lift_recomb_ifront_scan!, (SimState, NKWorkspace, TitanConfig, EqLayout, Float64, Nothing, Nothing, Nothing, Nothing))

@inline function _nuc_inv_mu(Y::AbstractMatrix{Float64}, k::Int)::Float64
    s = 0.0
    @inbounds for i in 1:NNUC_NS
        s += (1.0 + NUC_ZZ[i]) * Y[i, k]
    end
    return s
end

@noinline function _scan_ledoux_conv_fold(st_base::SimState, old::OldStageData, nk::NKWorkspace,
                                          sc_it::NewtonScales, cfg::TitanConfig, L::EqLayout,
                                          dt::Float64, θ::Float64,
                                          w_prev_it::Vector{Float64},
                                          ledoux_lifted_mask::BitVector,
                                          schur_only::Bool,
                                          j_start::Int = 2)::Tuple{Int,Float64,Float64,Bool}
    (L.iw > 0 && cfg.convection.enabled && L.ny == NNUC_NS && st_base.nnuc == NNUC_NS &&
     cfg.microphysics.include_nucnet && dt > 0.0 && θ > 0.0) || return (0, 0.0, 0.0, true)
    sph = is_spherical(cfg.mesh)
    nz  = st_base.nz
    @inbounds for j in max(2, j_start):nz
        (j <= length(ledoux_lifted_mask) && ledoux_lifted_mask[j]) && continue
        idx_w = (j - 1) * L.neqn + L.iw
        nk.floor_mask[idx_w] && continue
        sw_j = max(sc_it.s_w[j], 1.0e-10)
        wj   = st_base.w[j]

        T_lo = θ * st_base.T[j - 1] + (1.0 - θ) * old.T[j - 1]
        T_hi = θ * st_base.T[j]     + (1.0 - θ) * old.T[j]
        ρ_lo = θ * st_base.rho[j - 1] + (1.0 - θ) * old.rho[j - 1]
        ρ_hi = θ * st_base.rho[j]     + (1.0 - θ) * old.rho[j]
        (max(T_lo, T_hi) >= 1.0e7 && min(ρ_lo, ρ_hi) >= 1.0e-4) || continue

        # Stabilizing nuclear molecular-weight barrier `∇_μ > 0` (`1/μ_hi > 1/μ_lo`).
        imu_lo_n = _nuc_inv_mu(st_base.Y_nuc, j - 1)
        imu_hi_n = _nuc_inv_mu(st_base.Y_nuc, j)
        imu_lo_o = _nuc_inv_mu(old.Y_nuc, j - 1)
        imu_hi_o = _nuc_inv_mu(old.Y_nuc, j)
        d_imu_θ  = θ * (imu_hi_n - imu_lo_n) + (1.0 - θ) * (imu_hi_o - imu_lo_o)
        d_imu_o  = imu_hi_o - imu_lo_o
        max(d_imu_θ, d_imu_o) >= 2.0e-7 || continue

        w_core_in  = 0.0
        w_core_out = 0.0
        w_adj_in   = j > 2  ? max(st_base.w[j - 1], old.w[j - 1]) : 0.0
        w_adj_out  = j < nz ? max(st_base.w[j + 1], old.w[j + 1]) : 0.0
        if w_adj_in > 0.0
            for ji in (j - 1):-1:max(2, j - 14)
                max(st_base.T[ji - 1], st_base.T[ji]) >= 1.0e7 || break
                w_ji = max(st_base.w[ji], old.w[ji])
                w_ji <= 0.0 && break
                w_ji > w_core_in && (w_core_in = w_ji)
            end
        end
        if w_adj_out > 0.0
            for jo in (j + 1):min(nz, j + 14)
                max(st_base.T[jo - 1], st_base.T[jo]) >= 1.0e7 || break
                w_jo = max(st_base.w[jo], old.w[jo])
                w_jo <= 0.0 && break
                w_jo > w_core_out && (w_core_out = w_jo)
            end
        end
        w_core  = max(w_core_in, w_core_out)
        from_in = w_core_in >= w_core_out
        w_core >= max(10.0, 1.0e-3 * sw_j) || continue

        # Fischer-Burmeister `fb_smooth(w, F_tdc, 0) < 0` for `w >= 0` iff `F_tdc < 0` (net positive drive).
        # On a line-search stall (`!schur_only`), also check core-adjacent faces trapped on the unstable
        # subcritical Ledoux middle root (`0 < wj < 0.35 w_core`, `|R0| <= 0.25 w_core`).
        f_neg = nk.R0[idx_w] < -1.0e-12 * max(abs(wj), 1.0e-6 * sw_j)
        is_subcrit_mid = !schur_only && wj > 0.0 && wj < 0.35 * w_core &&
                         max(w_adj_in, w_adj_out) >= 0.25 * w_core &&
                         nk.R0[idx_w] <= 0.25 * w_core
        (f_neg || is_subcrit_mid) || continue

        # Dimensionless implicit turbulent species mixing number `N_mix = θ dt C_mix / m_h`.
        rθ_m1 = θ * st_base.r[j - 1] + (1.0 - θ) * old.r[j - 1]
        rθ_j  = θ * st_base.r[j]     + (1.0 - θ) * old.r[j]
        rθ_p1 = θ * st_base.r[j + 1] + (1.0 - θ) * old.r[j + 1]
        A_j   = face_area(rθ_j, sph)
        drc_j = max(0.5 * (rθ_p1 - rθ_m1), 1.0e-30)
        dm_lo = θ * (st_base.rho[j - 1] * zone_volume(st_base.r[j - 1], st_base.r[j], sph)) + (1.0 - θ) * old.dm[j - 1]
        dm_hi = θ * (st_base.rho[j]     * zone_volume(st_base.r[j], st_base.r[j + 1], sph)) + (1.0 - θ) * old.dm[j]
        m_h   = (dm_lo * dm_hi) / max(dm_lo + dm_hi, 1.0e-30)
        P_lo  = old.p_gas[j - 1] * (ρ_lo / max(old.rho[j - 1], 1.0e-30)) * (T_lo / max(old.T[j - 1], 1.0e-30)) +
                (A_RAD / 3.0) * (T_lo * T_lo)^2
        P_hi  = old.p_gas[j]     * (ρ_hi / max(old.rho[j],     1.0e-30)) * (T_hi / max(old.T[j],     1.0e-30)) +
                (A_RAD / 3.0) * (T_hi * T_hi)^2
        P_j   = 0.5 * (P_lo + P_hi)
        ρ_f   = 0.5 * (ρ_lo + ρ_hi)
        mθ_j  = θ * st_base.m[j] + (1.0 - θ) * old.m[j]
        g_j   = (sph && cfg.hydro.gravity != :none && rθ_j > 0.0 && mθ_j > 0.0) ? (G_NEWTON * mθ_j / (rθ_j * rθ_j)) : 0.0
        HP_j  = if g_j > 0.0
            hp_r = P_j / max(ρ_f * g_j, 1.0e-30)
            sph ? (hp_r * rθ_j / (hp_r + rθ_j)) : hp_r
        else
            drc_j
        end
        ell_j = cfg.convection.alpha_mlt * HP_j
        cs_j  = sqrt((4.0 / 3.0) * P_j / max(ρ_f, 1.0e-30))
        K_j   = θ * dt * A_j * ρ_f * (cfg.convection.alpha_d / 3.0) * ell_j / drc_j
        K_j > 0.0 || continue

        w0_j    = 1.0e-5 * cs_j
        w_ref   = θ * max(w_core, 0.15 * sw_j)
        spd_ref = (w_ref * w_ref) / sqrt(w_ref * w_ref + w0_j * w0_j)
        (K_j * spd_ref / max(m_h, 1.0e-30)) >= 1.0 || continue

        # Analytical `tdc_dmix` inverse for `θ dt C_mix(wθ_hom) / m_h = 4.0` (80% μ-barrier homogenization).
        σ_req  = 4.0 * m_h / K_j
        wθ_hom = sqrt(0.5 * (σ_req * σ_req + σ_req * sqrt(σ_req * σ_req + 4.0 * w0_j * w0_j)))
        w_hom4 = max((wθ_hom - (1.0 - θ) * old.w[j]) / θ, 0.0)
        wj < 0.65 * max(w_core, w_hom4) || continue

        dw_j  = sw_j * nk.gdir[idx_w]
        w_prv = (j <= length(w_prev_it)) ? w_prev_it[j] : wj
        is_schur_inv = (wj > 0.0 && dw_j < -0.10 * wj) ||
                       (wj <= 1.0e-4 * sw_j && w_prv > max(1.0, 5.0 * max(wj, 0.0)))
        if schur_only
            (f_neg && is_schur_inv) || continue
        else
            (is_schur_inv || is_subcrit_mid || dw_j > 0.05 * max(wj, 1.0)) || continue
        end

        w_lo_t = max(2.0 * max(wj, 0.0), 0.50 * w_core, 25.0)
        w_hi_t = min(max(1.25 * w_core, 1.15 * w_hom4), 0.05 * cs_j)
        w_tar  = clamp(max(0.90 * w_core, w_hom4), w_lo_t, max(w_lo_t, w_hi_t))
        w_tar > max(wj, 0.0) || continue
        return (j, w_tar, w_core, from_in)
    end
    return (0, 0.0, 0.0, true)
end

"""
Lift a nuclear convective boundary stalled in a subcritical Ledoux mixing S-curve fold (`F_tdc < 0`
while the `Y_nuc`-coupled Schur slope `dF_tdc/dw < 0` reverses the Newton step `Δw < 0` or crushes
line-search `α`, when implicit turbulent species diffusion `θ dt C_mix / m_h >= 1` erases the stabilizing
`∇_μ` barrier faster than convective heat flux flattens `∇_T`) onto the homogenized upper branch, followed
by exact tridiagonal `6g-nuc` `polish_ynuc_at_trial!` equilibration and full 43-equation verification.
Modifies only the Newton iterate (`old::OldStageData` and `residual!` are 100% untouched).
"""
@noinline function _lift_ledoux_conv_fold!(st_cand::SimState, st_base::SimState, old::OldStageData,
                                           nk::NKWorkspace, sc_it::NewtonScales,
                                           cfg::TitanConfig, bc::BoundarySpec, L::EqLayout,
                                           dt::Float64, θ::Float64,
                                           underflow_guard::Float64, trace_x_weight::Float64,
                                           δ_zero::Vector{Float64}, u_grid_prescribed, tpre_it,
                                           row_mer::Vector{Float64}, w_row::Vector{Float64},
                                           ω_mer::Vector{Float64}, merit0::Float64,
                                           w_prev_it::Vector{Float64},
                                           ledoux_lifted_mask::BitVector,
                                           schur_only::Bool)::Bool
    j_next = 2
    for _ in 1:4
        j_b, w_tar, w_core, from_in = _scan_ledoux_conv_fold(
            st_base, old, nk, sc_it, cfg, L, dt, θ, w_prev_it, ledoux_lifted_mask, schur_only, j_next)
        j_b > 0 || return false
        j_next = j_b + 1

        copyto!(st_cand, st_base)
        st_cand.w[j_b] = w_tar
        if from_in
            @inbounds for ji in 2:(j_b - 1)
                if max(st_cand.T[ji - 1], st_cand.T[ji]) >= 1.0e7 &&
                   old.w[ji] > 0.25 * w_core && st_cand.w[ji] < 0.35 * old.w[ji]
                    st_cand.w[ji] = max(st_cand.w[ji], 0.75 * old.w[ji])
                end
            end
        else
            @inbounds for jo in (j_b + 1):st_cand.nz
                max(st_cand.T[jo - 1], st_cand.T[jo]) >= 1.0e7 || break
                (old.w[jo] <= 0.0 && st_cand.w[jo] <= 0.0) && break
                if old.w[jo] > 0.25 * w_core && st_cand.w[jo] < 0.35 * old.w[jo]
                    st_cand.w[jo] = max(st_cand.w[jo], 0.75 * old.w[jo])
                end
            end
        end

        ok_r1 = try
            residual!(nk.R_try, δ_zero, st_cand, old, sc_it, cfg, bc, L, dt, θ;
                      u_grid_prescribed, eos_nuc_pre = tpre_it)
            all(isfinite, nk.R_try)
        catch e
            e isa EOSConvergenceError ? false : rethrow()
        end
        ok_r1 || continue

        polish_ynuc_at_trial!(st_cand, old, cfg, bc, L, dt, θ, ω_mer;
                              underflow_guard = underflow_guard, row_mer = row_mer,
                              trace_x_weight = trace_x_weight) || continue

        diag_chk = Dict{Symbol,Any}()
        ok_r2 = try
            residual!(nk.R_try, δ_zero, st_cand, old, sc_it, cfg, bc, L, dt, θ;
                      u_grid_prescribed, eos_nuc_pre = tpre_it, diag_out = diag_chk)
            all(isfinite, nk.R_try)
        catch e
            e isa EOSConvergenceError ? false : rethrow()
        end
        ok_r2 || continue

        sup_chk = get(diag_chk, :sup_if, nothing)
        F_chk   = get(diag_chk, :F_tdc, nothing)
        has_sup = (sup_chk isa Vector{Float64} && length(sup_chk) >= j_b && sup_chk[j_b] > 0.0) ||
                  (F_chk   isa Vector{Float64} && length(F_chk)   >= j_b && F_chk[j_b]   < 0.0)
        has_sup || continue

        m2_tot    = 0.0
        m2_nonloc = 0.0
        kb_lo     = max(1, j_b - 2)
        kb_hi     = min(nk.nb, j_b + 1)
        @inbounds for kb in 1:nk.nb
            r0     = (kb - 1) * L.neqn
            is_loc = (kb_lo <= kb <= kb_hi)
            for eq in 1:L.neqn
                i    = r0 + eq
                s    = row_mer[i]
                r_sc = w_row[i] * (s > 0.0 ? nk.R_try[i] / s : nk.R_try[i])
                v2   = r_sc * r_sc
                m2_tot += v2
                !is_loc && (m2_nonloc += v2)
            end
        end
        m_tot    = sqrt(m2_tot)
        m_nonloc = sqrt(m2_nonloc)
        if !(isfinite(m_tot) && isfinite(m_nonloc) &&
             m_nonloc <= max(10.0 * merit0, 0.10) &&
             m_tot    <= max(500.0 * merit0, 5.0))
            continue
        end

        j_b <= length(ledoux_lifted_mask) && (ledoux_lifted_mask[j_b] = true)
        return true
    end
    return false
end

precompile(_scan_ledoux_conv_fold, (SimState, OldStageData, NKWorkspace, NewtonScales, TitanConfig, EqLayout, Float64, Float64, Vector{Float64}, BitVector, Bool, Int))
precompile(_lift_ledoux_conv_fold!, (SimState, SimState, OldStageData, NKWorkspace, NewtonScales, TitanConfig, BoundarySpec, EqLayout, Float64, Float64, Float64, Float64, Vector{Float64}, Vector{Float64}, LRespCache, Vector{Float64}, Vector{Float64}, Vector{Float64}, Float64, Vector{Float64}, BitVector, Bool))
precompile(_lift_ledoux_conv_fold!, (SimState, SimState, OldStageData, NKWorkspace, NewtonScales, TitanConfig, BoundarySpec, EqLayout, Float64, Float64, Float64, Float64, Vector{Float64}, Nothing, Nothing, Vector{Float64}, Vector{Float64}, Vector{Float64}, Float64, Vector{Float64}, BitVector, Bool))

@noinline function _scan_tdc_schur_fold(st_base::SimState, old::OldStageData, nk::NKWorkspace,
                                        sc_it::NewtonScales, cfg::TitanConfig, L::EqLayout,
                                        w_prev_it::Vector{Float64},
                                        lifted_mask::BitVector,
                                        schur_only::Bool,
                                        j_start::Int = 2)::Tuple{Int,Float64}
    (L.iw > 0 && cfg.convection.enabled && cfg.convection.fb_eps == 0.0 && cfg.solver.use_krylov) || return (0, 0.0)
    nz = st_base.nz
    @inbounds for j in max(2, j_start):nz
        (j <= length(lifted_mask) && lifted_mask[j]) && continue
        idx_w = (j - 1) * L.neqn + L.iw
        nk.floor_mask[idx_w] && continue
        sw_j = max(sc_it.s_w[j], 1.0e-10)
        wj   = st_base.w[j]

        w_adj_in  = j > 2  ? max(st_base.w[j - 1], old.w[j - 1]) : 0.0
        w_adj_out = j < nz ? max(st_base.w[j + 1], old.w[j + 1]) : 0.0
        w_adj     = max(w_adj_in, w_adj_out)
        has_adj   = w_adj >= max(10.0, 1.0e-3 * sw_j)
        if has_adj
            wj < 0.50 * w_adj || continue
        end

        f_thr = -1.0e-12 * max(abs(wj), 1.0e-6 * sw_j)
        (nk.F0_tdc[j] < f_thr || nk.R0[idx_w] < f_thr) || continue

        dw_j  = sw_j * nk.gdir[idx_w]
        w_prv = j <= length(w_prev_it) ? w_prev_it[j] : wj
        is_schur_inv = (wj > 0.0 && dw_j < -0.10 * wj) ||
                       (wj <= 1.0e-4 * sw_j && w_prv > max(1.0, 5.0 * max(wj, 0.0)))
        if schur_only || !has_adj
            is_schur_inv || continue
        else
            (is_schur_inv || (wj > 0.0 && dw_j > 2.0 * max(wj, 1.0))) || continue
        end
        return (j, w_adj)
    end
    return (0, 0.0)
end

"""
Principled 1D Coupled Schur-Complement Continuation across Subcritical TDC S-Curve Folds:
When an active or waking convective boundary face `j` has net positive drive (`F_tdc[j] < 0`) while the
coupled Schur derivative `dF_schur/dw_j < 0` is inverted (reversing the Newton step `Δw_j < 0` toward
`w = 0`, e.g. from counter-gradient overshoot cooling or ionization/composition feedback across `[w_fold1, w_fold2]`),
continue `(u(w_j), w_j)` across the negative-slope valley via short decoupled-band LW-preconditioned GMRES
relaxations with `w_j` pinned until `F_schur(w_hi) >= 0`, refine by secant + 24-vector Krylov polish onto the
positively-sloped upper root `F_schur(w_j*) = 0`, and verify on the full unmodified residual.
"""
@noinline function _lift_tdc_schur_fold!(st_cand::SimState, st_base::SimState, old::OldStageData,
                                         nk::NKWorkspace, sc_it::NewtonScales,
                                         cfg::TitanConfig, bc::BoundarySpec, L::EqLayout,
                                         dt::Float64, θ::Float64,
                                         underflow_guard::Float64, trace_x_weight::Float64,
                                         δ_zero::Vector{Float64}, u_grid_prescribed, tpre_it,
                                         row_mer::Vector{Float64}, w_row::Vector{Float64},
                                         ω_mer::Vector{Float64}, merit0::Float64,
                                         w_prev_it::Vector{Float64},
                                         lifted_mask::BitVector,
                                         schur_only::Bool)::Bool
    j_b, w_adj = _scan_tdc_schur_fold(st_base, old, nk, sc_it, cfg, L, w_prev_it, lifted_mask, schur_only, 2)
    j_b > 0 || return false
    j_b <= length(lifted_mask) && (lifted_mask[j_b] = true)

    n = nk.n
    idx_w = (j_b - 1) * L.neqn + L.iw
    fm_bak = copy(nk.floor_mask)
    δ_bak = copy(nk.δ)
    R_try_bak = copy(nk.R_try)
    s_band_bak = copy(nk.s_band)
    E_bak = ntuple(m -> copy(nk.E[m]), 5)

    @inbounds for i in 1:n
        w_row[i] <= 1.0e-8 && (nk.floor_mask[i] = true)
    end
    nk.floor_mask[idx_w] = true
    _decouple_floor_mask_band!(nk, L)
    if !factorize!(nk.penta, nk.E; fmask = nk.floor_mask)
        for m in 1:5
            copyto!(nk.E[m], E_bak[m])
        end
        copyto!(nk.floor_mask, fm_bak)
        return false
    end
    _pack_scale_vec!(nk.s_band, st_base, sc_it, L, nk.nb)
    ang_lw = (cfg.solver.precond_lw && L.ng >= 3) ?
             _angular_factor(nk, L, _lw_response(nk, st_base, old, sc_it, cfg, bc, L, dt, θ, u_grid_prescribed)) :
             nothing
    ωg_pin = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        ωg_pin[i] = nk.floor_mask[i] ? 0.0 : ω_mer[i]
    end
    p_sc   = Vector{Float64}(undef, n)
    Rf     = zeros(Float64, n)
    Ff     = zeros(Float64, st_base.nz + 1)
    st_cur = copy(st_base)
    st_lo  = copy(st_base)

    lcache_loc = tpre_it isa LRespCache ? LRespCache(st_base.nz) : nothing

    function _u_merit(Rvec::Vector{Float64})::Float64
        s2 = 0.0
        @inbounds for i in 1:n
            i == idx_w && continue
            s = row_mer[i]
            r_sc = w_row[i] * (s > 0.0 ? Rvec[i] / s : Rvec[i])
            s2 += r_sc * r_sc
        end
        return sqrt(s2)
    end

    function _relax_pinned_w!(st_c::SimState, w_val::Float64, n_passes::Int, gm_cap::Int, rtol_c::Float64)::Float64
        st_c.w[j_b] = w_val
        for _ in 1:n_passes
            sc_c = compute_scales(st_c, cfg; dt = dt, rad_therm_fixed = sc_it.rad_therm)
            epre_c = try
                precomp_nuc_eos(st_c, old, cfg, θ)
            catch e
                e isa EOSConvergenceError ? (return NaN) : rethrow()
            end
            _pack_scale_vec!(nk.s_cur, st_c, sc_c, L, nk.nb)
            @inbounds for i in 1:n
                p_sc[i] = clamp(nk.s_band[i] / max(nk.s_cur[i], 1.0e-300), 1.0e-6, 1.0e6)
            end
            ok_r = try
                residual!(Rf, δ_zero, st_c, old, sc_c, cfg, bc, L, dt, θ;
                          u_grid_prescribed, eos_nuc_pre = epre_c, tdc_F_out = Ff)
                all(isfinite, Rf)
            catch e
                e isa EOSConvergenceError ? false : rethrow()
            end
            ok_r || return NaN
            fill!(nk.δ, 0.0)
            gres_p = _gmres_solve!(nk.δ, nk, st_c, old, sc_c, cfg, bc, L, dt, θ, ωg_pin;
                                   angular = ang_lw, row_mer = row_mer, precond_scale = p_sc,
                                   rtol_override = rtol_c, u_grid_prescribed, eos_nuc_pre = epre_c,
                                   rhs = Rf, maxit_override = gm_cap)
            if (!gres_p.ok || gres_p.relres > 0.5) && ang_lw !== nothing
                fill!(nk.δ, 0.0)
                gres_p = _gmres_solve!(nk.δ, nk, st_c, old, sc_c, cfg, bc, L, dt, θ, ωg_pin;
                                       row_mer = row_mer, precond_scale = p_sc,
                                       rtol_override = rtol_c, u_grid_prescribed, eos_nuc_pre = epre_c,
                                       rhs = Rf, maxit_override = gm_cap)
            end
            all(isfinite, nk.δ) || return NaN
            nk.δ[idx_w] = 0.0
            _restrict_grid_step!(nk.δ, st_c, old, cfg, bc, L)
            _, dexp, _ = _measure_step_dmax(st_c, nk.δ, w_row, L, trace_x_weight, 1.0, sc_c;
                                            θdt = θ * dt, fmask = nk.floor_mask, remap_x = true,
                                            underflow_guard = underflow_guard)
            α0 = isfinite(dexp) ? min(1.0, 3.5 / max(dexp, 3.5)) : 0.25
            stepped = false
            for fac in (1.0, 0.5, 0.25, 0.125)
                mt = try
                    _trial_merit!(st_cand, st_c, nk, δ_zero, sc_c, old, cfg, bc, L, dt, θ,
                                  α0 * fac, underflow_guard, u_grid_prescribed, lcache_loc, row_mer, w_row;
                                  remap_x = true, exp_drain_x = false)
                catch
                    Inf
                end
                if isfinite(mt)
                    copyto!(st_c, st_cand)
                    st_c.w[j_b] = w_val
                    stepped = true
                    break
                end
            end
            stepped || return NaN
        end
        sc_c = compute_scales(st_c, cfg; dt = dt, rad_therm_fixed = sc_it.rad_therm)
        ok_f = try
            residual!(Rf, δ_zero, st_c, old, sc_c, cfg, bc, L, dt, θ;
                      u_grid_prescribed, eos_nuc_pre = lcache_loc, tdc_F_out = Ff)
            all(isfinite, Rf) && isfinite(Ff[j_b])
        catch
            false
        end
        return ok_f ? Ff[j_b] : NaN
    end

    w_lo  = max(st_base.w[j_b], 0.0)
    F_lo  = nk.F0_tdc[j_b] < 0.0 ? nk.F0_tdc[j_b] : nk.R0[idx_w]
    w_hi  = w_lo
    F_hi  = F_lo
    found = false
    w_max = max(1.25 * w_adj, 0.25 * sc_it.s_u[j_b])
    w_p   = max(5.0 * max(w_lo, 0.5), 5.0)
    n_pr  = 0
    while w_p <= w_max && n_pr < 8
        n_pr += 1
        Fp = _relax_pinned_w!(st_cur, w_p, 1, 8, 5.0e-4)
        if !isfinite(Fp)
            break
        elseif Fp >= 0.0
            w_hi  = w_p
            F_hi  = Fp
            found = true
            break
        else
            copyto!(st_lo, st_cur)
            w_lo = w_p
            F_lo = Fp
        end
        w_p *= 5.0
    end

    ok_lift = false
    if found && F_hi >= 0.0 && F_lo < 0.0 && w_hi > w_lo
        Fs = NaN
        for isec in 1:2
            denom = F_hi - F_lo
            w_sec = denom > 0.0 ? clamp((w_lo * F_hi - w_hi * F_lo) / denom,
                                        w_lo + 0.05 * (w_hi - w_lo),
                                        w_hi - 0.05 * (w_hi - w_lo)) : 0.5 * (w_lo + w_hi)
            copyto!(st_cur, st_lo)
            Fs = isec == 1 ? _relax_pinned_w!(st_cur, w_sec, 1, 10, 2.0e-4) :
                             _relax_pinned_w!(st_cur, w_sec, 2, 24, 2.0e-5)
            isfinite(Fs) || break
            if Fs < 0.0
                copyto!(st_lo, st_cur)
                w_lo = w_sec
                F_lo = Fs
            else
                w_hi = w_sec
                F_hi = Fs
            end
        end
        if isfinite(Fs)
            m_u   = _u_merit(Rf)
            m_tot = hypot(m_u, w_row[idx_w] * abs(Rf[idx_w]) / max(row_mer[idx_w], 1.0e-300))
            if isfinite(m_tot) &&
               (m_tot <= (1.0 - 1.0e-4) * merit0 ||
                (m_u <= max(5.0 * merit0, 2.0e-3) && m_tot <= max(100.0 * merit0, 2.0e-2)))
                copyto!(st_cand, st_cur)
                copyto!(nk.R_try, Rf)
                ok_lift = true
            end
        end
    end

    for m in 1:5
        copyto!(nk.E[m], E_bak[m])
    end
    copyto!(nk.floor_mask, fm_bak)
    copyto!(nk.s_band, s_band_bak)
    nk.have_saved_band = false
    if !ok_lift
        copyto!(nk.δ, δ_bak)
        copyto!(nk.R_try, R_try_bak)
        factorize!(nk.penta, nk.E; warm = true, fmask = nk.floor_mask)
    end
    return ok_lift
end
