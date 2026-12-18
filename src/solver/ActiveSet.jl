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
                                     fresh_band::Bool = false)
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
                if st.E[g, k] <= 1.0e-100 * escl
                    eq_e = L.iE0 + 2 * g - 1
                    r_e  = nk.R0[off + eq_e]
                    if r_e < 0.0
                        e_dd   = nk.E[3][eq_e, eq_e, k]
                        diag_e = e_dd > 0.0 ? (e_dd / max(st.E[g, k], 1.0e-300)) : 0.0
                        dE     = (-r_e) / max(dv_dt, diag_e)
                        if dE > 1.0e-16 * escl
                            st.E[g, k] = clamp(dE, 1.0e-15 * escl, 1.0e-12 * escl)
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
                    diag_x = e_dd > 0.0 ? (e_dd / max(xs, 1.0e-300)) : 0.0
                    dx     = (-r_x) / max(dm_dt, diag_x)
                    if dx > max(1.0e-16, 100.0 * xs)
                        x_lo = (s == I_HEP && L.ns >= I_HEPP) ? max(1.0e-15, 10.0 * min(st.x_chem[I_HEPP, k], 1.0e-11)) : 1.0e-15
                        st.x_chem[s, k] = clamp(dx, x_lo, 1.0e-10)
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
                        y_base = yk > 0.0 ? yk : 1.0e-30
                        e_dd   = nk.E[3][eq_y, eq_y, k]
                        diag_y = e_dd > 0.0 ? (e_dd / y_base) : 0.0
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
    res_cap  = 0.05 * max(tol, trueres)
    res_tol  = 0.05 * tol
    w_tr_cap = min(1.0e-4, res_cap)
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
               (has_ext && ((nk.R0[idx] > 0.0 && w_row[idx] <= w_tr_cap && d < -50.0) || (d < -50.0 && w_row[idx] <= 1.0e-8 && nk.R0[idx] >= 0.0)) && wr <= res_cap * rm)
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
            can_hold = !(isfinite(d) && d > 0.0 && nk.R0[idx] < 0.0)
            if (xs <= q_thr && d < 0.0) ||
               (at_ceil && d > 0.0) ||
               (has_ext && can_hold && nk.R0[idx] > 0.0 && d < -2.0 && old.x_chem[s, k] <= 0.0 && wr <= res_tol * rm) ||
               (has_ext && can_hold &&
                ((xs < 0.5 && nk.R0[idx] > 0.0 && w_row[idx] <= w_tr_cap && d < -50.0) ||
                 (xs < 0.5 && w_row[idx] <= 1.0e-8 && d < -50.0) ||
                 (xs > 0.99 && w_row[idx] <= w_tr_cap && abs(d) > 50.0) ||
                 (dead_trace && w_row[idx] <= w_tr_cap && abs(d) > 50.0)) &&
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
                   (has_ext && extended_isotopes && nk.R0[idx] > 0.0 && d < -2.0 && old.Y_nuc[i, k] <= 0.0 && wr <= res_tol * rm) ||
                   (has_ext && extended_isotopes &&
                    ((nk.R0[idx] > 0.0 && w_row[idx] <= w_tr_cap && d < -50.0) ||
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
                    ((nk.R0[idx] > 0.0 && w_row[idx] <= w_tr_cap && (d_neg || gd < -50.0)) ||
                     (nk.R0[idx] >= 0.0 && w_row[idx] <= 1.0e-8 && (d_neg || gd < -50.0))) &&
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
                can_hold = !(isfinite(gd) && gd > 0.0 && nk.R0[idx] < 0.0)
                if (xs <= q_thr && (d_neg || gd <= 0.0)) ||
                   (at_ceil && (d_pos || gd >= 0.0)) ||
                   (has_ext && can_hold && nk.R0[idx] > 0.0 && (d_neg || gd < -2.0) && old.x_chem[s, k] <= 0.0 && wr <= res_tol * rm) ||
                   (has_ext && can_hold &&
                    ((xs < 0.5 && nk.R0[idx] > 0.0 && w_row[idx] <= w_tr_cap && (d_neg || gd < -50.0)) ||
                     (xs < 0.5 && w_row[idx] <= 1.0e-8 && (d_neg || gd < -50.0)) ||
                     (xs > 0.99 && w_row[idx] <= w_tr_cap && (d_bad || abs(gd) > 50.0)) ||
                     (dead_trace && w_row[idx] <= w_tr_cap && (d_bad || abs(gd) > 50.0))) &&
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
                       (has_ext && extended_isotopes && nk.R0[idx] > 0.0 && (d_neg || gd < -2.0) && old.Y_nuc[i, k] <= 0.0 && wr <= res_tol * rm) ||
                       (has_ext && extended_isotopes &&
                        ((nk.R0[idx] > 0.0 && w_row[idx] <= w_tr_cap && (d_neg || gd < -50.0)) ||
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
            c_new = (c_req - (1.0 - θ) * c_old) / θ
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
            c_new = (c_req - (1.0 - θ) * c_old) / θ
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
            xHep_new = (xHep_req - (1.0 - θ) * old.x_chem[I_HEP, k]) / θ
            if xHep_req > 1.0e-7 && xHep_new > st.x_chem[I_HEP, k] && xHep_new < 0.5
                dx = xHep_new - st.x_chem[I_HEP, k]
                st.x_chem[I_HEP, k], st.x_chem[I_HEPP, k] = _clamp_simplex_pair(xHep_new, max(st.x_chem[I_HEPP, k] - dx, ug), ug)
                lifted = true
            end
        end
    end
    return lifted
end

"""
Lift a zone stalled at a discrete Eulerian photoionization-bleaching S-curve fold (`α_acc ≪ 1`, `merit1 ≈ merit0`,
while the exact GMRES Newton direction `nk.gdir` commands simultaneous `> 12×` ionizing-radiation + ionization jump
from an already-ionized interior neighbor `k - 1`, AND the physical incoming ionizing photon supply across face `k`
exceeds Case-B recombination + neutral-column ionization over `θ dt`) across the half-ionized opacity barrier onto
the bleached upper branch. Modifies only the Newton iterate `st` (`old` and `residual!` are untouched).
"""
function _lift_bleaching_ifront_guess!(st::SimState, nk::NKWorkspace, cfg::TitanConfig,
                                       L::EqLayout, dt::Float64, θ::Float64, underflow_guard::Float64)
    (L.ng >= 3 && L.ns >= 4 && cfg.radiation.enabled && cfg.microphysics.kinetics == :primordial_coupled) || return false
    edges = cfg.radiation.edges_ev
    g_hi  = L.ng == 1 ? 1 : clamp(searchsortedlast(edges, 15.0) + 1, 1, L.ng)
    g_lw  = L.ng == 1 ? 1 : clamp(searchsortedlast(edges, 12.0) + 1, 1, L.ng)
    g_he1 = L.ng == 1 ? 1 : clamp(searchsortedlast(edges, 30.0) + 1, 1, L.ng)
    ug    = max(underflow_guard, 1.0e-300)
    sph   = is_spherical(cfg.mesh)
    θdt   = max(θ * dt, 1.0e-30)
    has_nuc = L.ny == NNUC_NS && st.nnuc == NNUC_NS
    lifted = false
    @inbounds for k in 2:st.nz
        off    = (k - 1) * L.neqn
        eq_eh  = L.iE0 + 2 * g_hi - 1
        d_eh   = nk.gdir[off + eq_eh]
        d_xh   = nk.gdir[off + L.ix0 + I_HP]
        eq_ehe = L.iE0 + 2 * g_he1 - 1
        d_ehe  = nk.gdir[off + eq_ehe]
        d_xhe  = nk.gdir[off + L.ix0 + I_HEP]
        r_eh   = nk.R0[off + eq_eh]
        r_xh   = nk.R0[off + L.ix0 + I_HP]
        r_ehe  = nk.R0[off + eq_ehe]
        r_xhe  = nk.R0[off + L.ix0 + I_HEP]
        h_in_ion  = st.x_chem[I_HP, k - 1] > 0.99
        he_in_ion = (st.x_chem[I_HEP, k - 1] + st.x_chem[I_HEPP, k - 1]) > 0.50
        h_cand = h_in_ion && st.x_chem[I_HP, k] < 0.90 && (
            (d_eh > 12.0 && d_xh > 12.0 && st.E[g_hi, k - 1] > 20.0 * max(st.E[g_hi, k], 1.0e-300)) ||
            (d_eh < -8.0 && d_xh < -8.0 && st.E[g_hi, k - 1] > 200.0 * max(st.E[g_hi, k], 1.0e-300) &&
             r_eh < 0.0 && r_xh < 0.0)
        )
        he_cand = he_in_ion && (st.x_chem[I_HEP, k] + st.x_chem[I_HEPP, k]) < 0.90 && (
            (d_ehe > 12.0 && d_xhe > 12.0 && st.E[g_he1, k - 1] > 20.0 * max(st.E[g_he1, k], 1.0e-300)) ||
            (d_ehe < -8.0 && d_xhe < -8.0 && st.E[g_he1, k - 1] > 200.0 * max(st.E[g_he1, k], 1.0e-300) &&
             r_ehe < 0.0 && r_xhe < 0.0)
        )
        (h_cand || he_cand) || continue

        # Physical incoming ionizing photon-budget gate at face k: never bleach a recombining or D-type stalled shell!
        Ak  = face_area(st.r[k], sph)
        dVk = zone_volume(st.r[k], st.r[k + 1], sph)
        Yk  = has_nuc ? view(st.Y_nuc, :, k) : nothing
        _, _, X_k, Y_k = comp_moments(cfg, Yk)
        nH_k    = max(st.rho[k] * X_k / M_H,  1.0e-30)
        nHe_k   = max(st.rho[k] * Y_k / M_HE, 1.0e-30)
        ne_full = nH_k + nHe_k
        Ndot_in_H  = 0.0
        Ndot_in_He = 0.0
        for g in g_hi:L.ng
            elo_g = g == 1 ? 13.6 : max(edges[g - 1], 13.6)
            ehi_g = g == L.ng ? 2.5 * elo_g : max(edges[g], elo_g)
            hnu_g = sqrt(elo_g * ehi_g) * EV_ERG
            f_ub  = max(st.F[g, k], 0.5 * C_LIGHT * st.E[g, k - 1])
            f_ub > 0.0 || continue
            nd_g = (Ak * f_ub) / hnu_g
            Ndot_in_H += nd_g
            g >= g_he1 && (Ndot_in_He += nd_g)
        end
        neu_H  = max(1.0 - st.x_chem[I_HP, k], 0.0)
        neu_He = max(1.0 - st.x_chem[I_HEP, k] - st.x_chem[I_HEPP, k], 0.0)
        Ndot_req_H  = 1.5 * (2.6e-13 * nH_k  * ne_full * dVk + nH_k  * neu_H  * dVk / θdt)
        Ndot_req_He = 1.5 * (2.7e-13 * nHe_k * ne_full * dVk + nHe_k * neu_He * dVk / θdt)

        h_bleach  = h_cand  && (Ndot_in_H  > Ndot_req_H)
        he_bleach = he_cand && (Ndot_in_He > Ndot_req_He)
        (h_bleach || he_bleach) || continue

        rk  = st.r[k]
        rk1 = max(st.r[k + 1], 1.0e-30)
        dil = rk > 0.0 ? clamp((rk / rk1)^2, 0.1, 1.0) : 0.5
        for g in g_lw:L.ng
            st.E[g, k] = max(st.E[g, k], dil * st.E[g, k - 1])
            g <= size(st.E_lo, 1) && (st.E_lo[g, k] = 0.0)
        end
        rho_rat = clamp(st.rho[k] / max(st.rho[k - 1], 1.0e-300), 0.05, 20.0)
        if h_bleach || (he_bleach && h_in_ion && Ndot_in_H > Ndot_req_H)
            cH_km1 = max(1.0 - st.x_chem[I_HP, k - 1] - st.x_chem[I_H2, k - 1], 1.0e-8)
            cH_cur = max(1.0 - st.x_chem[I_HP, k]     - st.x_chem[I_H2, k],     1.0e-8)
            cH_up  = min(max(cH_km1 * rho_rat / dil, 1.0e-7), 1.0e-5, 0.25 * cH_cur)
            if cH_up < cH_cur
                xH2_up = min(st.x_chem[I_H2, k], 1.0e-20)
                st.x_chem[I_HP, k], st.x_chem[I_H2, k] = _clamp_simplex_pair(1.0 - xH2_up - cH_up, xH2_up, ug)
                if L.ns >= 6
                    xHD_up = min(st.x_chem[I_HD, k], 1.0e-20)
                    st.x_chem[I_DP, k], st.x_chem[I_HD, k] = _clamp_simplex_pair(1.0 - xHD_up - cH_up, xHD_up, ug)
                end
            end
        end
        if he_bleach || (h_bleach && Ndot_in_He > Ndot_req_He && (st.x_chem[I_HEP, k - 1] + st.x_chem[I_HEPP, k - 1]) > 0.90 && abs(d_xhe) > 8.0)
            cHe_km1 = max(1.0 - st.x_chem[I_HEP, k - 1] - st.x_chem[I_HEPP, k - 1], 1.0e-7)
            cHe_cur = max(1.0 - st.x_chem[I_HEP, k]     - st.x_chem[I_HEPP, k],     1.0e-7)
            cHe_up  = min(max(cHe_km1 * rho_rat / dil, 1.0e-6), 1.0e-4, 0.25 * cHe_cur)
            if cHe_up < cHe_cur
                xHepp_cur = min(st.x_chem[I_HEPP, k], 1.0 - 2.0 * cHe_up)
                st.x_chem[I_HEP, k], st.x_chem[I_HEPP, k] = _clamp_simplex_pair(1.0 - xHepp_cur - cHe_up, xHepp_cur, ug)
            end
        end
        st.T[k] = max(st.T[k], 0.90 * min(st.T[k - 1], 1.5e4))
        lifted = true
    end
    return lifted
end
