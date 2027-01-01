"""
Assemble the block-pentadiagonal preconditioner `E = (Em2, Em1, E00, Ep1, Ep2)`
at `δ = 0` using 5-color ForwardDiff with unified fixed chunk width `_BAND_CHUNK = 25`
(using single-pass passive-isotope Schur compression when `precond_only = true` and coupled nuclear isotopes are passive below nuclear burning, or chunked 25-lane passes otherwise).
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
    fill!(nk.F0_tdc, 0.0)
    for m in 1:5
        fill!(nk.EF_tdc[m], 0.0)
    end
    recorded_R0 = false

    use_fast25 = precond_only &&
                 cfg.solver.precond_schur_nuc &&
                 cfg.microphysics.kinetics == :primordial_coupled &&
                 L.ny > 0 &&
                 (neqn - L.ny) <= (_BAND_CHUNK - 1) &&
                 L.ny <= _BAND_CHUNK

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
            # A compressed column loses the isotope cross-derivatives.
            # Retain the full block whenever burning can be active at
            # the stage temperature, bounded by the two endpoints.
            max(st.T[cb], old.T[cb]) >= NUCLEAR_MIN_T && return true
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
            if cfg.hydro.balanced_isotope_flux && st.nnuc > 0
                k_lo = max(1, cb - 2)
                k_hi = min(st.nz, cb + 2)
                has_o = size(old.Y_nuc, 1) == st.nnuc && size(old.Y_nuc, 2) >= k_hi
                @inbounds for k in k_lo:k_hi
                    k == cb && continue
                    for i in 1:st.nnuc
                        st.Y_nuc[i, k] != st.Y_nuc[i, cb] && return true
                        (has_o && old.Y_nuc[i, k] != old.Y_nuc[i, cb]) && return true
                    end
                end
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

        D25 = _NKBandDual
        δd25 = resize!(nk.δd_band, n)
        Rd25 = resize!(nk.Rd_band, n)
        Fd25 = resize!(nk.Fd_band, nb)
        zero_p25 = _BAND_ZERO_P
        unit_p25 = _BAND_UNIT_P
        p_lane = _BAND_CHUNK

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
                @inbounds for cb in color:5:nb
                    fix_r_cb = fixed_radius(cfg, bc, cb, nb) && (st.r[cb] == old.r[cb])
                    for o in -2:2
                        kb = cb - o
                        (1 <= kb <= nb) || continue
                        p = partials(Fd25[kb])
                        MF = nk.EF_tdc[o + 3]
                        mx = nk.Fjmax[kb]
                        for jc in 1:mc
                            col_eq = core_eqs[jc]
                            MF[col_eq, kb] = p[jc]
                            (fix_r_cb && col_eq == L.ir) && continue
                            a = abs(p[jc]); a > mx && (mx = a)
                        end
                        if !is_hot_nuc(cb)
                            a_p = abs(p[p_lane]); a_p > mx && (mx = a_p)
                        end
                        nk.Fjmax[kb] = mx
                    end
                end
            end
            if !recorded_R0
                @inbounds for i in 1:n
                    nk.R0[i] = value(Rd25[i])
                end
                if ltdc
                    @inbounds for kb in 1:nb
                        nk.F0_tdc[kb] = value(Fd25[kb])
                    end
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
                            MF = nk.EF_tdc[o + 3]
                            mx = nk.Fjmax[kb]
                            for iy in 1:L.ny
                                MF[L.iy0 + iy, kb] = p[iy]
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
    δd = resize!(nk.δd_band, n)
    Rd = resize!(nk.Rd_band, n)
    Fd = resize!(nk.Fd_band, nb)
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
                @inbounds for cb in color:5:nb
                    fix_r_cb = fixed_radius(cfg, bc, cb, nb) && (st.r[cb] == old.r[cb])
                    for o in -2:2
                        kb = cb - o
                        (1 <= kb <= nb) || continue
                        p = partials(Fd[kb])
                        MF = nk.EF_tdc[o + 3]
                        mx = nk.Fjmax[kb]
                        for jj in 1:nch
                            col_eq = j0 + jj - 1
                            MF[col_eq, kb] = p[jj]
                            (fix_r_cb && col_eq == L.ir) && continue
                            a = abs(p[jj]); a > mx && (mx = a)
                        end
                        nk.Fjmax[kb] = mx
                    end
                end
            end
            if !recorded_R0
                @inbounds for i in 1:n
                    nk.R0[i] = value(Rd[i])
                end
                if ltdc
                    @inbounds for kb in 1:nb
                        nk.F0_tdc[kb] = value(Fd[kb])
                    end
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
