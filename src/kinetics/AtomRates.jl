# ------------------------------------------------------------------------------
# Quintic-Hermite spline table in ln(T) + thread-local `_TBlock`.
# Pre-exponential downward/spontaneous/stimulated integrals are `C²`-interpolated in `u = ln(T)` while
# reverse/upward/photoionization counterparts are reconstructed via exact Milne/Boltzmann identities,
# preserving `< 10⁻¹⁴` LTE detailed balance and eliminating the 66 MiB `_SHARDED_TCACHE` + heap `_TBlock`s.
# ------------------------------------------------------------------------------
const _TTAB_TMIN   = 30.0
const _TTAB_TMAX   = 1.0e8
const _TTAB_NINT   = 512
const _TTAB_UMIN   = log(_TTAB_TMIN)
const _TTAB_UMAX   = log(_TTAB_TMAX)
const _TTAB_DU     = (_TTAB_UMAX - _TTAB_UMIN) / _TTAB_NINT
const _TTAB_DU2    = _TTAB_DU * _TTAB_DU
const _TTAB_INV_DU = 1.0 / _TTAB_DU
const _TTAB_TKNOT  = Float64[exp(_TTAB_UMIN + (k - 1) * _TTAB_DU) for k in 1:(_TTAB_NINT + 1)]
const _TTAB_INVT   = Float64[1.0 / T for T in _TTAB_TKNOT]

@inline function _store_jet2_knot!(knots::Matrix{Float64}, r::Int, k_knot::Int, v::_Jet2)
    v0 = ForwardDiff.value(v)
    v1 = ForwardDiff.partials(v)[1]
    base = 3 * (r - 1)
    @inbounds begin
        knots[base + 1, k_knot] = ForwardDiff.value(v0)
        knots[base + 2, k_knot] = ForwardDiff.value(v1) * _TTAB_DU
        knots[base + 3, k_knot] = ForwardDiff.partials(v1)[1] * _TTAB_DU2
    end
    return nothing
end

@inline function _eval_qh_row(knots::Matrix{Float64}, idx::Int, r::Int,
                              ::V, h10::V, h20::V, h01::V, h11::V, h21::V) where {V}
    b = 3 * (r - 1)
    @inbounds begin
        y0 = knots[b + 1, idx]
        return y0 + (h01 * (knots[b + 1, idx + 1] - y0) +
                     h10 * knots[b + 2, idx] + h11 * knots[b + 2, idx + 1] +
                     h20 * knots[b + 3, idx] + h21 * knots[b + 3, idx + 1])
    end
end

function _build_trate_table(cr::CRAtom)
    N  = cr.N
    ng = cr.ng
    pstride = ng > 0 ? 4 : 2

    coll_rows = zeros(Int, length(cr.colls))
    r_cur = 0
    for (k, cl) in enumerate(cr.colls)
        if cl.kind != UInt8(3)
            r_cur += 1
            coll_rows[k] = r_cur
        end
    end
    ion_row0 = r_cur
    r_cur += N
    pan_row0 = r_cur

    pan_E_lo = Float64[]; pan_chi = Float64[]; pan_E_a = Float64[]
    for i in 1:N, pan in cr.bf_panels[i]
        E_lo = pan.E_lo_erg
        χ_i  = cr.χ[i]
        push!(pan_E_lo, E_lo)
        push!(pan_chi,  χ_i)
        push!(pan_E_a,  max(E_lo, χ_i))
    end
    n_pan = length(pan_E_lo)
    r_cur += pstride * n_pan
    tail_row0 = r_cur

    tl_ti = Int[]; tl_E_lo = Float64[]; tl_chi = Float64[]; tl_E_a = Float64[]; tl_E_min = Float64[]
    if !isempty(cr.rec_tail)
        edges_t = cr.tail_edges_erg
        ngt = length(edges_t) + 1
        for (ish, sh) in enumerate(cr.rec_tail), g in 1:ngt
            E_hi = g < ngt ? edges_t[g] : Inf
            E_hi <= sh.χ && continue
            E_lo = g > 1 ? edges_t[g - 1] : 0.0
            push!(tl_ti,    (ish - 1) * ngt + g)
            push!(tl_E_lo,  E_lo)
            push!(tl_chi,   sh.χ)
            push!(tl_E_a,   max(E_lo, sh.χ))
            push!(tl_E_min, min(E_lo, sh.χ))
        end
    end
    n_tl_act = length(tl_ti)
    n_rows   = tail_row0 + pstride * n_tl_act
    knots    = Matrix{Float64}(undef, 3 * n_rows, _TTAB_NINT + 1)

    jx_buf = Vector{_Jet2}(undef, length(cr.jexc))
    ji_buf = Vector{_Jet2}(undef, length(cr.jion))
    d1_one = _Jet1(1.0, ForwardDiff.Partials((0.0,)))

    for k_knot in 1:(_TTAB_NINT + 1)
        u_k   = _TTAB_UMIN + (k_knot - 1) * _TTAB_DU
        u_jet = _Jet2(_Jet1(u_k, ForwardDiff.Partials((1.0,))), ForwardDiff.Partials((d1_one,)))
        T1      = exp(u_jet)
        inv_kT1 = one(_Jet2) / (K_BOLTZ * T1)
        inv_sT1 = one(_Jet2) / sqrt(T1)

        # 1. Collisions
        @inbounds for j in eachindex(cr.jexc)
            jx_buf[j] = _johnson_exc_eval(cr.jexc[j], T1)
        end
        @inbounds for (k, cl) in enumerate(cr.colls)
            rk = coll_rows[k]
            rk == 0 && continue
            q_dn1 = if cl.kind == UInt8(1)
                Υ1 = zero(_Jet2)
                for scp in cl.scups
                    Υ1 += chianti_ups(scp, T1)
                end
                8.629e-6 * Υ1 * cl.scale * inv_sT1
            elseif cl.kind == UInt8(2)
                jx_buf[cl.jidx] * cl.scale
            else
                y1 = cl.ΔE * inv_kT1
                ((1.2521e-4 * inv_sT1) * (CHI_H_ERG / cl.ΔE) * cl.scale * 0.2 * expE1(y1)) / cl.g_ratio
            end
            _store_jet2_knot!(knots, rk, k_knot, q_dn1)
        end

        # 2. Ionizations
        @inbounds for j in eachindex(cr.jion)
            ji_buf[j] = _johnson_ion_eval(cr.jion[j], T1)
        end
        @inbounds for i in 1:N
            io = cr.ions[i]
            q_ne1 = io.kind == UInt8(1) ?
                voronov_pref(T1, io.χ, io.Z == 0 ? VORONOV97_HE1 : voronov_hydrogenic_par(io.Z)) :
                ji_buf[io.jidx]
            _store_jet2_knot!(knots, ion_row0 + i, k_knot, q_ne1)
        end

        # 3. Bound-free panels
        p_idx = 0
        @inbounds for i in 1:N, pan in cr.bf_panels[i]
            p_idx += 1
            E_a  = pan_E_a[p_idx]
            S_sp = zero(_Jet2); SE_sp = zero(_Jet2)
            S_st = zero(_Jet2); SE_st = zero(_Jet2)
            hνv = pan.hν; w4v = pan.w4πσ; w4hv = pan.w4πσ_hν; Bpv = pan.Bpref
            for q in eachindex(hνv)
                hν = hνv[q]
                du = (hν - E_a) * inv_kT1
                pval(du) > 700.0 && continue
                e_u = exp(-du)
                be  = Bpv[q] * e_u
                w4  = w4v[q]; w4h = w4hv[q]
                S_sp  += w4h * be
                SE_sp += w4  * be
                if ng > 0
                    x  = hν * inv_kT1
                    om = pval(x) > 700.0 ? one(_Jet2) : -expm1(-x)
                    bst = (be * e_u) / om
                    S_st  += w4h * bst
                    SE_st += w4  * bst
                end
            end
            rp = pan_row0 + pstride * (p_idx - 1)
            _store_jet2_knot!(knots, rp + 1, k_knot, S_sp)
            _store_jet2_knot!(knots, rp + 2, k_knot, SE_sp)
            if ng > 0
                _store_jet2_knot!(knots, rp + 3, k_knot, S_st)
                _store_jet2_knot!(knots, rp + 4, k_knot, SE_st)
            end
        end

        # 4. Rydberg tail pieces
        if !isempty(cr.rec_tail)
            edges_t = cr.tail_edges_erg
            ngt = length(edges_t) + 1
            m_idx = 0
            @inbounds for (ish, sh) in enumerate(cr.rec_tail)
                beta1 = sh.χ * inv_kT1
                sc1   = one(_Jet2) / (one(_Jet2) + beta1)
                for g in 1:ngt
                    E_hi = g < ngt ? edges_t[g] : Inf
                    E_hi <= sh.χ && continue
                    m_idx += 1
                    E_lo = tl_E_lo[m_idx]
                    w_lo = max(E_lo / sh.χ - 1.0, 0.0)
                    ξ_b  = isfinite(E_hi) ? (E_hi / sh.χ - 1.0 - w_lo) / ((E_hi / sh.χ - 1.0 - w_lo) + sc1) : one(_Jet2)
                    T_sp = zero(_Jet2); TE_sp = zero(_Jet2)
                    T_st = zero(_Jet2); TE_st = zero(_Jet2)
                    for q in 1:8
                        xi   = ξ_b * _GL8_X[q]; wi = ξ_b * _GL8_W[q]
                        om   = 1.0 - xi
                        dw   = sc1 * (xi / om)
                        opw1 = one(_Jet2) + (w_lo + dw)
                        gbf  = _gaunt_bf_seaton(sh.n_eff, sh.Z_eff, sh.ν_th * opw1)
                        jac1 = sc1 / (om * (om * (1.0 + w_lo) + sc1 * xi))
                        t_core = wi * gbf * jac1
                        hν1    = sh.χ * opw1
                        e_dw   = _exp_neg_safe(beta1 * dw)
                        t_sp_s = t_core * e_dw
                        T_sp  += t_sp_s
                        TE_sp += t_sp_s * hν1
                        if ng > 0
                            u1 = beta1 * opw1
                            inv_om_u = one(_Jet2) / (pval(u1) > 700.0 ? one(_Jet2) : -expm1(-u1))
                            t_st_s = (t_sp_s * e_dw) * inv_om_u
                            T_st  += t_st_s
                            TE_st += t_st_s * hν1
                        end
                    end
                    rt = tail_row0 + pstride * (m_idx - 1)
                    _store_jet2_knot!(knots, rt + 1, k_knot, T_sp)
                    _store_jet2_knot!(knots, rt + 2, k_knot, TE_sp)
                    if ng > 0
                        _store_jet2_knot!(knots, rt + 3, k_knot, T_st)
                        _store_jet2_knot!(knots, rt + 4, k_knot, TE_st)
                    end
                end
            end
        end
    end

    return _TRateTable(coll_rows, ion_row0, pan_row0, n_pan, pan_E_lo, pan_chi, pan_E_a,
                       tail_row0, n_tl_act, tl_ti, tl_E_lo, tl_chi, tl_E_a, tl_E_min, n_rows, knots)
end

@inline function _get_trate_table(cr::CRAtom)
    t = cr.ttab[]
    t !== nothing && return t
    lock(cr.ttab_lck)
    try
        t2 = cr.ttab[]
        t2 !== nothing && return t2
        built = _build_trate_table(cr)
        cr.ttab[] = built
        return built
    finally
        unlock(cr.ttab_lck)
    end
end

struct _TCacheShard
    lck::Threads.SpinLock
    d64::Dict{Tuple{Int,UInt64},_TBlock{Float64}}
    d1::Dict{Tuple{Int,UInt64},_TBlock{_Jet1}}
    d2::Dict{Tuple{Int,UInt64},_TBlock{_Jet2}}
    dx::Dict{DataType,Any}
end
const _SHARDED_TCACHE = _TCacheShard[]

function clear_tcache!()
    for cr_tup in (DEFAULT_CR_MG6, DEFAULT_CR_GREY, DEFAULT_CR_ZERO)
        for cr in cr_tup
            Base.@lock cr.ttab_lck (cr.ttab[] = nothing)
        end
    end
    fill!(_SLOT_TBLK_J1, nothing)
    fill!(_SLOT_PLU, nothing)
    pop!(task_local_storage(), :titan_tblk_j1_set, nothing)
    pop!(task_local_storage(), :titan_atom_plu_set, nothing)
    for d in _SLOT_ATOM_WS
        for ws in values(d)
            for b in ws.b64; b.last_uid = 0; end
            for b in ws.bd1; b.last_uid = 0; end
            for b in ws.bd2; b.last_uid = 0; end
            empty!(ws.bx)
        end
    end
    return nothing
end

function _eval_ttab_pan_tail!(blk::_TBlock{V}, tab::_TRateTable, cr::CRAtom, T1::V) where {V}
    ng      = cr.ng
    pstride = ng > 0 ? 4 : 2
    inv_kT1 = one(V) / (K_BOLTZ * T1)

    idx = clamp(floor(Int, (log(Float64(pval(T1))) - _TTAB_UMIN) * _TTAB_INV_DU) + 1, 1, _TTAB_NINT)
    t   = log1p((T1 - @inbounds(_TTAB_TKNOT[idx])) * @inbounds(_TTAB_INVT[idx])) * _TTAB_INV_DU
    t2  = t * t
    t3  = t2 * t
    t4  = t2 * t2
    t5  = t3 * t2
    h01 = 10.0 * t3 - 15.0 * t4 + 6.0 * t5
    h00 = one(V) - h01
    h10 = t - 6.0 * t3 + 8.0 * t4 - 3.0 * t5
    h11 = -4.0 * t3 + 7.0 * t4 - 3.0 * t5
    h20 = 0.5 * t2 - 1.5 * t3 + 1.5 * t4 - 0.5 * t5
    h21 = 0.5 * (t3 - 2.0 * t4 + t5)

    blk.tab_idx = idx
    blk.h00 = h00; blk.h10 = h10; blk.h20 = h20
    blk.h01 = h01; blk.h11 = h11; blk.h21 = h21

    knots = tab.knots
    zV    = zero(V)

    @inbounds for p in 1:tab.n_pan
        rp    = tab.pan_row0 + pstride * (p - 1)
        E_lo  = tab.pan_E_lo[p]
        χ_i   = tab.pan_chi[p]
        E_a   = tab.pan_E_a[p]
        S_sp  = _eval_qh_row(knots, idx, rp + 1, h00, h10, h20, h01, h11, h21)
        SE_sp = _eval_qh_row(knots, idx, rp + 2, h00, h10, h20, h01, h11, h21)
        e_χ   = E_a == χ_i ? one(V) : _exp_neg_safe((E_a - χ_i) * inv_kT1)
        b     = 6 * (p - 1)
        blk.pan[b + 2] = e_χ * S_sp
        blk.pan[b + 5] = e_χ * SE_sp
        if ng > 0
            S_st   = _eval_qh_row(knots, idx, rp + 3, h00, h10, h20, h01, h11, h21)
            SE_st  = _eval_qh_row(knots, idx, rp + 4, h00, h10, h20, h01, h11, h21)
            e_lo   = E_a == E_lo ? one(V) : _exp_neg_safe((E_a - E_lo) * inv_kT1)
            e_a    = _exp_neg_safe(E_a * inv_kT1)
            e_both = e_lo * e_χ
            blk.pan[b + 1] = e_lo * (S_sp  + e_a * S_st)
            blk.pan[b + 3] = e_both * S_st
            blk.pan[b + 4] = e_lo * (SE_sp + e_a * SE_st)
            blk.pan[b + 6] = e_both * SE_st
        else
            blk.pan[b + 1] = zV; blk.pan[b + 3] = zV
            blk.pan[b + 4] = zV; blk.pan[b + 6] = zV
        end
    end

    if !isempty(cr.rec_tail)
        # Shift both inverse moments by exp(-χref/kT), where χref
        # is the largest tail binding. The remaining top-level factor
        # is exp(-(χtop-χref)/kT). Neither exponential grows in a
        # cold gas, even for groups lying above a Rydberg threshold.
        χref = first(cr.rec_tail).χ
        e_ref = ng > 0 ? _exp_neg_safe(χref * inv_kT1) : zero(V)
        fill!(blk.tv, false)
        @inbounds for m in 1:tab.n_tl_act
            ti   = tab.tl_ti[m]
            E_lo = tab.tl_E_lo[m]
            sh_χ = tab.tl_chi[m]
            E_a  = tab.tl_E_a[m]
            d_χ  = (E_a - sh_χ) * inv_kT1
            (ng == 0 && pval(d_χ) > 700.0) && continue
            rt    = tab.tail_row0 + pstride * (m - 1)
            T_sp  = _eval_qh_row(knots, idx, rt + 1, h00, h10, h20, h01, h11, h21)
            TE_sp = _eval_qh_row(knots, idx, rt + 2, h00, h10, h20, h01, h11, h21)
            e_χ   = E_a == sh_χ ? one(V) : _exp_neg_safe(d_χ)
            b     = 6 * (ti - 1)
            blk.tl[b + 1] = e_χ * T_sp
            blk.tl[b + 4] = e_χ * TE_sp
            if ng > 0
                T_st   = _eval_qh_row(knots, idx, rt + 3, h00, h10, h20, h01, h11, h21)
                TE_st  = _eval_qh_row(knots, idx, rt + 4, h00, h10, h20, h01, h11, h21)
                e_lo   = E_a == E_lo ? one(V) : _exp_neg_safe((E_a - E_lo) * inv_kT1)
                E_min  = tab.tl_E_min[m]
                e_min  = E_min == 0.0 ? e_ref : _exp_neg_safe((χref - E_min) * inv_kT1)
                e_both = e_lo * e_χ
                acc_st = e_both * T_st
                ece_st = e_both * TE_st
                blk.tl[b + 2] = acc_st
                blk.tl[b + 3] = e_min * T_sp + e_ref * acc_st
                blk.tl[b + 5] = ece_st
                blk.tl[b + 6] = e_min * TE_sp + e_ref * ece_st
            else
                blk.tl[b + 2] = zV; blk.tl[b + 3] = zV
                blk.tl[b + 5] = zV; blk.tl[b + 6] = zV
            end
            blk.tv[ti] = true
        end
    end
    return blk
end

function _init_tblock!(blk::_TBlock{V}, ws::_AtomWS, cr::CRAtom, T1::V, tbits::UInt64) where {V}
    _ensure_tblock!(blk, cr)
    blk.last_uid   = cr.uid
    blk.last_tbits = tbits
    blk.last_t1    = T1
    blk.lam_e3     = _lam_e3(T1)
    blk.coll_done  = false
    blk.ion_done   = false
    blk.lines_done = false
    if !isempty(cr.rec_tail) && cr.ng > 0
        χref = first(cr.rec_tail).χ
        inv_kT1 = one(V) / (K_BOLTZ * T1)
        @inbounds for (kt, idx) in enumerate(cr.top_indices)
            blk.tail_inv[kt] = _exp_neg_safe((cr.χ[idx] - χref) * inv_kT1)
        end
    end
    Tv = Float64(pval(T1))
    if isfinite(Tv) && _TTAB_TMIN <= Tv < _TTAB_TMAX
        blk.use_tab = true
        _eval_ttab_pan_tail!(blk, _get_trate_table(cr), cr, T1)
    else
        blk.use_tab = false
        _tb_pan_tail!(blk, ws, cr, T1)
    end
    return blk
end

function _t_block(ws::_AtomWS, cr::CRAtom, T1::V) where {V}
    zslot = clamp(cr.Z + 1, 1, 3)
    blk   = _ws_tblk(ws, zslot, T1)
    if blk.last_uid == cr.uid && blk.last_t1 === T1
        return blk
    end
    return _init_tblock!(blk, ws, cr, T1, reinterpret(UInt64, Float64(pval(T1))))
end

@inline function _t_block_j1(ws::_AtomWS, cr::CRAtom, tval::Float64)::_TBlock{_Jet1}
    tbits = reinterpret(UInt64, tval)
    zslot = clamp(cr.Z + 1, 1, 3)
    h     = ((tbits * 0xbf58476d1ce4e5b9) ⊻ (tbits >> 32) ⊻ (UInt64(cr.uid) * 0x9e3779b97f4a7c15))
    sidx  = Int(h & _TBLK_J1_MASK)
    i0    = (sidx << 1) + 1
    i1    = i0 + 1
    tabs, lrus = _get_tblk_j1_table()
    tab   = @inbounds tabs[zslot]
    b0    = @inbounds tab[i0]
    if b0 !== nothing && b0.last_uid == cr.uid && b0.last_tbits == tbits
        @inbounds lrus[zslot][sidx + 1] = UInt8(1)
        return b0
    end
    b1    = @inbounds tab[i1]
    if b1 !== nothing && b1.last_uid == cr.uid && b1.last_tbits == tbits
        @inbounds lrus[zslot][sidx + 1] = UInt8(0)
        return b1
    end
    lru = @inbounds lrus[zslot]
    if b0 === nothing
        blk = _TBlock{_Jet1}()
        @inbounds tab[i0] = blk
        @inbounds lru[sidx + 1] = UInt8(1)
    elseif b1 === nothing
        blk = _TBlock{_Jet1}()
        @inbounds tab[i1] = blk
        @inbounds lru[sidx + 1] = UInt8(0)
    else
        w = @inbounds lru[sidx + 1]
        if w == UInt8(0)
            blk = b0
            @inbounds lru[sidx + 1] = UInt8(1)
        else
            blk = b1
            @inbounds lru[sidx + 1] = UInt8(0)
        end
    end
    T1 = _Jet1(tval, ForwardDiff.Partials{1,Float64}((1.0,)))
    return _init_tblock!(blk, ws, cr, T1, tbits)
end

function _tb_lines!(blk::_TBlock{V}, cr::CRAtom, T1::V) where {V}
    (blk.lines_done || cr.ng <= 0) && return blk
    # Match direct division in the compensated line-power reference. A rounded
    # reciprocal can dominate the small net power near detailed balance.
    kT1 = K_BOLTZ * T1
    oV = one(V)
    @inbounds for (kl, ln) in enumerate(cr.lines)
        g     = ln.g_line
        x     = ln.ΔE / kT1
        dx    = (ln.ΔE - cr.lo_ev[g] * EV_ERG) / kT1
        om    = pval(x) > 35.0 ? oV : -expm1(-x)
        boltz = _exp_neg_safe(dx)
        blk.line_boltz[kl] = boltz
        blk.line_om[kl]    = om
        blk.line_eom[kl]   = boltz / om
    end
    @inbounds for (kt, tp) in enumerate(cr.twoph)
        g   = tp.g_mid
        dx2 = (tp.ΔE - 2.0 * cr.lo_ev[g] * EV_ERG) / kT1
        blk.twoph_boltz[kt] = _exp_neg_safe(dx2)
    end
    blk.lines_done = true
    return blk
end

# collision coefficients (T-only part of every kind but Pengelly-Seaton)
function _tb_coll!(blk::_TBlock{V}, ws::_AtomWS, cr::CRAtom, T1::V) where {V}
    blk.coll_done && return blk
    inv_kT1 = one(T1) / (K_BOLTZ * T1)
    if blk.use_tab
        tab   = (cr.ttab[]::_TRateTable)
        knots = tab.knots
        crows = tab.coll_rows
        idx   = blk.tab_idx
        h00, h10, h20, h01, h11, h21 = blk.h00, blk.h10, blk.h20, blk.h01, blk.h11, blk.h21
        @inbounds for (k, cl) in enumerate(cr.colls)
            rk = crows[k]
            rk == 0 && continue
            qd = _eval_qh_row(knots, idx, rk, h00, h10, h20, h01, h11, h21)
            blk.qd[k] = qd
            blk.qu[k] = qd * cl.g_ratio * _exp_neg_safe(cl.ΔE * inv_kT1)
        end
        blk.coll_done = true
        return blk
    end
    inv_sT1 = one(T1) / sqrt(T1)
    scr = _ensure!(_scr(ws, T1), cr)
    @inbounds for k in eachindex(cr.jexc)
        scr.jx[k] = _johnson_exc_eval(cr.jexc[k], T1)
    end
    @inbounds for (k, cl) in enumerate(cr.colls)
        if cl.kind == UInt8(1)
            Υ1 = zero(T1)
            for scp in cl.scups
                Υ1 += chianti_ups(scp, T1)
            end
            q_dn1 = 8.629e-6 * Υ1 * cl.scale * inv_sT1
            blk.qd[k] = q_dn1
            blk.qu[k] = q_dn1 * cl.g_ratio * _exp_neg_safe(cl.ΔE * inv_kT1)
        elseif cl.kind == UInt8(2)
            q_ne1 = scr.jx[cl.jidx]
            q_dn1 = q_ne1 * cl.scale
            blk.qd[k] = q_dn1
            blk.qu[k] = q_dn1 * cl.g_ratio * _exp_neg_safe(cl.ΔE * inv_kT1)
        elseif cl.kind == UInt8(4)
            y1    = cl.ΔE * inv_kT1
            q_ne1 = (1.2521e-4 * inv_sT1) * (CHI_H_ERG / cl.ΔE) * cl.scale * 0.2 * expE1(y1)
            blk.qd[k] = q_ne1 / cl.g_ratio
            blk.qu[k] = q_ne1 * _exp_neg_safe(y1)
        end
    end
    blk.coll_done = true
    return blk
end

# collisional ionization coefficients
function _tb_ion!(blk::_TBlock{V}, ws::_AtomWS, cr::CRAtom, T1::V) where {V}
    blk.ion_done && return blk
    inv_kT1 = one(T1) / (K_BOLTZ * T1)
    if blk.use_tab
        tab   = (cr.ttab[]::_TRateTable)
        knots = tab.knots
        r0    = tab.ion_row0
        idx   = blk.tab_idx
        h00, h10, h20, h01, h11, h21 = blk.h00, blk.h10, blk.h20, blk.h01, blk.h11, blk.h21
        @inbounds for i in 1:cr.N
            qi = _eval_qh_row(knots, idx, r0 + i, h00, h10, h20, h01, h11, h21)
            blk.qi[i]  = qi
            blk.qiu[i] = qi * _exp_neg_safe(cr.χ[i] * inv_kT1)
        end
        blk.ion_done = true
        return blk
    end
    scr = _ensure!(_scr(ws, T1), cr)
    @inbounds for k in eachindex(cr.jion)
        scr.ji[k] = _johnson_ion_eval(cr.jion[k], T1)
    end
    @inbounds for i in 1:cr.N
        io = cr.ions[i]
        q_ne1 = if io.kind == UInt8(1)
            voronov_pref(T1, io.χ, io.Z == 0 ? VORONOV97_HE1 : voronov_hydrogenic_par(io.Z))
        else
            scr.ji[io.jidx]
        end
        blk.qi[i]  = q_ne1
        blk.qiu[i] = q_ne1 * _exp_neg_safe(cr.χ[i] * inv_kT1)
    end
    blk.ion_done = true
    return blk
end

# bound-free panel sums and tail quadrature sums
function _tb_pan_tail!(blk::_TBlock{V}, ws::_AtomWS, cr::CRAtom, T1::V) where {V}
    N = cr.N
    ng = cr.ng
    kT1     = K_BOLTZ * T1
    inv_kT1 = one(T1) / kT1
    sc = _ensure!(_scr(ws, T1), cr)

    # node factors, once per unique node set (levels of one shell share their nodes)
    @inbounds for set in cr.bf_sets
        Elo = set.E_lo_erg
        E_anchor = max(Elo, set.χ)
        sh_lo = _exp_neg_safe((E_anchor - Elo) * inv_kT1)
        sh_χ  = _exp_neg_safe((E_anchor - set.χ) * inv_kT1)
        sh_0  = _exp_neg_safe(E_anchor * inv_kT1)
        hνv = set.hν; Bpv = set.Bpref; off = set.off
        for q in eachindex(hνv)
            hν = hνv[q]
            du = (hν - E_anchor) * inv_kT1
            if pval(du) > 700.0
                sc.ok[off + q] = false
                continue
            end
            e_u   = exp(-du)
            ex_lo = e_u * sh_lo
            ex_χ  = e_u * sh_χ
            ex_0  = e_u * sh_0
            sc.ok[off + q] = true
            sc.ex[off + q] = ex_χ
            if ng > 0
                x = hν * inv_kT1
                om = pval(x) > 35.0 ? one(T1) : (pval(x) < 1e-2 ? -expm1(-x) : (one(T1) - ex_0))
                sc.fac[off + q] = Bpv[q] * ex_lo / om
            end
        end
    end

    pidx = 0
    @inbounds for i in 1:N
        for pan in cr.bf_panels[i]
            off = cr.bf_sets[pan.set].off
            hνv = pan.hν; w4v = pan.w4πσ; w4hv = pan.w4πσ_hν; Bpv = pan.Bpref
            r_p1 = zero(T1); a_sp1 = zero(T1); a_st1 = zero(T1)
            ie_a1 = zero(T1); ie_sp1 = zero(T1); ie_st1 = zero(T1)
            for q in eachindex(hνv)
                sc.ok[off + q] || continue
                ex_χ = sc.ex[off + q]
                Bp    = Bpv[q]
                w4  = w4v[q]
                w4h = w4hv[q]
                a_sp1  += w4h * Bp * ex_χ
                ie_sp1 += w4  * Bp * ex_χ
                if ng > 0
                    fac_abs = sc.fac[off + q]
                    r_p1   += w4h * fac_abs
                    a_st1  += w4h * fac_abs * ex_χ
                    ie_a1  += w4  * fac_abs
                    ie_st1 += w4  * fac_abs * ex_χ
                end
            end
            b = 6 * pidx
            blk.pan[b + 1] = r_p1;  blk.pan[b + 2] = a_sp1; blk.pan[b + 3] = a_st1
            blk.pan[b + 4] = ie_a1; blk.pan[b + 5] = ie_sp1; blk.pan[b + 6] = ie_st1
            pidx += 1
        end
    end

    if !isempty(cr.rec_tail)
        edges_t = cr.tail_edges_erg
        ngt = length(edges_t) + 1
        χref = first(cr.rec_tail).χ
        fill!(blk.tv, false)
        @inbounds for (ish, sh) in enumerate(cr.rec_tail)
            beta1 = sh.χ * inv_kT1
            sc1   = one(T1) / (one(T1) + beta1)
            for g in 1:ngt
                E_hi = g < ngt ? edges_t[g] : Inf
                E_hi <= sh.χ && continue
                E_lo = g > 1 ? edges_t[g - 1] : 0.0
                w_lo = max(E_lo / sh.χ - 1.0, 0.0)
                # spontaneous recombination ~ exp(-β w) is negligible beyond here (photoionization is not)
                ng == 0 && pval(beta1 * w_lo) > 700.0 && break
                ξ_b = isfinite(E_hi) ? (E_hi / sh.χ - 1.0 - w_lo) / ((E_hi / sh.χ - 1.0 - w_lo) + sc1) : one(T1)
                # Factor out the same binding as the interpolated
                # path. Evaluate differences before division by kT.
                photo_edge = (χref - min(E_lo, sh.χ)) * inv_kT1
                stim_edge = (sh.χ - min(E_lo, sh.χ)) * inv_kT1
                acc_sp1 = zero(T1); acc_st1 = zero(T1); acc_ph1 = zero(T1)
                ece_sp1 = zero(T1); ece_st1 = zero(T1); ece_ph1 = zero(T1)
                for q in 1:8
                    xi = ξ_b * _GL8_X[q]; wi = ξ_b * _GL8_W[q]
                    om = 1.0 - xi
                    dw = sc1 * (xi / om)
                    w1 = w_lo + dw
                    arg1 = beta1 * w1
                    opw1 = one(T1) + w1
                    gbf  = _gaunt_bf_seaton(sh.n_eff, sh.Z_eff, sh.ν_th * opw1)
                    jac1 = sc1 / (om * (om * (1.0 + w_lo) + sc1 * xi))
                    t_core = wi * gbf * jac1
                    hν1 = sh.χ * opw1
                    t_sp1 = t_core * _exp_neg_safe(arg1)
                    acc_sp1 += t_sp1
                    ece_sp1 += t_sp1 * hν1
                    if ng > 0
                        u1 = beta1 * opw1
                        inv_om_u = one(T1) / (pval(u1) > 35.0 ? one(T1) : -expm1(-u1))
                        t_st1 = t_sp1 * _exp_neg_safe(stim_edge + beta1 * dw) * inv_om_u
                        t_ph1 = t_core * _exp_neg_safe(photo_edge + beta1 * dw) * inv_om_u
                        acc_st1 += t_st1
                        ece_st1 += t_st1 * hν1
                        acc_ph1 += t_ph1
                        ece_ph1 += t_ph1 * hν1
                    end
                end
                ti = (ish - 1) * ngt + g
                b = 6 * (ti - 1)
                blk.tl[b + 1] = acc_sp1; blk.tl[b + 2] = acc_st1; blk.tl[b + 3] = acc_ph1
                blk.tl[b + 4] = ece_sp1; blk.tl[b + 5] = ece_st1; blk.tl[b + 6] = ece_ph1
                blk.tv[ti] = true
            end
        end
    end
    return blk
end

@inline function _fill_potekhin_dv!(ws::_AtomWS{S}, cr::CRAtom, ncs::S, α3::Float64) where {S}
    udv = cr.unique_dv_ub
    ndv = length(udv)
    wdv = ws.w_dv
    length(wdv) < ndv && resize!(wdv, ndv)
    @inbounds wdv[1] = one(S)
    ncs_α3 = ncs * α3
    if S <: ForwardDiff.Dual && !(ForwardDiff.valtype(S) <: ForwardDiff.Dual) && _is_poszero_partials(ncs)
        c_f = Float64(pval(ncs)) * α3
        @inbounds for k in 2:ndv
            arg_f = c_f * udv[k]
            wdv[k] = convert(S, arg_f > 700.0 ? 0.0 : exp(-arg_f))
        end
    else
        @inbounds for k in 2:ndv
            wdv[k] = _exp_neg_safe(ncs_α3 * udv[k])
        end
    end
    return wdv
end

@inline function _fill_potekhin_vub!(ws::_AtomWS{S}, cr::CRAtom, ncs::S, α3::Float64) where {S}
    uv  = cr.unique_v_ub
    nv  = length(uv)
    wv  = ws.w_vub
    length(wv) < nv && resize!(wv, nv)
    ncs_α3 = ncs * α3
    if S <: ForwardDiff.Dual && !(ForwardDiff.valtype(S) <: ForwardDiff.Dual) && _is_poszero_partials(ncs)
        c_f = Float64(pval(ncs)) * α3
        @inbounds for k in 1:nv
            arg_f = c_f * uv[k]
            wv[k] = convert(S, arg_f > 700.0 ? 0.0 : exp(-arg_f))
        end
    else
        @inbounds for k in 1:nv
            wv[k] = _exp_neg_safe(ncs_α3 * uv[k])
        end
    end
    return wv
end

function _fill_T_rates_vconst_noopac!(ws::_AtomWS{S}, cr::CRAtom, Ts::S, nes::S, ncs::S, dm::S, α3::Float64,
                                      r_sc_g::AbstractVector) where {Tag,V<:ForwardDiff.Dual,C,S<:ForwardDiff.Dual{Tag,V,C}}
    S1 = ForwardDiff.Dual{Tag,Float64,C}
    N  = cr.N
    ng = cr.ng
    P  = ws.P; Φ = ws.Φ
    Ts1  = _strip_v(S1, Ts)
    nes1 = _strip_v(S1, nes)
    ncs1 = _strip_v(S1, ncs)
    dm1  = _strip_v(S1, dm)
    ws1  = _atom_ws(S1, N, ng)
    has_dT1 = _hasder(Ts1)
    blk  = _t_block_j1(ws1, cr, Float64(pval(Ts1)))
    T1   = blk.last_t1
    wdv1 = _fill_potekhin_dv!(ws1, cr, ncs1, α3)

    if pval(nes1) > 0.0
        _tb_coll!(blk, ws1, cr, T1)
        @inbounds for (k, cl) in enumerate(cr.colls)
            w_ul = wdv1[cl.dv_idx]
            if cl.kind == UInt8(3)
                q_up = pengelly_seaton_q(cl.Z, cl.ni, cl.nj, Ts1, nes1, cl.A_life)
                P[cl.l, cl.u] += _embed_v(S, nes1 * q_up * w_ul)
                P[cl.u, cl.l] += _embed_v(S, nes1 * (q_up / cl.g_ratio))
            else
                P[cl.u, cl.l] += _embed_v(S, nes1 * _lift_t1(S1, blk.qd[k], Ts1, has_dT1))
                P[cl.l, cl.u] += _embed_v(S, nes1 * _lift_t1(S1, blk.qu[k], Ts1, has_dT1) * w_ul)
            end
        end
        _tb_ion!(blk, ws1, cr, T1)
    end

    lam_e3 = _lift_t1(S1, blk.lam_e3, Ts1, has_dT1)
    Φ_pref = lam_e3 * cr.mass_lam_ratio / (2.0 * cr.gplus)
    use_gauge = pval(-dm1) > 500.0
    σ_0 = if use_gauge
        η1_p = Float64(pval(-dm1 - ncs1 * α3 * cr.v_ub[1]))
        η1_p > 500.0 ? (η1_p - 500.0) : 0.0
    else
        0.0
    end
    Φ_base = use_gauge ? zero(S1) : (Φ_pref * exp(-dm1))
    wv1    = use_gauge ? ws1.w_vub : _fill_potekhin_vub!(ws1, cr, ncs1, α3)
    Γ_1    = zero(S)
    nes_S  = _embed_v(S, nes1)

    pidx = 0
    @inbounds for i in 1:N
        Φ_i1 = if use_gauge
            arg_i = (dm1 + ncs1 * α3 * cr.v_ub[i]) + σ_0
            Φ_pref * cr.g[i] * (pval(arg_i) > 700.0 ? zero(S1) : exp(-arg_i))
        else
            Φ_base * cr.g[i] * wv1[cr.lev_v_idx[i]]
        end
        Φ_i = _embed_v(S, Φ_i1)
        Φ[i] = Φ_i
        R_i  = zero(S)
        α_i  = zero(S)
        for pan in cr.bf_panels[i]
            g = pan.g
            b = 6 * pidx
            pidx += 1
            r_p1 = blk.pan[b + 1]; a_sp1 = blk.pan[b + 2]; a_st1 = blk.pan[b + 3]
            if ng > 0
                rg  = r_sc_g[g]
                r_p = _embed_v(S, _lift_t1(S1, r_p1, Ts1, has_dT1))
                R_i += rg * r_p
                α_i += Φ_i * (_embed_v(S, _lift_t1(S1, a_sp1, Ts1, has_dT1)) + rg * _embed_v(S, _lift_t1(S1, a_st1, Ts1, has_dT1)))
            else
                α_i += _embed_v(S, Φ_i1 * _lift_t1(S1, a_sp1, Ts1, has_dT1))
            end
        end
        i == 1 && (Γ_1 = R_i)
        P[i, N + 1] += R_i
        P[N + 1, i] += nes_S * α_i

        if pval(nes1) > 0.0
            q_ne = _lift_t1(S1, blk.qi[i], Ts1, has_dT1)
            P[i, N + 1] += _embed_v(S, nes1 * _lift_t1(S1, blk.qiu[i], Ts1, has_dT1))
            P[N + 1, i] += _embed_v(S, nes1 * nes1 * q_ne * Φ_i1)
        end
    end

    if !isempty(cr.rec_tail)
        ngt = length(cr.tail_edges_erg) + 1
        α_tail_sp1   = zero(S1)
        α_tail_st_g1 = ws1.tg1
        α_rel_g1     = ws1.tg4
        fill!(α_tail_st_g1, zero(S1))
        fill!(α_rel_g1, zero(S1))
        pref_c = 8.0 * π / (C_LIGHT * C_LIGHT)
        @inbounds for (ish, sh) in enumerate(cr.rec_tail)
            w_ub_rel = _exp_neg_safe(ncs1 * α3 * max(sh.v_ub - cr.v_top, 0.0))
            gw_sh    = sh.g_tot * sh.w_shells
            if use_gauge
                arg_sh = (dm1 + ncs1 * α3 * sh.v_ub) + σ_0
                w_ub_g = pval(arg_sh) > 700.0 ? zero(S1) : exp(-arg_sh)
                (pval(w_ub_g) > 0.0 || (ng > 0 && pval(w_ub_rel) > 0.0)) || continue
                Φ_n = Φ_pref * gw_sh * w_ub_g
            else
                w_ub = _exp_neg_safe(ncs1 * α3 * sh.v_ub)
                (pval(w_ub) > 0.0 || (ng > 0 && pval(w_ub_rel) > 0.0)) || continue
                Φ_n = Φ_base * gw_sh * w_ub
            end
            c_sh   = pref_c * (sh.ν_th^3) * sh.sig_th
            gw_rel = gw_sh * w_ub_rel
            for g in 1:ngt
                ti = (ish - 1) * ngt + g
                blk.tv[ti] || continue
                b = 6 * (ti - 1)
                acc_sp1 = blk.tl[b + 1]
                α_tail_sp1 += Φ_n * (c_sh * _lift_t1(S1, acc_sp1, Ts1, has_dT1))
                if ng > 0
                    acc_st1 = blk.tl[b + 2]; acc_ph1 = blk.tl[b + 3]
                    α_tail_st_g1[g] += Φ_n * (c_sh * _lift_t1(S1, acc_st1, Ts1, has_dT1))
                    α_rel_g1[g]     += gw_rel * (c_sh * _lift_t1(S1, acc_ph1, Ts1, has_dT1))
                end
            end
        end
        α_tail_sp = _embed_v(S, α_tail_sp1)
        α_st_rg = zero(S); α_rel_rg = zero(S)
        @inbounds for g in 1:ng
            α_st_rg  += r_sc_g[g] * _embed_v(S, α_tail_st_g1[g])
            α_rel_rg += r_sc_g[g] * _embed_v(S, α_rel_g1[g])
        end
        inv_gtop = 1.0 / cr.g_top
        @inbounds for (kt, idx) in enumerate(cr.top_indices)
            wi = cr.g[idx] * inv_gtop
            P[N + 1, idx] += nes_S * wi * (α_tail_sp + α_st_rg)
            if ng > 0
                ex_top  = _embed_v(S, _lift_t1(S1, blk.tail_inv[kt], Ts1, has_dT1))
                fac_inv = inv_gtop * ex_top
                P[idx, N + 1] += fac_inv * α_rel_rg
            end
        end
    end
    return (Γ_1, zero(S), σ_0)
end

@inline _tail_inverse_factor(cr, idx, T) =
    _exp_neg_safe((cr.χ[idx] - first(cr.rec_tail).χ) / (K_BOLTZ * T))

@inline _fill_T_rates!(ws::_AtomWS{S}, cr::CRAtom, blk::_TBlock{T1T}, has_dT::Bool,
                       Ts::S, nes::S, ncs::S, dm::S, α3::Float64,
                       r_sc_g::AbstractVector, need_opac::Bool = true) where {S,T1T} =
    (c_T_loc = has_dT ? _t_lane_info(Ts) : (0, 0.0);
     _fill_T_rates!(ws, cr, blk, c_T_loc[1], c_T_loc[2], Ts, nes, ncs, dm, α3, r_sc_g, need_opac))

function _fill_T_rates!(ws::_AtomWS{S}, cr::CRAtom, blk::_TBlock{T1T}, c_T::Int, dT_val::Float64,
                        Ts::S, nes::S, ncs::S, dm::S, α3::Float64,
                        r_sc_g::AbstractVector, need_opac::Bool = true) where {S,T1T}
    N = cr.N
    ng = cr.ng
    P = ws.P; Φ = ws.Φ; I_E_abs = ws.I_abs; I_E_st = ws.I_st; I_E_sp = ws.I_sp
    T1  = blk.last_t1
    wdv = ws.w_dv

    if pval(nes) > 0.0
        _tb_coll!(blk, ws, cr, T1)
        @inbounds for (k, cl) in enumerate(cr.colls)
            w_ul = wdv[cl.dv_idx]
            if cl.kind == UInt8(3)
                q_up = pengelly_seaton_q(cl.Z, cl.ni, cl.nj, Ts, nes, cl.A_life)
                P[cl.l, cl.u] += nes * q_up * w_ul
                P[cl.u, cl.l] += nes * (q_up / cl.g_ratio)
            else
                P[cl.u, cl.l] += _mul_lift_t1_fast(nes, blk.qd[k], Ts, c_T, dT_val)
                P[cl.l, cl.u] += _mul_lift_t1_fast(nes, blk.qu[k], Ts, c_T, dT_val) * w_ul
            end
        end
        _tb_ion!(blk, ws, cr, T1)
    end

    lam_e3 = _lift_t1_fast(S, blk.lam_e3, Ts, c_T, dT_val)
    Φ_pref = lam_e3 * cr.mass_lam_ratio / (2.0 * cr.gplus)
    use_gauge = pval(-dm) > 500.0
    σ_0 = if use_gauge
        η1_p = Float64(pval(-dm - ncs * α3 * cr.v_ub[1]))
        η1_p > 500.0 ? (η1_p - 500.0) : 0.0
    else
        0.0
    end
    Φ_base = use_gauge ? zero(S) : (Φ_pref * exp(-dm))
    wv     = use_gauge ? ws.w_vub : _fill_potekhin_vub!(ws, cr, ncs, α3)
    Γ_1    = zero(S)
    α_E_sp_tot = zero(S)

    pidx = 0
    @inbounds for i in 1:N
        Φ_i = if use_gauge
            arg_i = (dm + ncs * α3 * cr.v_ub[i]) + σ_0
            Φ_pref * cr.g[i] * (pval(arg_i) > 700.0 ? zero(S) : exp(-arg_i))
        else
            Φ_base * cr.g[i] * wv[cr.lev_v_idx[i]]
        end
        Φ[i] = Φ_i
        R_i  = zero(S)
        α_i  = zero(S)
        for pan in cr.bf_panels[i]
            g = pan.g
            rg = ng > 0 ? r_sc_g[g] : zero(S)
            b = 6 * pidx
            pidx += 1
            r_p1 = blk.pan[b + 1]; a_sp1 = blk.pan[b + 2]; a_st1 = blk.pan[b + 3]
            if need_opac
                ie_a1 = blk.pan[b + 4]; ie_sp1 = blk.pan[b + 5]; ie_st1 = blk.pan[b + 6]
                e_sp_i = _mul_lift_t1_fast(Φ_i, ie_sp1, Ts, c_T, dT_val)
                α_E_sp_tot += e_sp_i
                if ng > 0
                    R_i += _mul_lift_t1_fast(rg, r_p1, Ts, c_T, dT_val)
                    α_i += Φ_i * (_lift_t1_fast(S, a_sp1, Ts, c_T, dT_val) + _mul_lift_t1_fast(rg, a_st1, Ts, c_T, dT_val))
                    I_E_abs[i, g] += _lift_t1_fast(S, ie_a1, Ts, c_T, dT_val)
                    I_E_sp[i, g]  += e_sp_i
                    I_E_st[i, g]  += _mul_lift_t1_fast(Φ_i, ie_st1, Ts, c_T, dT_val)
                else
                    α_i += _mul_lift_t1_fast(Φ_i, a_sp1, Ts, c_T, dT_val)
                end
            else
                if ng > 0
                    R_i += _mul_lift_t1_fast(rg, r_p1, Ts, c_T, dT_val)
                    α_i += Φ_i * (_lift_t1_fast(S, a_sp1, Ts, c_T, dT_val) + _mul_lift_t1_fast(rg, a_st1, Ts, c_T, dT_val))
                else
                    α_i += _mul_lift_t1_fast(Φ_i, a_sp1, Ts, c_T, dT_val)
                end
            end
        end
        i == 1 && (Γ_1 = R_i)
        P[i, N + 1] += R_i
        P[N + 1, i] += nes * α_i

        if pval(nes) > 0.0
            q_ne = _lift_t1_fast(S, blk.qi[i], Ts, c_T, dT_val)
            P[i, N + 1] += _mul_lift_t1_fast(nes, blk.qiu[i], Ts, c_T, dT_val)
            P[N + 1, i] += nes * nes * q_ne * Φ_i
        end
    end

    if !isempty(cr.rec_tail)
        ngt = length(cr.tail_edges_erg) + 1
        α_tail_sp = zero(S); ε_tail_sp = zero(S)
        α_tail_st_g = ws.tg1; ε_tail_sp_g = ws.tg2; ε_tail_st_g = ws.tg3
        α_rel_g = ws.tg4; ε_rel_g = ws.tg5
        fill!(α_tail_st_g, zero(S)); fill!(α_rel_g, zero(S))
        if need_opac
            fill!(ε_tail_sp_g, zero(S)); fill!(ε_tail_st_g, zero(S)); fill!(ε_rel_g, zero(S))
        end
        pref_c = 8.0 * π / (C_LIGHT * C_LIGHT)
        @inbounds for (ish, sh) in enumerate(cr.rec_tail)
            w_ub_rel = _exp_neg_safe(ncs * α3 * max(sh.v_ub - cr.v_top, 0.0))
            gw_sh    = sh.g_tot * sh.w_shells
            if use_gauge
                arg_sh = (dm + ncs * α3 * sh.v_ub) + σ_0
                w_ub_g = pval(arg_sh) > 700.0 ? zero(S) : exp(-arg_sh)
                (pval(w_ub_g) > 0.0 || (ng > 0 && pval(w_ub_rel) > 0.0)) || continue
                Φ_n = Φ_pref * gw_sh * w_ub_g
            else
                w_ub = _exp_neg_safe(ncs * α3 * sh.v_ub)
                (pval(w_ub) > 0.0 || (ng > 0 && pval(w_ub_rel) > 0.0)) || continue
                Φ_n = Φ_base * gw_sh * w_ub
            end
            c_sh   = pref_c * (sh.ν_th^3) * sh.sig_th
            gw_rel = gw_sh * w_ub_rel
            if need_opac
                for g in 1:ngt
                    ti = (ish - 1) * ngt + g
                    blk.tv[ti] || continue
                    b = 6 * (ti - 1)
                    acc_sp1 = blk.tl[b + 1]; acc_st1 = blk.tl[b + 2]; acc_ph1 = blk.tl[b + 3]
                    ece_sp1 = blk.tl[b + 4]; ece_st1 = blk.tl[b + 5]; ece_ph1 = blk.tl[b + 6]
                    a_sp_s = c_sh * _lift_t1_fast(S, acc_sp1, Ts, c_T, dT_val)
                    e_sp_s = c_sh * _lift_t1_fast(S, ece_sp1, Ts, c_T, dT_val)
                    pe_sp  = Φ_n * e_sp_s
                    α_tail_sp += Φ_n * a_sp_s
                    ε_tail_sp += pe_sp
                    if ng > 0
                        a_st_s = c_sh * _lift_t1_fast(S, acc_st1, Ts, c_T, dT_val)
                        e_st_s = c_sh * _lift_t1_fast(S, ece_st1, Ts, c_T, dT_val)
                        α_tail_st_g[g] += Φ_n * a_st_s
                        ε_tail_sp_g[g] += pe_sp
                        ε_tail_st_g[g] += Φ_n * e_st_s
                        α_rel_g[g] += gw_rel * (c_sh * _lift_t1_fast(S, acc_ph1, Ts, c_T, dT_val))
                        ε_rel_g[g] += gw_rel * (c_sh * _lift_t1_fast(S, ece_ph1, Ts, c_T, dT_val))
                    end
                end
            else
                for g in 1:ngt
                    ti = (ish - 1) * ngt + g
                    blk.tv[ti] || continue
                    b = 6 * (ti - 1)
                    acc_sp1 = blk.tl[b + 1]
                    α_tail_sp += Φ_n * (c_sh * _lift_t1_fast(S, acc_sp1, Ts, c_T, dT_val))
                    if ng > 0
                        acc_st1 = blk.tl[b + 2]; acc_ph1 = blk.tl[b + 3]
                        α_tail_st_g[g] += Φ_n * (c_sh * _lift_t1_fast(S, acc_st1, Ts, c_T, dT_val))
                        α_rel_g[g]     += gw_rel * (c_sh * _lift_t1_fast(S, acc_ph1, Ts, c_T, dT_val))
                    end
                end
            end
        end
        α_E_sp_tot += ε_tail_sp
        α_st_rg = zero(S); α_rel_rg = zero(S)
        for g in 1:ng
            α_st_rg  += r_sc_g[g] * α_tail_st_g[g]
            α_rel_rg += r_sc_g[g] * α_rel_g[g]
        end
        inv_gtop = 1.0 / cr.g_top
        @inbounds for (kt, idx) in enumerate(cr.top_indices)
            wi = cr.g[idx] * inv_gtop
            P[N + 1, idx] += nes * wi * (α_tail_sp + α_st_rg)
            if ng > 0
                ex_top = _lift_t1_fast(S, blk.tail_inv[kt], Ts, c_T, dT_val)
                fac_inv = inv_gtop * ex_top
                P[idx, N + 1] += fac_inv * α_rel_rg
                if need_opac
                    for g in 1:ng
                        I_E_sp[idx, g]  += wi * ε_tail_sp_g[g]
                        I_E_st[idx, g]  += wi * ε_tail_st_g[g]
                        I_E_abs[idx, g] += fac_inv * ε_rel_g[g]
                    end
                end
            end
        end
    end
    return (Γ_1, α_E_sp_tot, σ_0)
end
