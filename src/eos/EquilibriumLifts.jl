# ------------------------------------------------------------------------------
# Fast 3D `C¹` Catmull-Rom Cubic-Hermite table for `HeavyIons` (`mode == :spline`):
# Tabulates normalized equilibrium stage moments over `(log10 T, log10(ne_k + 1e-6), log10 n_I)`
# in `< 1 MiB` (built lazily once), scaling by exact composition `(n_I, Σ Z_s n_s, Σ Z_s^{5/3} n_s)`
# and exact analytical translational free energy `f_trans`. Zero heap allocations, smooth `C¹` Duals.
# ------------------------------------------------------------------------------
const _MSPL_NT   = 33; const _MSPL_T0  = 1.5;   const _MSPL_DT  = 6.5  / (_MSPL_NT - 1)
const _MSPL_NNE  = 29; const _MSPL_NE0 = -6.0;  const _MSPL_DNE = 28.0 / (_MSPL_NNE - 1)
const _MSPL_NNI  = 18; const _MSPL_NI0 = -14.0; const _MSPL_DNI = 34.0 / (_MSPL_NNI - 1)

struct _SolarMetalSpline
    zmax_ref::Float64
    z53_ref::Float64
    grid::Array{Float64,4}   # (6, _MSPL_NT, _MSPL_NNE, _MSPL_NNI)
end

const _METAL_SPLINE_LOCK = Threads.SpinLock()
const _DEFAULT_METAL_SPLINE = Ref{Union{Nothing,_SolarMetalSpline}}(nothing)

function _build_solar_metal_spline()
    w_num = (CNO_FRACS[1] / CNO_M[1], CNO_FRACS[2] / CNO_M[2], CNO_FRACS[3] / CNO_M[3])
    w_sum = w_num[1] + w_num[2] + w_num[3]
    wf    = (w_num[1] / w_sum, w_num[2] / w_sum, w_num[3] / w_sum)
    zmax_ref = 6.0 * wf[1] + 7.0 * wf[2] + 8.0 * wf[3]
    z53_ref  = (6.0^(5.0 / 3.0)) * wf[1] + (7.0^(5.0 / 3.0)) * wf[2] + (8.0^(5.0 / 3.0)) * wf[3]
    grid = Array{Float64,4}(undef, 6, _MSPL_NT, _MSPL_NNE, _MSPL_NNI)
    ids  = UInt8[_CNO_IDS[1], _CNO_IDS[2], _CNO_IDS[3]]
    ms   = Float64[CNO_M[1], CNO_M[2], CNO_M[3]]
    ns   = zeros(Float64, 3)

    for k in 1:_MSPL_NNI
        nI = exp10(_MSPL_NI0 + (k - 1) * _MSPL_DNI)
        ns[1] = nI * wf[1]; ns[2] = nI * wf[2]; ns[3] = nI * wf[3]
        mc = GasComp{Float64}(0.0, 0.0, 0.0, false, false, true, MetalList{Float64}(3, ids, ms, ns))
        m_prev = nothing
        for j in 1:_MSPL_NNE
            ne_g = max(exp10(_MSPL_NE0 + (j - 1) * _MSPL_DNE) - 1.0e-6, 0.0)
            sp_g = (0.0, 0.0, ne_g, 0.0, 0.0, 0.0)
            m_prev = nothing
            for i in 1:_MSPL_NT
                Tg = exp10(_MSPL_T0 + (i - 1) * _MSPL_DT)
                mt, ok, _ = _solve_metals_fixed_tup(mc, Tg, sp_g, ne_g; m_warm = m_prev)
                if ok
                    m_prev = mt
                    hi = eval_metal_stages(mc, Tg, exp(mt[5]), mt[1], mt[2], mt[3], mt[4])[1]
                else
                    hi = eval_metal_stages(mc, Tg, max(ne_g + nI, 1.0e-30), 0.0, 0.0, 0.0, 0.0)[1]
                end
                kT = K_BOLTZ * Tg
                f_tr = 0.0
                for s_i in 1:3
                    f_tr += ns[s_i] * kT * (log(ns[s_i] * _lam3(ms[s_i], Tg)) - 1.0)
                end
                @inbounds begin
                    grid[1, i, j, k] = clamp(hi.n_I_ion / nI, 0.0, 1.0)
                    grid[2, i, j, k] = clamp(hi.ne_I / (nI * zmax_ref), 0.0, 1.0)
                    grid[3, i, j, k] = clamp(hi.S53_I / (nI * z53_ref), 0.0, 1.0)
                    grid[4, i, j, k] = max(hi.v_ub_I / nI, 0.0)
                    grid[5, i, j, k] = max(hi.e_ion_I / nI, 0.0)
                    grid[6, i, j, k] = (hi.f_id_I - f_tr) / (nI * kT)
                end
            end
        end
    end
    return _SolarMetalSpline(zmax_ref, z53_ref, grid)
end

@inline function _get_solar_metal_spline()
    sp = _DEFAULT_METAL_SPLINE[]
    sp !== nothing && return sp
    lock(_METAL_SPLINE_LOCK)
    try
        sp2 = _DEFAULT_METAL_SPLINE[]
        sp2 !== nothing && return sp2
        built = _build_solar_metal_spline()
        _DEFAULT_METAL_SPLINE[] = built
        return built
    finally
        unlock(_METAL_SPLINE_LOCK)
    end
end

@inline function _catmull_weights(u::S, n_knots::Int) where {S}
    uf = Float64(pval(u))
    if uf <= 0.0
        z = zero(S); o = one(S)
        return (1, 1, 2, 2, o, z, z, z)
    elseif uf >= Float64(n_knots - 1)
        z = zero(S); o = one(S)
        return (n_knots - 1, n_knots - 1, n_knots, n_knots, z, z, o, z)
    end
    i1 = clamp(floor(Int, uf) + 1, 1, n_knots - 1)
    i2 = i1 + 1
    i0 = max(i1 - 1, 1)
    i3 = min(i2 + 1, n_knots)
    t  = u - Float64(i1 - 1)
    t2 = t * t
    t3 = t2 * t
    # Catmull-Rom basis: p(t) = w0*y[i0] + w1*y[i1] + w2*y[i2] + w3*y[i3]
    # with endpoint slope 1-sided when i0==i1 or i3==i2 handled seamlessly by clamped index!
    s0 = i0 == i1 ? 1.0 : 0.5
    s1 = i3 == i2 ? 1.0 : 0.5
    h00 = 2.0 * t3 - 3.0 * t2 + 1.0
    h10 = t3 - 2.0 * t2 + t
    h01 = -2.0 * t3 + 3.0 * t2
    h11 = t3 - t2
    w0 = -s0 * h10
    w1 = h00 + (s0 - 1.0) * h10 - s1 * h11
    w2 = h01 + (1.0 - s0) * h10 + (1.0 - s1) * h11
    w3 = s1 * h11
    # Note: standard interior s0=s1=0.5 gives w0 = -0.5*h10, w1 = h00 - 0.5*h11, w2 = h01 + 0.5*h10, w3 = 0.5*h11
    if i0 < i1 && i3 > i2
        w0 = -0.5 * h10
        w1 = h00 - 0.5 * h11
        w2 = h01 + 0.5 * h10
        w3 = 0.5 * h11
    elseif i0 == i1 && i3 > i2
        w0 = zero(S)
        w1 = h00 - h10 - 0.5 * h11
        w2 = h01 + h10
        w3 = 0.5 * h11
    elseif i0 < i1 && i3 == i2
        w0 = -0.5 * h10
        w1 = h00 - h11
        w2 = h01 + 0.5 * h10 + h11
        w3 = zero(S)
    end
    return (i0, i1, i2, i3, w0, w1, w2, w3)
end

function _eval_metal_spline(::Type{S}, T, ne_k, mcomp::GasComp{TC}) where {S,TC}
    !(isfinite(Float64(pval(T))) && Float64(pval(T)) > 0.0) &&
        throw(EOSConvergenceError(0.0, Float64(pval(T)), NaN, "metal_ions_fixed_hhe(:spline)"))
    tab = _get_solar_metal_spline()
    TS  = convert(S, T)
    neS = convert(S, ne_k)
    n_I = zero(S); zmax_tot = zero(S); z53_tot = zero(S); f_tr = zero(S)
    kT  = K_BOLTZ * TS
    @inbounds for (md, mass_g, n_raw) in mcomp.metals
        pval(n_raw) <= 0.0 && continue
        n_s = convert(S, n_raw)
        n_I      += n_s
        zmax_tot += Float64(md.Z) * n_s
        z53_tot  += md.k53[md.Z + 1] * n_s
        if pval(n_s) > 1.0e-100
            f_tr += n_s * kT * (_safe_log_pos(n_s) + log(_lam3(mass_g, TS)) - 1.0)
        end
    end
    pval(n_I) <= 0.0 && return empty_heavy_ions(S)

    ne_eff = pval(neS) > 0.0 ? (neS + 1.0e-6) : convert(S, 1.0e-6)
    uT  = (log10(TS)     - _MSPL_T0)  / _MSPL_DT
    uNe = (log10(ne_eff) - _MSPL_NE0) / _MSPL_DNE
    uNi = ((0.0 < Float64(pval(n_I)) < 1.0e-100 ? _safe_log_pos(n_I) / log(10.0) : log10(n_I)) - _MSPL_NI0) / _MSPL_DNI

    i0, i1, i2, i3, wx0, wx1, wx2, wx3 = _catmull_weights(uT,  _MSPL_NT)
    j0, j1, j2, j3, wy0, wy1, wy2, wy3 = _catmull_weights(uNe, _MSPL_NNE)
    k0, k1, k2, k3, wz0, wz1, wz2, wz3 = _catmull_weights(uNi, _MSPL_NNI)

    ix = (i0, i1, i2, i3); wx = (wx0, wx1, wx2, wx3)
    jy = (j0, j1, j2, j3); wy = (wy0, wy1, wy2, wy3)
    kz = (k0, k1, k2, k3); wz = (wz0, wz1, wz2, wz3)

    g = tab.grid
    v1 = zero(S); v2 = zero(S); v3 = zero(S); v4 = zero(S); v5 = zero(S); v6 = zero(S)
    @inbounds for c in 1:4
        wzc = wz[c]
        _outer_const(wzc) && Float64(pval(wzc)) == 0.0 && continue
        kc = kz[c]
        for b in 1:4
            wyz = wy[b] * wzc
            _outer_const(wyz) && Float64(pval(wyz)) == 0.0 && continue
            jb = jy[b]
            for a in 1:4
                w = wx[a] * wyz
                ia = ix[a]
                v1 += w * g[1, ia, jb, kc]
                v2 += w * g[2, ia, jb, kc]
                v3 += w * g[3, ia, jb, kc]
                v4 += w * g[4, ia, jb, kc]
                v5 += w * g[5, ia, jb, kc]
                v6 += w * g[6, ia, jb, kc]
            end
        end
    end
    zS = zero(S); oS = one(S)
    c01(x) = pval(x) < 0.0 ? zS : (pval(x) > 1.0 ? oS : x)
    nn(x)  = pval(x) < 0.0 ? zS : x
    return HeavyIons{S}(true,
                        n_I,
                        n_I * c01(v1),
                        zmax_tot * c01(v2),
                        z53_tot  * c01(v3),
                        n_I * nn(v4),
                        f_tr + n_I * kT * v6,
                        n_I * nn(v5))
end

@inline _outer_const(x::Real) = isfinite(x)
@inline _outer_const(x::ForwardDiff.Dual) =
    _allfinite(ForwardDiff.value(x)) && !any(p -> _anynz(p) || !_allfinite(p), ForwardDiff.partials(x).values)

# Nested-Dual value-layer constant check: for `Dual{TagInner, V, C}` with `V = Dual{TagOuter, V0, W}`
# (as in `LinearResponse` where `_LRTagOuter ≺ _LRTagInner`), the outer-chunk partials live inside `V`.
@inline _val_const(::Any) = false
@inline function _val_const(x::ForwardDiff.Dual{Tag,V,C}) where {Tag,V<:ForwardDiff.Dual,C}
    _outer_const(ForwardDiff.value(x)) || return false
    ps = ForwardDiff.partials(x).values
    @inbounds for c in 1:C
        _outer_const(ps[c]) || return false
    end
    return true
end
@inline function _strip_val_layer(x::ForwardDiff.Dual{Tag,V,C}) where {Tag,V<:ForwardDiff.Dual,C}
    V0 = ForwardDiff.valtype(V)
    ps = ForwardDiff.partials(x).values
    return ForwardDiff.Dual{Tag,V0,C}(ForwardDiff.value(ForwardDiff.value(x)),
                                      ForwardDiff.Partials{C,V0}(ntuple(c -> @inbounds(ForwardDiff.value(ps[c])), Val(C))))
end
@inline function _embed_val_layer(::Type{ForwardDiff.Dual{Tag,V,C}},
                                  y::ForwardDiff.Dual{Tag,V0,C}) where {Tag,V<:ForwardDiff.Dual,C,V0}
    py = ForwardDiff.partials(y).values
    return ForwardDiff.Dual{Tag,V,C}(_lift_zero_outer(V, ForwardDiff.value(y)),
                                     ForwardDiff.Partials{C,V}(ntuple(c -> _lift_zero_outer(V, @inbounds(py[c])), Val(C))))
end
@inline function _embed_hi_val_layer(::Type{S}, hi::HeavyIons) where {S<:ForwardDiff.Dual}
    !hi.active && return empty_heavy_ions(S)
    return HeavyIons{S}(true,
                        _embed_val_layer(S, hi.n_I),
                        _embed_val_layer(S, hi.n_I_ion),
                        _embed_val_layer(S, hi.ne_I),
                        _embed_val_layer(S, hi.S53_I),
                        _embed_val_layer(S, hi.v_ub_I),
                        _embed_val_layer(S, hi.f_id_I),
                        _embed_val_layer(S, hi.e_ion_I))
end
@inline function _metals_val_const(::Type{S}, mc::GasComp) where {S<:ForwardDiff.Dual}
    @inbounds for (_, _, n) in mc.metals
        _val_const(convert(S, n)) || return false
    end
    return true
end
@inline function _gc_strip_val_layer(::Type{S}, mc::GasComp) where {Tag,V<:ForwardDiff.Dual,C,S<:ForwardDiff.Dual{Tag,V,C}}
    V0 = ForwardDiff.valtype(V)
    S1 = ForwardDiff.Dual{Tag,V0,C}
    mv = _map_metals(S1, n -> _strip_val_layer(convert(S, n)), mc.metals)
    return GasComp{S1}(_strip_val_layer(convert(S, mc.nH_tot)),
                       _strip_val_layer(convert(S, mc.nHe_tot)),
                       _strip_val_layer(convert(S, mc.n_n)),
                       mc.has_H, mc.has_He, mc.has_metals, mv)
end

@inline function _lift_zero_outer(::Type{ForwardDiff.Dual{Tag,V,C}}, x::V) where {Tag,V,C}
    zp = ForwardDiff.Partials{C,V}(ntuple(_ -> zero(V), Val(C)))
    return ForwardDiff.Dual{Tag,V,C}(x, zp)
end

@inline function _lift_hi_zero_outer(::Type{S}, hi::HeavyIons{V}) where {Tag,V,C,S<:ForwardDiff.Dual{Tag,V,C}}
    return HeavyIons{S}(hi.active,
                        _lift_zero_outer(S, hi.n_I),
                        _lift_zero_outer(S, hi.n_I_ion),
                        _lift_zero_outer(S, hi.ne_I),
                        _lift_zero_outer(S, hi.S53_I),
                        _lift_zero_outer(S, hi.v_ub_I),
                        _lift_zero_outer(S, hi.f_id_I),
                        _lift_zero_outer(S, hi.e_ion_I))
end

@inline function _metals_outer_const(::Type{S}, mc::GasComp) where {S}
    @inbounds for (_, _, n) in mc.metals
        _outer_const(convert(S, n)) || return false
    end
    return true
end

function metal_ions_fixed_hhe(ρ, T, nH2, nH, nHp, nHe, nHep, nHepp, ne_k, mcomp::GasComp{TC};
                              pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                              par::HSPar = DEFAULT_HSPAR,
                              mode::Symbol = :exact) where {TC}
    S = promote_type(typeof(ρ), typeof(T), typeof(nH2), typeof(nH), typeof(nHp), typeof(nHe), typeof(nHep),
                     typeof(nHepp), typeof(ne_k), TC, Float64)
    !mcomp.has_metals && return empty_heavy_ions(S)
    if mode === :spline
        return _eval_metal_spline(S, T, ne_k, mcomp)
    end
    Tf  = Float64(pval(T))
    spf = (Float64(pval(nH2)), Float64(pval(nH)), Float64(pval(nHp)), Float64(pval(nHe)),
           Float64(pval(nHep)), Float64(pval(nHepp)))
    nekf = Float64(pval(ne_k))
    ml   = mcomp.metals
    nm   = ml.len
    n1_f = nm > 0 ? Float64(pval(@inbounds(ml.ns[1]))) : 0.0
    memo = _get_metal_memo()
    fl   = (pairs, coulomb, hs, par)

    @inline function _match_pslot(ps::_MetalPrimalSlot)
        ok_m = ps.valid && ps.Tf === Tf && ps.spf === spf && ps.nekf === nekf &&
               ps.flags == fl && ps.nm == nm
        ok_m || return false
        @inbounds for i in 1:nm
            if ps.z_ids[i] != ml.ids[i] || ps.n_vals[i] !== Float64(pval(ml.ns[i]))
                return false
            end
        end
        return true
    end

    pidx1 = _metal_primal_idx(Tf, spf, nekf, n1_f)
    pidx2 = (pidx1 & (_METAL_PRIMAL_CACHE_N - 1)) + 1
    pslot1 = @inbounds memo.primal_slots[pidx1]
    pslot2 = @inbounds memo.primal_slots[pidx2]
    f64_hit = false
    if _match_pslot(pslot1)
        pidx = pidx1
        pslot = pslot1
        f64_hit = true
    elseif _match_pslot(pslot2)
        pidx = pidx2
        pslot = pslot2
        f64_hit = true
    else
        pidx = !pslot1.valid ? pidx1 : (!pslot2.valid ? pidx2 : (iseven(memo.cur_slot) ? pidx2 : pidx1))
        pslot = @inbounds memo.primal_slots[pidx]
    end
    if f64_hit
        m_tup = pslot.m_tup
        ok    = true
        rn    = 0.0
    else
        wb = _metal_warm_bucket(Tf, nekf, n1_f)
        mw = @inbounds(memo.warm_valid[wb]) ? @inbounds(memo.warm_m[wb]) : nothing
        mcomp_f = GasComp{Float64}(0.0, 0.0, 0.0, false, false, true,
                                   _map_metals(Float64, n -> Float64(pval(n)), ml))
        m_tup, ok, rn = _solve_metals_fixed_tup(mcomp_f, Tf, spf, nekf; pairs, coulomb, hs, par, m_warm = mw)
        if !ok && mw !== nothing
            m_tup, ok, rn = _solve_metals_fixed_tup(mcomp_f, Tf, spf, nekf; pairs, coulomb, hs, par, m_warm = nothing)
        end
        if ok
            @inbounds memo.warm_m[wb] = m_tup
            @inbounds memo.warm_valid[wb] = true
            hi_f = eval_metal_stages(mcomp_f, Tf, exp(m_tup[5]), m_tup[1], m_tup[2], m_tup[3], m_tup[4])[1]
            pslot.Tf    = Tf; pslot.spf = spf; pslot.nekf = nekf; pslot.flags = fl; pslot.nm = nm
            pslot.z_ids = ntuple(i -> i <= nm ? @inbounds(ml.ids[i]) : UInt8(0), Val(20))
            pslot.n_vals = ntuple(i -> i <= nm ? Float64(pval(@inbounds(ml.ns[i]))) : 0.0, Val(20))
            pslot.m_tup = m_tup; pslot.hi_f = hi_f; pslot.lu_valid = false; pslot.jhi_valid = false; pslot.valid = true
        end
    end
    ok || throw(EOSConvergenceError(Float64(pval(ρ)), Tf, rn, "metal_ions_fixed_hhe"))
    memo.cur_slot = pidx
    if !(S <: ForwardDiff.Dual)
        return pslot.hi_f
    end

    T_S  = convert(S, T)
    sp_S = (convert(S, nH2), convert(S, nH), convert(S, nHp), convert(S, nHe), convert(S, nHep), convert(S, nHepp))
    ne_S = convert(S, ne_k)

    if _outer_const(T_S) && all(_outer_const, sp_S) && _outer_const(ne_S) && _metals_outer_const(S, mcomp)
        V = ForwardDiff.valtype(S)
        if V === Float64
            return _lift_hi_zero_outer(S, pslot.hi_f)
        else
            mc_S = mcomp isa GasComp{S} ? mcomp : _gc_convert(S, mcomp)
            mc_V = _gc_value(V, mc_S)
            hi_V = metal_ions_fixed_hhe(ForwardDiff.value(convert(S, ρ)), ForwardDiff.value(T_S),
                                        map(ForwardDiff.value, sp_S)..., ForwardDiff.value(ne_S), mc_V;
                                        pairs, coulomb, hs, par, mode)
            return _lift_hi_zero_outer(S, hi_V)
        end
    end
    return _metal_ions_lift(S, memo, pslot, fl, m_tup, Tf, spf, nekf, ρ, T_S, sp_S, ne_S, mcomp, pairs, coulomb, hs, par)
end

@inline _nz_or_nan(x::Float64) = (x != 0.0) || !isfinite(x)

function _metal_ions_lift(::Type{S}, memo::_MetalFixedMemo, pslot::_MetalPrimalSlot, fl::Tuple{Bool,Bool,Bool,HSPar},
                          m_tup::NTuple{5,Float64}, Tf::Float64, spf::NTuple{6,Float64}, nekf::Float64,
                          ρ, T_S::S, sp_S::NTuple{6,S}, ne_S::S, mcomp::GasComp{TC},
                          pairs::Bool, coulomb::Bool, hs::Bool, par::HSPar) where {Tag,C,S<:ForwardDiff.Dual{Tag,Float64,C},TC}
    mc_S = mcomp isa GasComp{S} ? mcomp : _gc_convert(S, mcomp)
    nm   = mc_S.metals.len
    if C <= 8
        sl1 = _get_metal_slot(memo.d1_slots, S)
        if sl1.valid && sl1.T === T_S && sl1.sp === sp_S && sl1.ne === ne_S && sl1.flags == fl && sl1.nm == nm
            hit_n = true
            @inbounds for i in 1:nm
                if sl1.n_S[i] !== mc_S.metals.ns[i]
                    hit_n = false; break
                end
            end
            hit_n && return sl1.hi
        end
        hi_D = _metal_ions_fixed_batch1_or_8(S, memo, pslot, m_tup, Tf, spf, nekf, T_S, sp_S, ne_S, mc_S, pairs, coulomb, hs, par)
        @inbounds for i in 1:nm
            sl1.n_S[i] = mc_S.metals.ns[i]
        end
        sl1.nm = nm; sl1.T = T_S; sl1.sp = sp_S; sl1.ne = ne_S; sl1.flags = fl
        sl1.hi = hi_D; sl1.valid = true
        return hi_D
    end
    return _metal_ions_fixed_batch1_or_8(S, memo, pslot, m_tup, Tf, spf, nekf, T_S, sp_S, ne_S, mc_S, pairs, coulomb, hs, par)
end

function _populate_pslot_jhi!(pslot::_MetalPrimalSlot, m_tup::NTuple{5,Float64},
                              Tf::Float64, spf::NTuple{6,Float64}, nekf::Float64,
                              ml::MetalList, kw)
    nm = ml.len
    ntot = 8 + nm
    J_hi = pslot.J_hi
    @inbounds for q0 in 1:8:ntot
        nb = min(8, ntot - q0 + 1)
        u8(idx::Int) = ForwardDiff.Partials{8,Float64}(ntuple(j -> (j <= nb && q0 + j - 1 == idx) ? 1.0 : 0.0, Val(8)))
        T8  = _MetalBatchDual8(Tf, u8(1))
        sp8 = (_MetalBatchDual8(spf[1], u8(2)), _MetalBatchDual8(spf[2], u8(3)),
               _MetalBatchDual8(spf[3], u8(4)), _MetalBatchDual8(spf[4], u8(5)),
               _MetalBatchDual8(spf[5], u8(6)), _MetalBatchDual8(spf[6], u8(7)))
        ne8 = _MetalBatchDual8(nekf, u8(8))
        ids8, ms8, ns8 = _alloc_metal_bufs(_MetalBatchDual8)
        for i in 1:nm
            ids8[i] = ml.ids[i]
            ms8[i]  = ml.masses[i]
            ns8[i]  = _MetalBatchDual8(pslot.n_vals[i], u8(8 + i))
        end
        mc8 = GasComp{_MetalBatchDual8}(zero(_MetalBatchDual8), zero(_MetalBatchDual8), zero(_MetalBatchDual8),
                                        false, false, true, MetalList{_MetalBatchDual8}(nm, ids8, ms8, ns8))
        m8  = _metal_fields_lift_tup(m_tup, T8, sp8, ne8, mc8, kw; pslot)
        hi8 = eval_metal_stages(mc8, T8, exp(m8[5]), m8[1], m8[2], m8[3], m8[4])[1]
        for j in 1:nb
            col = q0 + j - 1
            J_hi[1, col] = ForwardDiff.partials(hi8.n_I)[j]
            J_hi[2, col] = ForwardDiff.partials(hi8.n_I_ion)[j]
            J_hi[3, col] = ForwardDiff.partials(hi8.ne_I)[j]
            J_hi[4, col] = ForwardDiff.partials(hi8.S53_I)[j]
            J_hi[5, col] = ForwardDiff.partials(hi8.v_ub_I)[j]
            J_hi[6, col] = ForwardDiff.partials(hi8.f_id_I)[j]
            J_hi[7, col] = ForwardDiff.partials(hi8.e_ion_I)[j]
        end
    end
    pslot.jhi_valid = all(isfinite, view(J_hi, :, 1:ntot))
    return pslot.jhi_valid
end

function _metal_ions_fixed_batch1_or_8(::Type{S}, memo::_MetalFixedMemo, pslot::_MetalPrimalSlot,
                                       m_tup::NTuple{5,Float64}, Tf::Float64, spf::NTuple{6,Float64}, nekf::Float64,
                                       T_S::S, sp_S::NTuple{6,S}, ne_S::S, mc_S::GasComp{S},
                                       pairs::Bool, coulomb::Bool, hs::Bool, par::HSPar) where {Tag,C,S<:ForwardDiff.Dual{Tag,Float64,C}}
    act_buf = memo.act_buf1
    nact = 0
    has_nonfin = false
    nm = mc_S.metals.len
    @inbounds for c in 1:C
        pT = ForwardDiff.partials(T_S)[c]; pne = ForwardDiff.partials(ne_S)[c]
        p1 = ForwardDiff.partials(sp_S[1])[c]; p2 = ForwardDiff.partials(sp_S[2])[c]
        p3 = ForwardDiff.partials(sp_S[3])[c]; p4 = ForwardDiff.partials(sp_S[4])[c]
        p5 = ForwardDiff.partials(sp_S[5])[c]; p6 = ForwardDiff.partials(sp_S[6])[c]
        if !(isfinite(pT) && isfinite(pne) && isfinite(p1) && isfinite(p2) && isfinite(p3) && isfinite(p4) && isfinite(p5) && isfinite(p6))
            has_nonfin = true
        end
        ac = _nz_or_nan(pT) || _nz_or_nan(pne) || _nz_or_nan(p1) || _nz_or_nan(p2) ||
             _nz_or_nan(p3) || _nz_or_nan(p4) || _nz_or_nan(p5) || _nz_or_nan(p6)
        for i in 1:nm
            pns = ForwardDiff.partials(mc_S.metals.ns[i])[c]
            isfinite(pns) || (has_nonfin = true)
            !ac && pns != 0.0 && (ac = true)
        end
        if ac
            nact += 1
            act_buf[nact] = c
        end
    end
    hi0 = pslot.hi_f
    nact == 0 && return _lift_hi_zero_outer(S, hi0)
    kw = (; pairs, coulomb, hs, par)
    if !has_nonfin && (pslot.jhi_valid || _populate_pslot_jhi!(pslot, m_tup, Tf, spf, nekf, mc_S.metals, kw))
        J_hi = pslot.J_hi
        if nact == 1
            c1  = @inbounds act_buf[1]
            dT  = @inbounds ForwardDiff.partials(T_S)[c1]
            ds1 = @inbounds ForwardDiff.partials(sp_S[1])[c1]; ds2 = @inbounds ForwardDiff.partials(sp_S[2])[c1]
            ds3 = @inbounds ForwardDiff.partials(sp_S[3])[c1]; ds4 = @inbounds ForwardDiff.partials(sp_S[4])[c1]
            ds5 = @inbounds ForwardDiff.partials(sp_S[5])[c1]; ds6 = @inbounds ForwardDiff.partials(sp_S[6])[c1]
            dne = @inbounds ForwardDiff.partials(ne_S)[c1]
            @inline function _dot_row1(r::Int)
                @inbounds s = J_hi[r, 1] * dT + J_hi[r, 2] * ds1 + J_hi[r, 3] * ds2 + J_hi[r, 4] * ds3 +
                              J_hi[r, 5] * ds4 + J_hi[r, 6] * ds5 + J_hi[r, 7] * ds6 + J_hi[r, 8] * dne
                @inbounds for i in 1:nm
                    s += J_hi[r, 8 + i] * ForwardDiff.partials(mc_S.metals.ns[i])[c1]
                end
                return s
            end
            mkj1(v0::Float64, d1::Float64) = S(v0, ForwardDiff.Partials{C,Float64}(ntuple(c -> c == c1 ? d1 : 0.0, Val(C))))
            return HeavyIons{S}(hi0.active,
                                mkj1(hi0.n_I,     _dot_row1(1)),
                                mkj1(hi0.n_I_ion, _dot_row1(2)),
                                mkj1(hi0.ne_I,    _dot_row1(3)),
                                mkj1(hi0.S53_I,   _dot_row1(4)),
                                mkj1(hi0.v_ub_I,  _dot_row1(5)),
                                mkj1(hi0.f_id_I,  _dot_row1(6)),
                                mkj1(hi0.e_ion_I, _dot_row1(7)))
        end
        P7 = size(memo.P7_buf, 2) >= C ? memo.P7_buf : zeros(Float64, 7, C)
        @inbounds for c in 1:C, r in 1:7
            P7[r, c] = 0.0
        end
        @inbounds for ka in 1:nact
            c   = act_buf[ka]
            dT  = ForwardDiff.partials(T_S)[c]
            ds1 = ForwardDiff.partials(sp_S[1])[c]; ds2 = ForwardDiff.partials(sp_S[2])[c]
            ds3 = ForwardDiff.partials(sp_S[3])[c]; ds4 = ForwardDiff.partials(sp_S[4])[c]
            ds5 = ForwardDiff.partials(sp_S[5])[c]; ds6 = ForwardDiff.partials(sp_S[6])[c]
            dne = ForwardDiff.partials(ne_S)[c]
            for r in 1:7
                s = J_hi[r, 1] * dT + J_hi[r, 2] * ds1 + J_hi[r, 3] * ds2 + J_hi[r, 4] * ds3 +
                    J_hi[r, 5] * ds4 + J_hi[r, 6] * ds5 + J_hi[r, 7] * ds6 + J_hi[r, 8] * dne
                for i in 1:nm
                    s += J_hi[r, 8 + i] * ForwardDiff.partials(mc_S.metals.ns[i])[c]
                end
                P7[r, c] = s
            end
        end
        mkjS(v0::Float64, r::Int) = S(v0, ForwardDiff.Partials{C,Float64}(ntuple(c -> @inbounds(P7[r, c]), Val(C))))
        return HeavyIons{S}(hi0.active, mkjS(hi0.n_I, 1), mkjS(hi0.n_I_ion, 2), mkjS(hi0.ne_I, 3),
                            mkjS(hi0.S53_I, 4), mkjS(hi0.v_ub_I, 5), mkjS(hi0.f_id_I, 6), mkjS(hi0.e_ion_I, 7))
    end
    if nact == 1
        c1 = @inbounds act_buf[1]
        p1(x::S) = ForwardDiff.Partials{1,Float64}((@inbounds(ForwardDiff.partials(x)[c1]),))
        T1  = _MetalBatchDual1(Tf, p1(T_S))
        sp1 = (_MetalBatchDual1(spf[1], p1(sp_S[1])), _MetalBatchDual1(spf[2], p1(sp_S[2])),
               _MetalBatchDual1(spf[3], p1(sp_S[3])), _MetalBatchDual1(spf[4], p1(sp_S[4])),
               _MetalBatchDual1(spf[5], p1(sp_S[5])), _MetalBatchDual1(spf[6], p1(sp_S[6])))
        ne1 = _MetalBatchDual1(nekf, p1(ne_S))
        mv1 = _map_metals(_MetalBatchDual1, nS -> _MetalBatchDual1(ForwardDiff.value(nS), p1(nS)), mc_S.metals)
        mc1 = GasComp{_MetalBatchDual1}(zero(_MetalBatchDual1), zero(_MetalBatchDual1), zero(_MetalBatchDual1),
                                        false, false, true, mv1)
        m1  = _metal_fields_lift_tup(m_tup, T1, sp1, ne1, mc1, kw; pslot)
        hi1 = eval_metal_stages(mc1, T1, exp(m1[5]), m1[1], m1[2], m1[3], m1[4])[1]
        mk1(v0::Float64, d1::Float64) = S(v0, ForwardDiff.Partials{C,Float64}(ntuple(c -> c == c1 ? d1 : 0.0, Val(C))))
        return HeavyIons{S}(hi0.active,
                            mk1(hi0.n_I,     ForwardDiff.partials(hi1.n_I)[1]),
                            mk1(hi0.n_I_ion, ForwardDiff.partials(hi1.n_I_ion)[1]),
                            mk1(hi0.ne_I,    ForwardDiff.partials(hi1.ne_I)[1]),
                            mk1(hi0.S53_I,   ForwardDiff.partials(hi1.S53_I)[1]),
                            mk1(hi0.v_ub_I,  ForwardDiff.partials(hi1.v_ub_I)[1]),
                            mk1(hi0.f_id_I,  ForwardDiff.partials(hi1.f_id_I)[1]),
                            mk1(hi0.e_ion_I, ForwardDiff.partials(hi1.e_ion_I)[1]))
    end
    P7 = size(memo.P7_buf, 2) >= C ? memo.P7_buf : zeros(Float64, 7, C)
    @inbounds for c in 1:C, r in 1:7
        P7[r, c] = 0.0
    end
    @inbounds for k0 in 1:8:nact
        nb = min(8, nact - k0 + 1)
        pk(x::S) = ForwardDiff.Partials{8,Float64}(ntuple(j -> j <= nb ? ForwardDiff.partials(x)[act_buf[k0 + j - 1]] : 0.0, Val(8)))
        T8  = _MetalBatchDual8(Tf, pk(T_S))
        sp8 = (_MetalBatchDual8(spf[1], pk(sp_S[1])), _MetalBatchDual8(spf[2], pk(sp_S[2])),
               _MetalBatchDual8(spf[3], pk(sp_S[3])), _MetalBatchDual8(spf[4], pk(sp_S[4])),
               _MetalBatchDual8(spf[5], pk(sp_S[5])), _MetalBatchDual8(spf[6], pk(sp_S[6])))
        ne8 = _MetalBatchDual8(nekf, pk(ne_S))
        mv8 = _map_metals(_MetalBatchDual8, nS -> _MetalBatchDual8(ForwardDiff.value(nS), pk(nS)), mc_S.metals)
        mc8 = GasComp{_MetalBatchDual8}(zero(_MetalBatchDual8), zero(_MetalBatchDual8), zero(_MetalBatchDual8),
                                        false, false, true, mv8)
        m8  = _metal_fields_lift_tup(m_tup, T8, sp8, ne8, mc8, kw; pslot)
        hi8 = eval_metal_stages(mc8, T8, exp(m8[5]), m8[1], m8[2], m8[3], m8[4])[1]
        for j in 1:nb
            c = act_buf[k0 + j - 1]
            P7[1, c] = ForwardDiff.partials(hi8.n_I)[j]
            P7[2, c] = ForwardDiff.partials(hi8.n_I_ion)[j]
            P7[3, c] = ForwardDiff.partials(hi8.ne_I)[j]
            P7[4, c] = ForwardDiff.partials(hi8.S53_I)[j]
            P7[5, c] = ForwardDiff.partials(hi8.v_ub_I)[j]
            P7[6, c] = ForwardDiff.partials(hi8.f_id_I)[j]
            P7[7, c] = ForwardDiff.partials(hi8.e_ion_I)[j]
        end
    end
    mkS(v0::Float64, r::Int) = S(v0, ForwardDiff.Partials{C,Float64}(ntuple(c -> @inbounds(P7[r, c]), Val(C))))
    return HeavyIons{S}(hi0.active, mkS(hi0.n_I, 1), mkS(hi0.n_I_ion, 2), mkS(hi0.ne_I, 3),
                        mkS(hi0.S53_I, 4), mkS(hi0.v_ub_I, 5), mkS(hi0.f_id_I, 6), mkS(hi0.e_ion_I, 7))
end

@inline function _has_outer_lane(x::ForwardDiff.Dual{TagI,ForwardDiff.Dual{TagO,Float64,W},C}, w::Int) where {TagI,TagO,W,C}
    _nz_or_nan(@inbounds ForwardDiff.partials(ForwardDiff.value(x))[w]) && return true
    px = ForwardDiff.partials(x)
    @inbounds for c in 1:C
        _nz_or_nan(ForwardDiff.partials(px[c])[w]) && return true
    end
    return false
end

@inline function _has_inner_lane(x::ForwardDiff.Dual{TagI,ForwardDiff.Dual{TagO,Float64,W},C}, c::Int) where {TagI,TagO,W,C}
    pc = @inbounds ForwardDiff.partials(x)[c]
    return _anynz(pc) || !_allfinite(pc)
end

@inline function _pack_nested14(x::ForwardDiff.Dual{TagI,ForwardDiff.Dual{TagO,Float64,W},C},
                                w::Int, act_c::Vector{Int}, k0::Int, nb::Int) where {TagI,TagO,W,C}
    xv = ForwardDiff.value(x)
    v1 = _MetalBatchDual1(ForwardDiff.value(xv), ForwardDiff.Partials((@inbounds(ForwardDiff.partials(xv)[w]),)))
    px = ForwardDiff.partials(x)
    z1 = zero(_MetalBatchDual1)
    p4 = ForwardDiff.Partials{4,_MetalBatchDual1}(ntuple(Val(4)) do j
        if j <= nb
            pc = @inbounds px[act_c[k0 + j - 1]]
            _MetalBatchDual1(ForwardDiff.value(pc), ForwardDiff.Partials((@inbounds(ForwardDiff.partials(pc)[w]),)))
        else
            z1
        end
    end)
    return _MetalNestedDual14(v1, p4)
end

function _metal_ions_lift(::Type{S}, memo::_MetalFixedMemo, pslot::_MetalPrimalSlot, fl::Tuple{Bool,Bool,Bool,HSPar},
                          m_tup::NTuple{5,Float64}, Tf::Float64, spf::NTuple{6,Float64}, nekf::Float64,
                          ρ, T_S::S, sp_S::NTuple{6,S}, ne_S::S, mcomp::GasComp{TC},
                          pairs::Bool, coulomb::Bool, hs::Bool, par::HSPar) where {TagI,TagO,W,C,V<:ForwardDiff.Dual{TagO,Float64,W},S<:ForwardDiff.Dual{TagI,V,C},TC}
    if _val_const(T_S) && all(_val_const, sp_S) && _val_const(ne_S) && _metals_val_const(S, mcomp)
        mc_1 = _gc_strip_val_layer(S, mcomp)
        hi_1 = metal_ions_fixed_hhe(_strip_val_layer(convert(S, ρ)), _strip_val_layer(T_S),
                                    map(_strip_val_layer, sp_S)..., _strip_val_layer(ne_S), mc_1;
                                    pairs, coulomb, hs, par)
        return _embed_hi_val_layer(S, hi_1)
    end
    mc_S  = mcomp isa GasComp{S} ? mcomp : _gc_convert(S, mcomp)
    act_w = memo.act_buf1
    nw    = 0
    @inbounds for w in 1:W
        aw = _has_outer_lane(T_S, w) || _has_outer_lane(ne_S, w) ||
             _has_outer_lane(sp_S[1], w) || _has_outer_lane(sp_S[2], w) ||
             _has_outer_lane(sp_S[3], w) || _has_outer_lane(sp_S[4], w) ||
             _has_outer_lane(sp_S[5], w) || _has_outer_lane(sp_S[6], w)
        if !aw
            for i in 1:mc_S.metals.len
                if _has_outer_lane(mc_S.metals.ns[i], w)
                    aw = true; break
                end
            end
        end
        if aw
            nw += 1; act_w[nw] = w
        end
    end
    act_c = memo.act_buf2
    nc    = 0
    @inbounds for c in 1:C
        ac = _has_inner_lane(T_S, c) || _has_inner_lane(ne_S, c) ||
             _has_inner_lane(sp_S[1], c) || _has_inner_lane(sp_S[2], c) ||
             _has_inner_lane(sp_S[3], c) || _has_inner_lane(sp_S[4], c) ||
             _has_inner_lane(sp_S[5], c) || _has_inner_lane(sp_S[6], c)
        if !ac
            for i in 1:mc_S.metals.len
                if _has_inner_lane(mc_S.metals.ns[i], c)
                    ac = true; break
                end
            end
        end
        if ac
            nc += 1; act_c[nc] = c
        end
    end
    if nc == 0
        mc_V = _gc_value(V, mc_S)
        hi_V = metal_ions_fixed_hhe(ForwardDiff.value(convert(S, ρ)), ForwardDiff.value(T_S),
                                    map(ForwardDiff.value, sp_S)..., ForwardDiff.value(ne_S), mc_V;
                                    pairs, coulomb, hs, par)
        return _lift_hi_zero_outer(S, hi_V)
    end
    hi0   = pslot.hi_f
    P_out = size(memo.P_out, 2) >= W ? memo.P_out : zeros(Float64, 7, W)
    P_in  = size(memo.P_in,  2) >= C ? memo.P_in  : zeros(Float64, 7, C)
    P_mix = (size(memo.P_mix, 2) >= W && size(memo.P_mix, 3) >= C) ? memo.P_mix : zeros(Float64, 7, W, C)
    @inbounds for w in 1:W, r in 1:7; P_out[r, w] = 0.0; end
    @inbounds for c in 1:C, r in 1:7; P_in[r, c]  = 0.0; end
    @inbounds for c in 1:C, w in 1:W, r in 1:7; P_mix[r, w, c] = 0.0; end
    kw = (; pairs, coulomb, hs, par)
    @inbounds for iw in 1:nw
        w = act_w[iw]
        for k0 in 1:4:nc
            nb = min(4, nc - k0 + 1)
            T14  = _pack_nested14(T_S, w, act_c, k0, nb)
            sp14 = (_pack_nested14(sp_S[1], w, act_c, k0, nb), _pack_nested14(sp_S[2], w, act_c, k0, nb),
                    _pack_nested14(sp_S[3], w, act_c, k0, nb), _pack_nested14(sp_S[4], w, act_c, k0, nb),
                    _pack_nested14(sp_S[5], w, act_c, k0, nb), _pack_nested14(sp_S[6], w, act_c, k0, nb))
            ne14 = _pack_nested14(ne_S, w, act_c, k0, nb)
            mv14 = _map_metals(_MetalNestedDual14, nS -> _pack_nested14(nS, w, act_c, k0, nb), mc_S.metals)
            mc14 = GasComp{_MetalNestedDual14}(zero(_MetalNestedDual14), zero(_MetalNestedDual14), zero(_MetalNestedDual14),
                                               false, false, true, mv14)
            m14  = _metal_fields_lift_tup(m_tup, T14, sp14, ne14, mc14, kw; pslot)
            hi14 = eval_metal_stages(mc14, T14, exp(m14[5]), m14[1], m14[2], m14[3], m14[4])[1]
            flds = (hi14.n_I, hi14.n_I_ion, hi14.ne_I, hi14.S53_I, hi14.v_ub_I, hi14.f_id_I, hi14.e_ion_I)
            if k0 == 1
                for r in 1:7
                    P_out[r, w] = ForwardDiff.partials(ForwardDiff.value(flds[r]))[1]
                end
            end
            for r in 1:7
                pf = ForwardDiff.partials(flds[r])
                for j in 1:nb
                    c = act_c[k0 + j - 1]
                    iw == 1 && (P_in[r, c] = ForwardDiff.value(pf[j]))
                    P_mix[r, w, c] = ForwardDiff.partials(pf[j])[1]
                end
            end
        end
    end
    mkS2(v0::Float64, r::Int) = S(
        V(v0, ForwardDiff.Partials{W,Float64}(ntuple(w -> @inbounds(P_out[r, w]), Val(W)))),
        ForwardDiff.Partials{C,V}(ntuple(c -> V(@inbounds(P_in[r, c]),
            ForwardDiff.Partials{W,Float64}(ntuple(w -> @inbounds(P_mix[r, w, c]), Val(W)))), Val(C)))
    )
    return HeavyIons{S}(hi0.active, mkS2(hi0.n_I, 1), mkS2(hi0.n_I_ion, 2), mkS2(hi0.ne_I, 3),
                        mkS2(hi0.S53_I, 4), mkS2(hi0.v_ub_I, 5), mkS2(hi0.f_id_I, 6), mkS2(hi0.e_ion_I, 7))
end

function _metal_ions_lift(::Type{S}, memo::_MetalFixedMemo, pslot::_MetalPrimalSlot, fl::Tuple{Bool,Bool,Bool,HSPar},
                          m_tup::NTuple{5,Float64}, Tf::Float64, spf::NTuple{6,Float64}, nekf::Float64,
                          ρ, T_S::S, sp_S::NTuple{6,S}, ne_S::S, mcomp::GasComp{TC},
                          pairs::Bool, coulomb::Bool, hs::Bool, par::HSPar) where {Tag,V<:ForwardDiff.Dual,C,S<:ForwardDiff.Dual{Tag,V,C},TC}
    m_D = _metal_fields_lift_tup(m_tup, T_S, sp_S, ne_S, mcomp, (; pairs, coulomb, hs, par); pslot)
    return eval_metal_stages(mcomp, T_S, exp(m_D[5]), m_D[1], m_D[2], m_D[3], m_D[4])[1]
end

# `GasComp{S}` with every entry converted to `S`, and its value-level (one Dual layer stripped) counterpart.
@inline _gc_convert(::Type{S}, mc::GasComp) where {S} =
    GasComp{S}(convert(S, mc.nH_tot), convert(S, mc.nHe_tot), convert(S, mc.n_n), mc.has_H, mc.has_He, mc.has_metals,
               _map_metals(S, n -> convert(S, n), mc.metals))
@inline _gc_value(::Type{V}, mc::GasComp) where {V} =
    GasComp{V}(ForwardDiff.value(mc.nH_tot), ForwardDiff.value(mc.nHe_tot), ForwardDiff.value(mc.n_n), mc.has_H, mc.has_He,
               mc.has_metals,
               _map_metals(V, ForwardDiff.value, mc.metals))

@noinline function _metal_fields_lift_tup(m_tup::NTuple{5,Float64}, T, sp::NTuple{6,Any}, ne_k, mcomp::GasComp{TC}, kw;
                                          pslot::Union{Nothing,_MetalPrimalSlot} = nothing)::NTuple{5,promote_type(typeof(T), map(typeof, sp)..., typeof(ne_k), TC, Float64)} where {TC}
    S = promote_type(typeof(T), map(typeof, sp)..., typeof(ne_k), TC, Float64)
    S <: ForwardDiff.Dual || return m_tup
    V    = ForwardDiff.valtype(S)
    T_S  = convert(S, T)
    sp_S = map(x -> convert(S, x), sp)
    ne_S = convert(S, ne_k)
    mc_S = mcomp isa GasComp{S} ? mcomp : _gc_convert(S, mcomp)
    T_V  = ForwardDiff.value(T_S)
    sp_V = map(ForwardDiff.value, sp_S)
    ne_V = ForwardDiff.value(ne_S)
    mc_V = _gc_value(V, mc_S)
    memo = _get_metal_memo()
    slo  = V <: ForwardDiff.Dual ? _get_metal_slot(memo.do_slots, V) : nothing

    m_V = if V <: ForwardDiff.Dual
        fl = (kw.pairs, kw.coulomb, kw.hs, kw.par)
        sl = slo::_MetalTypedSlot{V}
        nm_v = mc_V.metals.len
        hit_o = sl.valid && sl.T === T_V && sl.sp === sp_V && sl.ne === ne_V && sl.flags == fl && sl.nm == nm_v
        if hit_o
            @inbounds for i in 1:nm_v
                if sl.n_S[i] !== mc_V.metals.ns[i]
                    hit_o = false; break
                end
            end
        end
        if hit_o
            sl.m_tup
        else
            mv = _metal_fields_lift_tup(m_tup, T_V, sp_V, ne_V, mc_V, kw; pslot)
            @inbounds for i in 1:nm_v
                sl.n_S[i] = mc_V.metals.ns[i]
            end
            sl.nm = nm_v; sl.T = T_V; sl.sp = sp_V; sl.ne = ne_V; sl.flags = fl
            sl.m_tup = mv; sl.lu_valid = false; sl.valid = true
            mv
        end
    else
        m_tup
    end

    m_VS = (convert(S, m_V[1]), convert(S, m_V[2]), convert(S, m_V[3]), convert(S, m_V[4]), convert(S, m_V[5]))
    R_S  = _metal_resid_tup(m_VS, T_S, mc_S, sp_S, ne_S; kw...)
    C    = ForwardDiff.npartials(S)

    ws5  = _get_metal_lin5(V)
    X    = size(ws5.X, 2) >= C ? ws5.X : Matrix{V}(undef, 5, C)
    zV   = zero(V)
    nact = 0
    # Use a stack bitmask for C <= 64 (zero heap Int[] allocation!)
    act_mask = UInt64(0)
    @inbounds for c in 1:C
        nz_c = _anynz(ForwardDiff.partials(R_S[1])[c]) || _anynz(ForwardDiff.partials(R_S[2])[c]) ||
               _anynz(ForwardDiff.partials(R_S[3])[c]) || _anynz(ForwardDiff.partials(R_S[4])[c]) ||
               _anynz(ForwardDiff.partials(R_S[5])[c])
        if nz_c
            nact += 1
            c <= 64 && (act_mask |= (UInt64(1) << (c - 1)))
            for i in 1:5
                X[i, nact] = -ForwardDiff.partials(R_S[i])[c]
            end
        end
    end
    if nact == 0
        zp = ForwardDiff.Partials{C,V}(ntuple(_ -> zV, Val(C)))
        return (S(m_V[1], zp), S(m_V[2], zp), S(m_V[3], zp), S(m_V[4], zp), S(m_V[5], zp))
    end

    if V === Float64 && pslot !== nothing && pslot.m_tup === m_V
        if !pslot.lu_valid
            RD = _metal_resid_tup(_seed_mf5(m_V), T_V, mc_V, sp_V, ne_V; kw...)
            @inbounds for i in 1:5
                p = ForwardDiff.partials(RD[i])
                for j in 1:5; pslot.lu_A[i, j] = p[j]; end
            end
            _lu5_factor!(pslot.lu_A, pslot.lu_piv) || throw(SingularException(0))
            pslot.lu_valid = true
        end
        _lu5_solve_cols!(X, pslot.lu_A, pslot.lu_piv, nact)
    elseif V <: ForwardDiff.Dual && slo !== nothing && (slo::_MetalTypedSlot{V}).valid
        sl = slo::_MetalTypedSlot{V}
        if !sl.lu_valid
            RD = _metal_resid_tup(_seed_mf5(m_V), T_V, mc_V, sp_V, ne_V; kw...)
            @inbounds for i in 1:5
                p = ForwardDiff.partials(RD[i])
                for j in 1:5; sl.lu_A[i, j] = p[j]; end
            end
            _lu5_factor!(sl.lu_A, sl.lu_piv) || throw(SingularException(0))
            sl.lu_valid = true
        end
        _lu5_solve_cols!(X, sl.lu_A, sl.lu_piv, nact)
    else
        RD = _metal_resid_tup(_seed_mf5(m_V), T_V, mc_V, sp_V, ne_V; kw...)
        @inbounds for i in 1:5
            p = ForwardDiff.partials(RD[i])
            for j in 1:5; ws5.A_lu[i, j] = p[j]; end
        end
        _lu5_factor!(ws5.A_lu, ws5.piv) || throw(SingularException(0))
        _lu5_solve_cols!(X, ws5.A_lu, ws5.piv, nact)
    end

    return _scatter_metal_partials(S, Val(C), m_V, X, act_mask, R_S, zV)
end

@inline function _scatter_metal_partials(::Type{S}, ::Val{C}, m_V::NTuple{5,V}, X::Matrix{V},
                                         act_mask::UInt64, R_S::NTuple{5,S}, zV::V) where {S,C,V}
    return ntuple(Val(5)) do i
        p_tup = ntuple(Val(C)) do c
            if c <= 64
                ((act_mask >> (c - 1)) & UInt64(1)) == 0 && return zV
                low = c == 1 ? UInt64(0) : (act_mask & ((UInt64(1) << (c - 1)) - UInt64(1)))
                return @inbounds X[i, count_ones(low) + 1]
            else
                k_idx = 0
                for cc in 1:c
                    nz_cc = _anynz(ForwardDiff.partials(R_S[1])[cc]) || _anynz(ForwardDiff.partials(R_S[2])[cc]) ||
                            _anynz(ForwardDiff.partials(R_S[3])[cc]) || _anynz(ForwardDiff.partials(R_S[4])[cc]) ||
                            _anynz(ForwardDiff.partials(R_S[5])[cc])
                    if nz_cc
                        k_idx += 1
                        cc == c && return @inbounds X[i, k_idx]
                    end
                end
                return zV
            end
        end
        S(m_V[i], ForwardDiff.Partials{C,V}(p_tup))
    end
end

"""Legacy `Vector` wrapper around `_metal_fields_lift_tup`."""
@noinline function _metal_fields_lift(m::Vector{Float64}, T, sp::NTuple{6,Any}, ne_k, mcomp::GasComp{TC}, kw) where {TC}
    mt = (m[1], m[2], m[3], m[4], m[5])
    res = _metal_fields_lift_tup(mt, T, sp, ne_k, mcomp, kw)
    S = eltype(res)
    return S[res[1], res[2], res[3], res[4], res[5]]
end

"""Damped Newton / Levenberg–Marquardt loop on a residual with Jacobian callback.
`evalRJ(w) -> (R, J)`, `evalR(w) -> R`. Returns `(w, ok, rnorm)`."""
function _newton_loop(w_start::Vector{Float64}, evalRJ, evalR)
    w = copy(w_start)
    N = length(w)
    ok = false
    rnorm = Inf
    for _ in 1:100
        R, J = evalRJ(w)
        (all(isfinite, R) && all(isfinite, J)) || break
        rnorm = maximum(abs, R)
        tol = 1.0e-10 * max(1.0, maximum(abs, w))
        if rnorm < tol
            ok = true; break
        end
        ϕ = 0.5 * sum(abs2, R)
        δ = try
            -(J \ R)
        catch
            fill(NaN, N)
        end
        jscale = max(maximum(abs, J), 1.0)
        rscale = max(rnorm, 1.0)
        Js = J ./ jscale
        Rs = R ./ rscale
        gϕ = Js' * Rs
        if !all(isfinite, δ) || dot(gϕ, δ) >= 0.0
            A = Js' * Js
            λ = max(1.0e-6 * tr(A), 1.0e-10)
            δ = try
                -((A + λ * I) \ (gϕ .* (rscale / jscale)))
            catch
                fill(NaN, N)
            end
            all(isfinite, δ) || break
        end
        mδ = maximum(abs, δ)
        wmax = maximum(abs, w)
        cap = wmax > 40.0 ? max(1.0e6, 4.0 * wmax) : max(20.0, 2.0 * wmax)
        mδ > cap && (δ .*= cap / mδ)
        α = 1.0
        slope = dot(J' * R, δ)
        moved = false
        for _ in 1:30
            wt = w .+ α .* δ
            Rt = evalR(wt)
            if all(isfinite, Rt)
                ϕt = 0.5 * sum(abs2, Rt)
                if ϕt < ϕ + 1.0e-4 * α * slope || ϕt < (1.0 - 1.0e-8) * ϕ
                    w = wt; moved = true; break
                end
            end
            α *= 0.5
        end
        if !moved
            A = Js' * Js
            g_scaled = gϕ .* (rscale / jscale)
            for λ in (1.0e-3, 1.0e-1, 10.0)
                δ2 = try
                    -((A + λ * max(tr(A), 1.0) * I) \ g_scaled)
                catch
                    continue
                end
                all(isfinite, δ2) || continue
                m2 = maximum(abs, δ2); m2 > 4.0 && (δ2 .*= 4.0 / m2)
                wt = w .+ δ2
                Rt = evalR(wt)
                if all(isfinite, Rt) && 0.5 * sum(abs2, Rt) < ϕ
                    w = wt; moved = true; break
                end
            end
            !moved && break
        end
    end
    return w, ok, rnorm
end

"""Newton solve of `R(w) = 0` from `w_start` (length 4 metal-free, 9 with metals): `(w, ok, rnorm, f)`."""
function _solve_newton_comp(w_start::Vector{Float64}, T::Float64, comp::GasComp{Float64};
                            pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                            par::HSPar = DEFAULT_HSPAR)
    N = length(w_start)
    rf(wv) = _chem_resid_comp(wv, T, comp; pairs, coulomb, hs, par)
    res = ForwardDiff.DiffResults.JacobianResult(w_start)
    cfg_j = N == 4 ? ForwardDiff.JacobianConfig(rf, w_start, ForwardDiff.Chunk{4}()) :
                     ForwardDiff.JacobianConfig(rf, w_start, ForwardDiff.Chunk{9}())
    function evalRJ(w)
        ForwardDiff.jacobian!(res, rf, w, cfg_j)
        return ForwardDiff.DiffResults.value(res), ForwardDiff.DiffResults.jacobian(res)
    end
    w, ok, rnorm = _newton_loop(w_start, evalRJ, rf)
    hm = comp.has_metals
    hi = hm ? eval_metal_stages(comp, T, exp(w[9]), w[5], w[6], w[7], w[8])[1] : empty_heavy_ions(Float64)
    nH2, nH, nHp, nHe, nHep, nHepp, _, _ =
        _unpack_z_full(w, comp.nH_tot, comp.nHe_tot, -1.0e6, comp.has_H, comp.has_He, hm)
    fval = f_total(T, nH2, nH, nHp, nHe, nHep, nHepp; n_n = comp.n_n, hi, pairs, coulomb, hs, par)
    return w, ok, rnorm, fval
end

"""Metal-free copy of `comp` (same H, He, n)."""
_strip_metals(comp::GasComp{Float64}) =
    GasComp{Float64}(comp.nH_tot, comp.nHe_tot, comp.n_n, comp.has_H, comp.has_He, false,
                     _empty_metal_list(Float64))

"""
Add the metals to a converged metal-free state `w4`. The metal block is a mean-field fixed point (Coulomb
shifts of the aggregated ionized-metal moments, up to 10³ kT in the pressure-ionized regime) that depends on
the relative composition of the metals, not on their total abundance, and can have several branches
(each heavy species either stays near neutral or is stripped, with shifts differing by orders of magnitude).
The slaved metal fields at `w4` are solved first (ideal-Saha start) and then the full 9-unknown Newton. If
that fails (or for `all_branches`, the cold dense regime) the same is repeated from the fixed point of each
metal alone (its own branch), and the converged state of lowest free energy is kept. Returns `(w, ok, rnorm, f)`.
"""
@inline _better_eq_cand(best::Nothing, r::Tuple{Vector{Float64},Bool,Float64,Float64}) = r
@inline _better_eq_cand(best::Tuple{Vector{Float64},Bool,Float64,Float64},
                        r::Tuple{Vector{Float64},Bool,Float64,Float64}) =
    (r[2] && (!best[2] || r[4] < best[4])) ? r : best

function _add_metals(w4::Vector{Float64}, T::Float64, comp::GasComp{Float64};
                     pairs::Bool = true, coulomb::Bool = true, hs::Bool = true, par::HSPar = DEFAULT_HSPAR,
                     single_starts::Bool = true, all_branches::Bool = false)
    kw = (; pairs, coulomb, hs, par)
    best = (vcat(w4, zeros(5)), false, Inf, Inf)
    m, _ = _solve_metal_fields(w4, T, comp, nothing; kw...)   # even a stalled inner solve is a good start
    if all(isfinite, m)
        res = _solve_newton_comp(vcat(w4, m), T, comp; kw...)
        best = _better_eq_cand(best, res)
        res[2] && !all_branches && return res
    end
    tried = Vector{Float64}[m]
    if single_starts || all_branches
        # Strongly coupled (pressure-ionized) branch: the excitation-volume density n_c counts the electrons of the
        # (partly) stripped metals, which the ideal-Saha start (n_c of the neutral metals) cannot reach.
        ne_full = sum(md.Z * n for (md, _, n) in comp.metals; init = 0.0) + comp.nH_tot + 2.0 * comp.nHe_tot
        nc_full = ne_full + comp.nH_tot + comp.nHe_tot + sum(n for (_, _, n) in comp.metals; init = 0.0)
        for frac in (1.0, 0.5)
            ms = copy(m)
            ms[5] = log(max(frac * nc_full, 1.0e-300))
            for _ in 1:6
                R = _chem_resid_comp(vcat(w4, ms), T, comp; kw...)
                all(isfinite, R) || break
                ms[1:4] .-= R[5:8]
            end
            m2, _ = _metal_fields_newton(w4, T, comp, ms; kw...)
            all(isfinite, m2) || continue
            best = _better_eq_cand(best, _solve_newton_comp(vcat(w4, m2), T, comp; kw...))
        end
    end
    if single_starts
        for (md, mg, n) in comp.metals
            cj = GasComp{Float64}(comp.nH_tot, comp.nHe_tot, comp.n_n, comp.has_H, comp.has_He, true,
                                  _single_metal_list(md, mg, n))
            m1, ok1 = _solve_metal_fields(w4, T, cj, nothing; kw...)
            ok1 || continue
            any(x -> maximum(abs, x .- m1) <= 1.0e-6 * max(1.0, maximum(abs, m1)), tried) && continue
            push!(tried, m1)
            m2, _ = _metal_fields_newton(w4, T, comp, m1; kw...)
            all(isfinite, m2) || continue
            best = _better_eq_cand(best, _solve_newton_comp(vcat(w4, m2), T, comp; kw...))
        end
    end
    return best
end

"""Solve exact chemical equilibrium `R(w) = 0` for `f_total` at `(ρ, T)` for any `GasComp`."""
function equilibrate_comp(ρ::Float64, T::Float64, comp::GasComp{Float64};
                          pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                          z0 = nothing, par::HSPar = DEFAULT_HSPAR)
    hm = comp.has_metals
    comp0 = hm ? _strip_metals(comp) : comp
    kw = (; pairs, coulomb, hs, par)
    best::Union{Nothing,Tuple{Vector{Float64},Bool,Float64,Float64}} = nothing
    if z0 !== nothing && length(z0) == (hm ? 9 : 4)
        best = _better_eq_cand(best, _solve_newton_comp(Float64.(z0), T, comp; kw...))
    end
    warm_ok = best !== nothing && best[2]
    multi = (z0 === nothing && ρ > 0.2 && T < 2.0e5)
    if !warm_ok
        # Metal-free H/He solves: start from the ideal-Saha guess; multi-start seeds cover the dense cold
        # Mott pressure-ionization transition (ρ > 0.2, T < 2e5 K), or any failed start. The metals are
        # then added to every converged state, so a trace metal leaves the H/He solution untouched.
        cands = Tuple{Vector{Float64},Bool,Float64,Float64}[]
        push!(cands, _solve_newton_comp(_init_w(T, comp0; kw...), T, comp0; kw...))
        if hm && !multi && !cands[1][2]
            # metal-free start failed: the start that already contains the metal electrons may still work
            best = _better_eq_cand(best, _add_metals(_init_w(T, comp; kw...), T, comp; kw..., single_starts = false))
            warm_ok = best !== nothing && best[2]
        end
        if !warm_ok && (multi || !cands[1][2])
            for ws in (
                Float64[comp.has_H ? -1.0 : 0.0,  comp.has_H ? 0.5 : 0.0,  comp.has_He ? -5.0 : 0.0,  comp.has_He ? -10.0 : 0.0],
                Float64[comp.has_H ? -15.0 : 0.0, comp.has_H ? 8.0 : 0.0,  comp.has_He ? 4.0 : 0.0,   comp.has_He ? 2.0 : 0.0],
                Float64[comp.has_H ? -35.0 : 0.0, comp.has_H ? 30.0 : 0.0, comp.has_He ? 30.0 : 0.0,  comp.has_He ? 30.0 : 0.0],
                Float64[comp.has_H ? 10.0 : 0.0,  comp.has_H ? 10.0 : 0.0, comp.has_He ? 10.0 : 0.0,  comp.has_He ? -10.0 : 0.0],
                Float64[comp.has_H ? -5.0 : 0.0,  comp.has_H ? -2.0 : 0.0, comp.has_He ? -5.0 : 0.0,  comp.has_He ? -10.0 : 0.0])
                push!(cands, _solve_newton_comp(ws, T, comp0; kw...))
            end
        end
        if !warm_ok
            if !hm
                for c in cands; best = _better_eq_cand(best, c); end
            else
                # One representative per distinct H/He branch (the lowest free energy among the starts that
                # reached it, exactly the metal-free selection rule); the metals are added to each branch.
                reps = Tuple{Vector{Float64},Bool,Float64,Float64}[]
                for c in cands
                    c[2] || continue
                    g = findfirst(r -> maximum(abs, r[1] .- c[1]) <= 1.0e-4 * max(1.0, maximum(abs, c[1])), reps)
                    if g === nothing
                        push!(reps, c)
                    elseif c[4] < reps[g][4]
                        reps[g] = c
                    end
                end
                for r in reps
                    best = _better_eq_cand(best, _add_metals(r[1], T, comp; kw..., all_branches = multi))
                end
                if best === nothing
                    best = _better_eq_cand(best, (vcat(cands[1][1], zeros(5)), false, cands[1][3], cands[1][4]))
                end
            end
        end
    end
    w, ok, rnorm, fval = best::Tuple{Vector{Float64},Bool,Float64,Float64}
    hi = hm ? eval_metal_stages(comp, T, exp(w[9]), w[5], w[6], w[7], w[8])[1] : empty_heavy_ions(Float64)
    nH2, nH, nHp, nHe, nHep, nHepp, _, _ =
        _unpack_z_full(w, comp.nH_tot, comp.nHe_tot, -1.0e6, comp.has_H, comp.has_He, hm)
    ne = nHp + nHep + 2.0 * nHepp + hi.ne_I
    return (; nH2, nH, nHp, nHe, nHep, nHepp, ne, hi, z = w, ok, rnorm, f = fval)
end

"""Solve exact chemical equilibrium `R(w) = Δμ/(k_B T) = 0` for `f_total` at `(ρ, T, X, Y, Z)`."""
function equilibrate(ρ::Float64, T::Float64; X::Float64 = 0.75, Y::Float64 = 0.25, Z::Float64 = 0.0,
                     pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                     z0 = nothing, par::HSPar = DEFAULT_HSPAR)
    comp = _comp_from_xyz(ρ, X, Y, Z)
    return equilibrate_comp(ρ, T, comp; pairs, coulomb, hs, z0, par)
end

"""Exact Envelope-Theorem `(p, e, s)` from equilibrium vector `w` (ZERO nested ForwardDiff!)."""
function _pes_from_comp(ρ, T, w, comp::GasComp;
                        pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                        radiation::Bool = false, par::HSPar = DEFAULT_HSPAR)
    ET = promote_type(typeof(ρ), typeof(T), eltype(w), Float64)
    hm = comp.has_metals
    hi = hm ? eval_metal_stages(comp, T, exp(w[9]), w[5], w[6], w[7], w[8])[1] : empty_heavy_ions(ET)
    nH2, nH, nHp, nHe, nHep, nHepp, _, _ =
        _unpack_z_full(w, comp.nH_tot, comp.nHe_tot, convert(ET, -1.0e6), comp.has_H, comp.has_He, hm)
    e_gas, p_gas = eos_nonlte_dens(ρ, T, nH2, nH, nHp, nHe, nHep, nHepp;
                                   n_n = comp.n_n, hi, pairs, coulomb, hs, par)
    f0    = f_total(T, nH2, nH, nHp, nHe, nHep, nHepp; n_n = comp.n_n, hi, pairs, coulomb, hs, par)
    s_gas = (ρ * e_gas - f0) / (ρ * T)
    if radiation
        p_rad = A_RAD * T^4 / 3.0
        e_rad = A_RAD * T^4 / ρ
        s_rad = 4.0 * A_RAD * T^3 / (3.0 * ρ)
        return p_gas + p_rad, e_gas + e_rad, s_gas + s_rad
    end
    return p_gas, e_gas, s_gas
end

function _pes_from_z(ρ, T, z, X::Float64, Y::Float64, Z::Float64;
                     pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                     radiation::Bool = false, par::HSPar = DEFAULT_HSPAR)
    comp = _comp_from_xyz(ρ, X, Y, Z)
    return _pes_from_comp(ρ, T, z, comp; pairs, coulomb, hs, radiation, par)
end

struct _PesCompTag end
const _PesDual2 = ForwardDiff.Dual{_PesCompTag,Float64,2}

function _eos_lte_from_comp(ρ::Float64, T::Float64, comp::GasComp{Float64},
                            comp_of_ρ::F;
                            pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                            radiation::Bool = false, par::HSPar = DEFAULT_HSPAR) where {F}
    eq = equilibrate_comp(ρ, T, comp; pairs, coulomb, hs, par)
    w  = eq.z
    nw = length(w)
    rf_w(wv) = _chem_resid_comp(wv, T, comp; pairs, coulomb, hs, par)
    J      = comp.has_metals ?
        ForwardDiff.jacobian(rf_w, w, ForwardDiff.JacobianConfig(rf_w, w, ForwardDiff.Chunk{9}())) :
        ForwardDiff.jacobian(rf_w, w, ForwardDiff.JacobianConfig(rf_w, w, ForwardDiff.Chunk{4}()))
    dR_dlr = ForwardDiff.derivative(lr -> _chem_resid_comp(w, T, comp_of_ρ(exp(lr)); pairs, coulomb, hs, par), log(ρ))
    dR_dlt = ForwardDiff.derivative(lt -> _chem_resid_comp(w, exp(lt), comp; pairs, coulomb, hs, par), log(T))
    Fw     = lu(J)
    dw_dlr = -(Fw \ dR_dlr)
    dw_dlt = -(Fw \ dR_dlt)

    lr_d = _PesDual2(log(ρ), ForwardDiff.Partials((1.0, 0.0)))
    lt_d = _PesDual2(log(T), ForwardDiff.Partials((0.0, 1.0)))
    w_d  = _PesDual2[_PesDual2(w[i], ForwardDiff.Partials((dw_dlr[i], dw_dlt[i]))) for i in 1:nw]
    ρ_d  = exp(lr_d)
    T_d  = exp(lt_d)
    Pd, ed, sd = _pes_from_comp(ρ_d, T_d, w_d, comp_of_ρ(ρ_d); pairs, coulomb, hs, radiation, par)
    P_ = ForwardDiff.value(Pd); e_ = ForwardDiff.value(ed); s_ = ForwardDiff.value(sd)
    dP_dlr, dP_dlt = ForwardDiff.partials(Pd).values
    de_dlr, de_dlt = ForwardDiff.partials(ed).values
    ds_dlr, ds_dlt = ForwardDiff.partials(sd).values
    χρ   = dP_dlr / P_
    χT   = dP_dlt / P_
    cV   = de_dlt / T
    dedρ = de_dlr / ρ
    Sρ   = ds_dlr; ST = ds_dlt
    ∇ad  = 1.0 / (χT - χρ * ST / Sρ)
    Γ1   = χρ - χT * Sρ / ST
    δ    = χT / χρ
    cP   = ST - Sρ * δ
    nH_tot = comp.nH_tot; nHe_tot = comp.nHe_tot
    xHp   = nH_tot > 0.0 ? eq.nHp / nH_tot : 0.0
    fH2   = nH_tot > 0.0 ? 2.0 * eq.nH2 / nH_tot : 0.0
    xHep  = nHe_tot > 0.0 ? eq.nHep / nHe_tot : 0.0
    xHepp = nHe_tot > 0.0 ? eq.nHepp / nHe_tot : 0.0
    return (; P = P_, e = e_, s = s_, cV, cVs = ST, dedρ, χρ, χT, Γ1, ∇ad, δ, cP,
              cs = sqrt(max(Γ1 * P_ / ρ, 0.0)), ne = eq.ne, hi = eq.hi,
              xHp, fH2, xHep, xHepp, ok = eq.ok)
end

"""
    eos_lte(ρ, T; X=0.75, Y=0.25, Z=0.0, pairs=true, coulomb=true, hs=true, radiation=false)

Full Maxwell-consistent LTE EOS at `(ρ, T, X, Y, Z)` via `f_total` + exact IFT derivatives,
including exact multi-stage NIST ionization of C, N, O when `Z > 0`.
"""
function eos_lte(ρ::Float64, T::Float64; X::Float64 = 0.75, Y::Float64 = 0.25, Z::Float64 = 0.0,
                 pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                 radiation::Bool = false, par::HSPar = DEFAULT_HSPAR)
    comp = _comp_from_xyz(ρ, X, Y, Z)
    return _eos_lte_from_comp(ρ, T, comp, r -> _comp_from_xyz(r, X, Y, Z);
                              pairs, coulomb, hs, radiation, par)
end

"""
    eos_lte_nuc_full(ρ, T, Y_nuc, Z_vec, A_vec; pairs=true, coulomb=true, hs=true, radiation=false)

Full Maxwell-consistent LTE EOS + exact IFT thermodynamic derivatives for any `NucNet`
abundance vector `Y_nuc`, solving exact multi-stage NIST ionization for all active metals.
"""
function eos_lte_nuc_full(ρ::Float64, T::Float64, Y_nuc::AbstractVector{Float64},
                          Z_vec::AbstractVector{Float64}, A_vec::AbstractVector{Float64};
                          pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                          radiation::Bool = false, par::HSPar = DEFAULT_HSPAR)
    comp = _comp_from_nuc(ρ, Y_nuc, Z_vec, A_vec)
    return _eos_lte_from_comp(ρ, T, comp, r -> _comp_from_nuc(r, Y_nuc, Z_vec, A_vec);
                              pairs, coulomb, hs, radiation, par)
end

"""
Immutable primal equilibrium & IFT factorization for `eos_lte_nuc` at a fixed `(ρ, T, Y_nuc)`.
Passed explicitly from `assemble_band!` / `gmres_solve!` into `residual!` (ZERO global state,
bit-identical to uncached `eos_lte_nuc` — avoids re-solving `equilibrate_comp` & `lu(Jw)` on
every band coloring and GMRES iteration at the same primal state).
"""
struct EosLteNucPrecomp
    ρ::Float64
    T::Float64
    u0::Float64
    p0::Float64
    w::Vector{Float64}
    Fw::LU{Float64,Matrix{Float64},Vector{Int}}
    has_J::Bool
    J0::NTuple{4,Float64}  # (du_dρ, du_dT, dp_dρ, dp_dT)
end

function _ift_factor_w(w::Vector{Float64}, Tf::Float64, comp_f::GasComp{Float64};
                       pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                       par::HSPar = DEFAULT_HSPAR)
    rf_w(wv) = _chem_resid_comp(wv, Tf, comp_f; pairs, coulomb, hs, par)
    Jw = length(w) == 4 ?
        ForwardDiff.jacobian(rf_w, w, ForwardDiff.JacobianConfig(rf_w, w, ForwardDiff.Chunk{4}())) :
        ForwardDiff.jacobian(rf_w, w, ForwardDiff.JacobianConfig(rf_w, w, ForwardDiff.Chunk{9}()))
    return lu(Jw)
end

function precomp_eos_lte_nuc(ρf::Float64, Tf::Float64, Y_nuc::AbstractVector,
                             Z_vec::AbstractVector{Float64}, A_vec::AbstractVector{Float64};
                             pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                             par::HSPar = DEFAULT_HSPAR, with_derivs::Bool = false)
    Yf = Float64[Float64(pval(Y_nuc[i])) for i in eachindex(Y_nuc)]
    comp_f = _comp_from_nuc(ρf, Yf, Z_vec, A_vec)
    eq = equilibrate_comp(ρf, Tf, comp_f; pairs, coulomb, hs, par)
    eq.ok || throw(EOSConvergenceError(ρf, Tf, eq.rnorm, "precomp_eos_lte_nuc"))
    u0, p0 = eos_nonlte_dens(ρf, Tf, eq.nH2, eq.nH, eq.nHp, eq.nHe, eq.nHep, eq.nHepp;
                             n_n = comp_f.n_n, hi = eq.hi, pairs, coulomb, hs, par)
    Fw = _ift_factor_w(eq.z, Tf, comp_f; pairs, coulomb, hs, par)
    pre0 = EosLteNucPrecomp(ρf, Tf, u0, p0, eq.z, Fw, false, (0.0, 0.0, 0.0, 0.0))
    if !with_derivs
        return pre0
    end
    # Exact 2-lane IFT (du/dρ, du/dT, dp/dρ, dp/dT) reusing eq.z and Fw (zero extra equilibrate!)
    D2 = ForwardDiff.Dual{ForwardDiff.Tag{typeof(precomp_eos_lte_nuc),Float64},Float64,2}
    ρd = D2(ρf, ForwardDiff.Partials((1.0, 0.0)))
    Td = D2(Tf, ForwardDiff.Partials((0.0, 1.0)))
    ud, pd = eos_lte_nuc(ρd, Td, Yf, Z_vec, A_vec; pairs, coulomb, hs, par, precomp = pre0)
    pu = ForwardDiff.partials(ud); pp = ForwardDiff.partials(pd)
    return EosLteNucPrecomp(ρf, Tf, u0, p0, eq.z, Fw, true, (pu[1], pu[2], pp[1], pp[2]))
end

"""
    eos_lte_nuc(ρ, T, Y_nuc, Z_vec, A_vec; pairs=true, coulomb=true, hs=true, par=DEFAULT_HSPAR, precomp=nothing, z0=nothing) -> (u, p)

Unified, Maxwell-consistent multi-stage LTE EOS for any nuclear abundance vector `Y_nuc`
inside the ONE `FreeEnergyEOS` model (from neutral atoms at 100 K through partial NIST metal
ionization at 10⁴–10⁶ K to bare nuclei + relativistic `e±` pairs at 10⁹ K).
Lifts `(u, p)` to arbitrary `ForwardDiff.Dual` in `(ρ, T, Y_nuc)` via the exact Implicit
Function Theorem with ZERO nested ForwardDiff and an exact zero-partial fast path.
"""
const _LteIftDual1 = ForwardDiff.Dual{_PesCompTag,Float64,1}
const _LteIftDual8 = ForwardDiff.Dual{_PesCompTag,Float64,8}

@inline _lane_part(x::ForwardDiff.Dual, c::Int) = @inbounds ForwardDiff.partials(x)[c]
@inline _lane_part(::Real, ::Int) = 0.0

@noinline function _eos_lte_ift_eval(w::Vector{Float64}, Fw::LU{Float64,Matrix{Float64},Vector{Int}},
                                     ρd::D, Td::D, comp_D::GasComp{D},
                                     pairs::Bool, coulomb::Bool, hs::Bool, par::HSPar) where {K,D<:ForwardDiff.Dual{_PesCompTag,Float64,K}}
    nw = length(w)
    R_D = _chem_resid_comp(convert(Vector{D}, w), Td, comp_D; pairs, coulomb, hs, par)
    dw_mat = zeros(Float64, nw, K)
    rhs_c  = Vector{Float64}(undef, nw)
    @inbounds for c in 1:K
        nz_c = false
        for i in 1:nw
            v = ForwardDiff.partials(R_D[i])[c]
            rhs_c[i] = v
            v != 0.0 && (nz_c = true)
        end
        if nz_c
            sol_c = -(Fw \ rhs_c)
            for i in 1:nw
                dw_mat[i, c] = sol_c[i]
            end
        end
    end
    w_D = Vector{D}(undef, nw)
    @inbounds for i in 1:nw
        w_D[i] = D(w[i], ForwardDiff.Partials{K,Float64}(ntuple(c -> @inbounds(dw_mat[i, c]), Val(K))))
    end
    hm = comp_D.has_metals
    hi_D = hm ? eval_metal_stages(comp_D, Td, exp(w_D[9]), w_D[5], w_D[6], w_D[7], w_D[8])[1] : empty_heavy_ions(D)
    nH2_D, nH_D, nHp_D, nHe_D, nHep_D, nHepp_D, _, _ =
        _unpack_z_full(w_D, comp_D.nH_tot, comp_D.nHe_tot, convert(D, -1.0e6), comp_D.has_H, comp_D.has_He, hm)
    return eos_nonlte_dens(ρd, Td, nH2_D, nH_D, nHp_D, nHe_D, nHep_D, nHepp_D;
                           n_n = comp_D.n_n, hi = hi_D, pairs, coulomb, hs, par)
end

function eos_lte_nuc(ρ, T, Y_nuc::AbstractVector,
                     Z_vec::AbstractVector{Float64}, A_vec::AbstractVector{Float64};
                     pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                     par::HSPar = DEFAULT_HSPAR,
                     precomp::Union{Nothing,EosLteNucPrecomp} = nothing,
                     z0::Union{Nothing,Vector{Float64}} = nothing)
    S = promote_type(typeof(ρ), typeof(T), eltype(Y_nuc), Float64)
    ρf = Float64(pval(ρ))
    Tf = Float64(pval(T))
    use_pre = precomp !== nothing && precomp.ρ == ρf && precomp.T == Tf

    if !(S <: ForwardDiff.Dual)
        if use_pre
            return precomp.u0, precomp.p0
        end
        Yf = Float64[Float64(pval(Y_nuc[i])) for i in eachindex(Y_nuc)]
        comp_f = _comp_from_nuc(ρf, Yf, Z_vec, A_vec)
        eq = equilibrate_comp(ρf, Tf, comp_f; pairs, coulomb, hs, z0, par)
        eq.ok || throw(EOSConvergenceError(ρf, Tf, eq.rnorm, "eos_lte_nuc"))
        return eos_nonlte_dens(ρf, Tf, eq.nH2, eq.nH, eq.nHp, eq.nHe, eq.nHep, eq.nHepp;
                               n_n = comp_f.n_n, hi = eq.hi, pairs, coulomb, hs, par)
    end

    # Check if all outer Dual partials are zero (inactive zone in assemble_band! coloring!)
    zpart = !(_hasder(ρ) || _hasder(T))
    if zpart && eltype(Y_nuc) <: ForwardDiff.Dual
        @inbounds for i in eachindex(Y_nuc)
            _hasder(Y_nuc[i]) && (zpart = false; break)
        end
    end
    if zpart
        if use_pre
            return convert(S, precomp.u0), convert(S, precomp.p0)
        end
        Yf = Float64[Float64(pval(Y_nuc[i])) for i in eachindex(Y_nuc)]
        comp_f = _comp_from_nuc(ρf, Yf, Z_vec, A_vec)
        eq = equilibrate_comp(ρf, Tf, comp_f; pairs, coulomb, hs, z0, par)
        eq.ok || throw(EOSConvergenceError(ρf, Tf, eq.rnorm, "eos_lte_nuc"))
        u0, p0 = eos_nonlte_dens(ρf, Tf, eq.nH2, eq.nH, eq.nHp, eq.nHe, eq.nHep, eq.nHepp;
                                 n_n = comp_f.n_n, hi = eq.hi, pairs, coulomb, hs, par)
        return convert(S, u0), convert(S, p0)
    end
    ForwardDiff.valtype(S) <: ForwardDiff.Dual && error("eos_lte_nuc: 1-level IFT does not take nested Duals")

    # Exact 1-level Implicit Function Theorem lift in (ρ, T, Y_nuc) batched over active lanes via fixed _LteIftDual1/8
    if use_pre
        w  = precomp.w
        Fw = precomp.Fw
    else
        Yf = Float64[Float64(pval(Y_nuc[i])) for i in eachindex(Y_nuc)]
        comp_f = _comp_from_nuc(ρf, Yf, Z_vec, A_vec)
        eq = equilibrate_comp(ρf, Tf, comp_f; pairs, coulomb, hs, z0, par)
        eq.ok || throw(EOSConvergenceError(ρf, Tf, eq.rnorm, "eos_lte_nuc"))
        w  = eq.z
        Fw = _ift_factor_w(w, Tf, comp_f; pairs, coulomb, hs, par)
    end

    C = ForwardDiff.npartials(S)
    ny = length(Y_nuc)
    y_dual = eltype(Y_nuc) <: ForwardDiff.Dual
    act = Int[]
    @inbounds for c in 1:C
        active_c = (_lane_part(ρ, c) != 0.0) || (_lane_part(T, c) != 0.0)
        if !active_c && y_dual
            for i in eachindex(Y_nuc)
                if _lane_part(Y_nuc[i], c) != 0.0
                    active_c = true; break
                end
            end
        end
        active_c && push!(act, c)
    end

    if length(act) == 1
        c1 = @inbounds act[1]
        ρ1 = _LteIftDual1(ρf, ForwardDiff.Partials((_lane_part(ρ, c1),)))
        T1 = _LteIftDual1(Tf, ForwardDiff.Partials((_lane_part(T, c1),)))
        Y1 = Vector{_LteIftDual1}(undef, ny)
        @inbounds for (k, idx) in enumerate(eachindex(Y_nuc))
            yi = Y_nuc[idx]
            Y1[k] = _LteIftDual1(Float64(pval(yi)), ForwardDiff.Partials((_lane_part(yi, c1),)))
        end
        comp_1 = _comp_from_nuc(ρ1, Y1, Z_vec, A_vec)
        u1, p1 = _eos_lte_ift_eval(w, Fw, ρ1, T1, comp_1, pairs, coulomb, hs, par)
        du1 = ForwardDiff.partials(u1)[1]; dp1 = ForwardDiff.partials(p1)[1]
        u_S = S(ForwardDiff.value(u1), ForwardDiff.Partials{C,Float64}(ntuple(c -> c == c1 ? du1 : 0.0, Val(C))))
        p_S = S(ForwardDiff.value(p1), ForwardDiff.Partials{C,Float64}(ntuple(c -> c == c1 ? dp1 : 0.0, Val(C))))
        return u_S, p_S
    end

    du_vec = zeros(Float64, C)
    dp_vec = zeros(Float64, C)
    u_val = 0.0; p_val = 0.0
    Y8 = Vector{_LteIftDual8}(undef, ny)
    nact = length(act)
    @inbounds for k0 in 1:8:nact
        nb = min(8, nact - k0 + 1)
        ρ8 = _LteIftDual8(ρf, ForwardDiff.Partials{8,Float64}(ntuple(j -> j <= nb ? _lane_part(ρ, act[k0 + j - 1]) : 0.0, Val(8))))
        T8 = _LteIftDual8(Tf, ForwardDiff.Partials{8,Float64}(ntuple(j -> j <= nb ? _lane_part(T, act[k0 + j - 1]) : 0.0, Val(8))))
        for (k, idx) in enumerate(eachindex(Y_nuc))
            yi = Y_nuc[idx]
            Y8[k] = _LteIftDual8(Float64(pval(yi)),
                                 ForwardDiff.Partials{8,Float64}(ntuple(j -> j <= nb ? _lane_part(yi, act[k0 + j - 1]) : 0.0, Val(8))))
        end
        comp_8 = _comp_from_nuc(ρ8, Y8, Z_vec, A_vec)
        u8, p8 = _eos_lte_ift_eval(w, Fw, ρ8, T8, comp_8, pairs, coulomb, hs, par)
        u_val = ForwardDiff.value(u8); p_val = ForwardDiff.value(p8)
        pu8 = ForwardDiff.partials(u8); pp8 = ForwardDiff.partials(p8)
        for j in 1:nb
            c = act[k0 + j - 1]
            du_vec[c] = pu8[j]
            dp_vec[c] = pp8[j]
        end
    end
    u_S = S(u_val, ForwardDiff.Partials{C,Float64}(ntuple(c -> @inbounds(du_vec[c]), Val(C))))
    p_S = S(p_val, ForwardDiff.Partials{C,Float64}(ntuple(c -> @inbounds(dp_vec[c]), Val(C))))
    return u_S, p_S
end

"""
    eos_lte_up(ρ, T, X=0.75, Y=0.25, Z=0.0; pairs=true, coulomb=true, hs=true, par=DEFAULT_HSPAR) -> (u, p)

`ForwardDiff.Dual`-generic `(u [erg g⁻¹], p [dyn cm⁻²])` entry point for `eos_lte(ρ, T; X, Y, Z)`
using the exact 1-level Implicit Function Theorem lift (zero nested ForwardDiff) on `_comp_from_xyz`.
Used by `LteCache.lte_eos` above the table upper density edge (`log10(ρ) > 1.5`) at low `T` where
He is not yet fully stripped.
"""
function eos_lte_up(ρ, T, X::Float64 = 0.75, Y::Float64 = 0.25, Z::Float64 = 0.0;
                    pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                    par::HSPar = DEFAULT_HSPAR)
    S = promote_type(typeof(ρ), typeof(T), Float64)
    ρf = Float64(pval(ρ))
    Tf = Float64(pval(T))
    comp_f = _comp_from_xyz(ρf, X, Y, Z)
    eq = equilibrate_comp(ρf, Tf, comp_f; pairs, coulomb, hs, par)
    eq.ok || throw(EOSConvergenceError(ρf, Tf, eq.rnorm, "eos_lte_up (X=$X, Y=$Y, Z=$Z)"))

    if !(S <: ForwardDiff.Dual)
        return eos_nonlte_dens(ρf, Tf, eq.nH2, eq.nH, eq.nHp, eq.nHe, eq.nHep, eq.nHepp;
                               n_n = comp_f.n_n, hi = eq.hi, pairs, coulomb, hs, par)
    end

    zpart = !(_hasder(ρ) || _hasder(T))
    if zpart
        u0, p0 = eos_nonlte_dens(ρf, Tf, eq.nH2, eq.nH, eq.nHp, eq.nHe, eq.nHep, eq.nHepp;
                                 n_n = comp_f.n_n, hi = eq.hi, pairs, coulomb, hs, par)
        return convert(S, u0), convert(S, p0)
    end

    ForwardDiff.valtype(S) <: ForwardDiff.Dual && error("eos_lte_up: 1-level IFT does not take nested Duals")
    w  = eq.z
    Fw = _ift_factor_w(w, Tf, comp_f; pairs, coulomb, hs, par)
    C = ForwardDiff.npartials(S)
    act = Int[]
    @inbounds for c in 1:C
        ((_lane_part(ρ, c) != 0.0) || (_lane_part(T, c) != 0.0)) && push!(act, c)
    end
    if length(act) == 1
        c1 = @inbounds act[1]
        ρ1 = _LteIftDual1(ρf, ForwardDiff.Partials((_lane_part(ρ, c1),)))
        T1 = _LteIftDual1(Tf, ForwardDiff.Partials((_lane_part(T, c1),)))
        comp_1 = _comp_from_xyz(ρ1, X, Y, Z)
        u1, p1 = _eos_lte_ift_eval(w, Fw, ρ1, T1, comp_1, pairs, coulomb, hs, par)
        du1 = ForwardDiff.partials(u1)[1]; dp1 = ForwardDiff.partials(p1)[1]
        u_S = S(ForwardDiff.value(u1), ForwardDiff.Partials{C,Float64}(ntuple(c -> c == c1 ? du1 : 0.0, Val(C))))
        p_S = S(ForwardDiff.value(p1), ForwardDiff.Partials{C,Float64}(ntuple(c -> c == c1 ? dp1 : 0.0, Val(C))))
        return u_S, p_S
    end
    du_vec = zeros(Float64, C)
    dp_vec = zeros(Float64, C)
    u_val = 0.0; p_val = 0.0
    nact = length(act)
    @inbounds for k0 in 1:8:nact
        nb = min(8, nact - k0 + 1)
        ρ8 = _LteIftDual8(ρf, ForwardDiff.Partials{8,Float64}(ntuple(j -> j <= nb ? _lane_part(ρ, act[k0 + j - 1]) : 0.0, Val(8))))
        T8 = _LteIftDual8(Tf, ForwardDiff.Partials{8,Float64}(ntuple(j -> j <= nb ? _lane_part(T, act[k0 + j - 1]) : 0.0, Val(8))))
        comp_8 = _comp_from_xyz(ρ8, X, Y, Z)
        u8, p8 = _eos_lte_ift_eval(w, Fw, ρ8, T8, comp_8, pairs, coulomb, hs, par)
        u_val = ForwardDiff.value(u8); p_val = ForwardDiff.value(p8)
        pu8 = ForwardDiff.partials(u8); pp8 = ForwardDiff.partials(p8)
        for j in 1:nb
            c = act[k0 + j - 1]
            du_vec[c] = pu8[j]
            dp_vec[c] = pp8[j]
        end
    end
    u_S = S(u_val, ForwardDiff.Partials{C,Float64}(ntuple(c -> @inbounds(du_vec[c]), Val(C))))
    p_S = S(p_val, ForwardDiff.Partials{C,Float64}(ntuple(c -> @inbounds(dp_vec[c]), Val(C))))
    return u_S, p_S
end
