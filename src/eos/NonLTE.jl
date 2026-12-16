# ==============================================================================
# 8. Non-LTE & Fully-Ionised EOS Directly from f_total
# ==============================================================================
function _atom_ep(data::Vector{Tuple{Float64,Float64,Float64}}, T, nc, α3::Float64 = 1.0)
    kT = K_BOLTZ * T; v1 = data[1][3]
    z = zero(T + nc); e = zero(T + nc); dv = zero(T + nc)
    @inbounds for i in eachindex(data)
        Ei, gi, vi = data[i]
        arg = -Ei / kT - nc * α3 * (vi - v1)
        if pval(arg) > -700.0
            t = gi * exp(arg)
            z += t; e += t * Ei; dv += t * (vi - v1)
        end
    end
    return e / z, nc * α3 * (v1 + dv / z)
end

function _h2_ep(T, nc; par::HSPar = DEFAULT_HSPAR)
    α3 = par.α_ub_H2^3
    kT = K_BOLTZ * T
    zp = zero(T); ep = zero(T)
    Es = H2_BOUND_LEVELS.E
    gs = H2_BOUND_LEVELS.g
    @inbounds for i in eachindex(Es)
        arg = -Es[i] / kT
        if pval(arg) > -700.0
            t = gs[i] * exp(arg)
            zp += t; ep += t * Es[i]
        end
    end
    return ep / zp, nc * α3 * V_H2_UNIT
end

# Lightweight non-Real N-component dual number (v, d::NTuple{N,T}) for single-pass
# Coulomb + hard-sphere differentiation (N=2 in eos_nonlte_dens, N=7 in delta_mu_ex_7)
# with ZERO ForwardDiff tag nesting!
struct SDual{N,T}
    v::T
    d::NTuple{N,T}
end

@inline _sdual_const(::Val{N}, x::T) where {N,T} = SDual{N,T}(x, ntuple(_ -> zero(T), Val(N)))
@inline _sdual_var(::Val{N}, x::T, k::Int) where {N,T} = SDual{N,T}(x, ntuple(i -> i == k ? one(T) : zero(T), Val(N)))
@inline function _sdual_heavy_ions(::Val{N}, hi::HeavyIons, ::Type{ET}) where {N,ET}
    !hi.active && return empty_heavy_ions(SDual{N,ET})
    c(x) = _sdual_const(Val(N), convert(ET, x))
    return HeavyIons{SDual{N,ET}}(true, c(hi.n_I), c(hi.n_I_ion), c(hi.ne_I),
                                  c(hi.S53_I), c(hi.v_ub_I), c(hi.f_id_I), c(hi.e_ion_I))
end

@inline Base.zero(::Type{SDual{N,T}}) where {N,T} = SDual{N,T}(zero(T), ntuple(_ -> zero(T), Val(N)))
@inline Base.zero(::SDual{N,T}) where {N,T}       = SDual{N,T}(zero(T), ntuple(_ -> zero(T), Val(N)))
@inline Base.one(::Type{SDual{N,T}}) where {N,T}  = SDual{N,T}(one(T),  ntuple(_ -> zero(T), Val(N)))
@inline Base.one(::SDual{N,T}) where {N,T}        = SDual{N,T}(one(T),  ntuple(_ -> zero(T), Val(N)))
@inline Base.convert(::Type{SDual{N,T}}, x::SDual{N,T}) where {N,T} = x
@inline Base.convert(::Type{SDual{N,T}}, x::Real) where {N,T} = _sdual_const(Val(N), convert(T, x))
@inline SDual{N,T}(x::SDual{N,T}) where {N,T} = x
@inline SDual{N,T}(x::Real) where {N,T} = _sdual_const(Val(N), convert(T, x))

@inline Base.:+(a::SDual{N}, b::SDual{N}) where {N} = SDual(a.v + b.v, ntuple(i -> a.d[i] + b.d[i], Val(N)))
@inline Base.:+(a::SDual{N}, b::Real)     where {N} = SDual(a.v + b, a.d)
@inline Base.:+(a::Real, b::SDual{N})     where {N} = SDual(a + b.v, b.d)
@inline Base.:-(a::SDual{N})              where {N} = SDual(-a.v, ntuple(i -> -a.d[i], Val(N)))
@inline Base.:-(a::SDual{N}, b::SDual{N}) where {N} = SDual(a.v - b.v, ntuple(i -> a.d[i] - b.d[i], Val(N)))
@inline Base.:-(a::SDual{N}, b::Real)     where {N} = SDual(a.v - b, a.d)
@inline Base.:-(a::Real, b::SDual{N})     where {N} = SDual(a - b.v, ntuple(i -> -b.d[i], Val(N)))
@inline Base.:*(a::SDual{N}, b::SDual{N}) where {N} = SDual(a.v * b.v, ntuple(i -> a.d[i] * b.v + a.v * b.d[i], Val(N)))
@inline Base.:*(a::SDual{N}, b::Real)     where {N} = SDual(a.v * b, ntuple(i -> a.d[i] * b, Val(N)))
@inline Base.:*(a::Real, b::SDual{N})     where {N} = SDual(a * b.v, ntuple(i -> a * b.d[i], Val(N)))
@inline function Base.:/(a::SDual{N}, b::SDual{N}) where {N}
    iv = inv(b.v); q = a.v * iv
    return SDual(q, ntuple(i -> (a.d[i] - q * b.d[i]) * iv, Val(N)))
end
@inline Base.:/(a::SDual{N}, b::Real) where {N} = (iv = inv(b); SDual(a.v * iv, ntuple(i -> a.d[i] * iv, Val(N))))
@inline function Base.:/(a::Real, b::SDual{N}) where {N}
    iv = inv(b.v); q = a * iv; f = -q * iv
    return SDual(q, ntuple(i -> f * b.d[i], Val(N)))
end
@inline function Base.sqrt(a::SDual{N}) where {N}
    s = sqrt(a.v); f = 0.5 / s
    return SDual(s, ntuple(i -> f * a.d[i], Val(N)))
end
@inline function Base.cbrt(a::SDual{N}) where {N}
    c = cbrt(a.v); f = (1.0 / 3.0) / (c * c)
    return SDual(c, ntuple(i -> f * a.d[i], Val(N)))
end
@inline function Base.log(a::SDual{N}) where {N}
    iv = inv(a.v)
    return SDual(log(a.v), ntuple(i -> iv * a.d[i], Val(N)))
end
@inline function Base.log1p(a::SDual{N}) where {N}
    iv = inv(one(a.v) + a.v)
    return SDual(log1p(a.v), ntuple(i -> iv * a.d[i], Val(N)))
end
@inline function Base.exp(a::SDual{N}) where {N}
    e = exp(a.v)
    return SDual(e, ntuple(i -> e * a.d[i], Val(N)))
end
@inline function Base.tanh(a::SDual{N}) where {N}
    t = tanh(a.v); f = one(t) - t * t
    return SDual(t, ntuple(i -> f * a.d[i], Val(N)))
end
@inline function Base.atan(a::SDual{N}) where {N}
    f = inv(one(a.v) + a.v * a.v)
    return SDual(atan(a.v), ntuple(i -> f * a.d[i], Val(N)))
end
@inline function Base.asinh(a::SDual{N}) where {N}
    f = inv(sqrt(one(a.v) + a.v * a.v))
    return SDual(asinh(a.v), ntuple(i -> f * a.d[i], Val(N)))
end
@inline function Base.:^(a::SDual{N}, p::Real) where {N}
    v = a.v^p
    f = p * (a.v^(p - 1))
    return SDual(v, ntuple(i -> f * a.d[i], Val(N)))
end
@inline function Base.:^(a::SDual{N}, p::Int) where {N}
    v = a.v^p
    f = p * (a.v^(p - 1))
    return SDual(v, ntuple(i -> f * a.d[i], Val(N)))
end
@inline function Base.:^(a::SDual{N}, b::SDual{N}) where {N}
    v = a.v^b.v
    lv = log(a.v)
    fa = b.v * v / a.v
    fb = v * lv
    return SDual(v, ntuple(i -> fa * a.d[i] + fb * b.d[i], Val(N)))
end
@inline function Base.:^(a::Real, b::SDual{N}) where {N}
    v = a^b.v
    f = v * log(a)
    return SDual(v, ntuple(i -> f * b.d[i], Val(N)))
end

FermiDirac.pval(x::SDual) = pval(x.v)

"""
    eos_nonlte_dens(ρ, T, nH2, nH, nHp, nHe, nHep, nHepp; ...) -> (u, p)

Exact specific internal energy `u` [erg g⁻¹] and gas pressure `p` [dyn cm⁻²]
derived analytically from `f_total` at fixed species populations (by the Helmholtz Envelope
Theorem, exact for both non-LTE primordial states and equilibrium multi-stage metal states).
Nested-ForwardDiff safe (uses non-`Real` `SDual{2}`).
"""
@inline _lift_hi_maybe(::Type{S}, hi::HeavyIons{S}) where {S} = hi
@inline _lift_hi_maybe(::Type{S}, hi::HeavyIons) where {S} =
    !hi.active ? empty_heavy_ions(S) :
    HeavyIons{S}(true, convert(S, hi.n_I), convert(S, hi.n_I_ion), convert(S, hi.ne_I),
                 convert(S, hi.S53_I), convert(S, hi.v_ub_I), convert(S, hi.f_id_I), convert(S, hi.e_ion_I))

@inline _hi_outer_const(::Type{S}, hi::HeavyIons) where {S} =
    !hi.active || (_outer_const(convert(S, hi.n_I)) && _outer_const(convert(S, hi.n_I_ion)) &&
                   _outer_const(convert(S, hi.ne_I)) && _outer_const(convert(S, hi.S53_I)) &&
                   _outer_const(convert(S, hi.v_ub_I)) && _outer_const(convert(S, hi.f_id_I)) &&
                   _outer_const(convert(S, hi.e_ion_I)))

@inline _hi_value(::Type{V}, hi::HeavyIons) where {V} =
    !hi.active ? empty_heavy_ions(V) :
    HeavyIons{V}(true, ForwardDiff.value(hi.n_I), ForwardDiff.value(hi.n_I_ion),
                 ForwardDiff.value(hi.ne_I), ForwardDiff.value(hi.S53_I),
                 ForwardDiff.value(hi.v_ub_I), ForwardDiff.value(hi.f_id_I),
                 ForwardDiff.value(hi.e_ion_I))

@inline _hi_val_const(::Type{S}, hi::HeavyIons) where {S<:ForwardDiff.Dual} =
    !hi.active || (_val_const(convert(S, hi.n_I)) && _val_const(convert(S, hi.n_I_ion)) &&
                   _val_const(convert(S, hi.ne_I)) && _val_const(convert(S, hi.S53_I)) &&
                   _val_const(convert(S, hi.v_ub_I)) && _val_const(convert(S, hi.f_id_I)) &&
                   _val_const(convert(S, hi.e_ion_I)))

@inline function _hi_strip_val_layer(::Type{S}, hi::HeavyIons) where {Tag,V<:ForwardDiff.Dual,C,S<:ForwardDiff.Dual{Tag,V,C}}
    V0 = ForwardDiff.valtype(V)
    S1 = ForwardDiff.Dual{Tag,V0,C}
    !hi.active && return empty_heavy_ions(S1)
    return HeavyIons{S1}(true,
                         _strip_val_layer(convert(S, hi.n_I)),
                         _strip_val_layer(convert(S, hi.n_I_ion)),
                         _strip_val_layer(convert(S, hi.ne_I)),
                         _strip_val_layer(convert(S, hi.S53_I)),
                         _strip_val_layer(convert(S, hi.v_ub_I)),
                         _strip_val_layer(convert(S, hi.f_id_I)),
                         _strip_val_layer(convert(S, hi.e_ion_I)))
end

const _EosBaseOut{V} = Tuple{V,V,Bool,V,V,V,V,V,Bool,V,V}

mutable struct _EosBaseVecSlot{V}
    valid::Bool
    kv::Vector{V}
    flags::Tuple{Bool,Bool,Bool,Bool,HSPar}
    out::_EosBaseOut{V}
end
function _EosBaseVecSlot{V}() where {V}
    z = zero(V)
    o0 = (z, z, false, z, z, z, z, z, false, z, z)
    return _EosBaseVecSlot{V}(false, fill(z, 23), (false, true, true, true, DEFAULT_HSPAR), o0)
end

mutable struct _EosBaseMemo
    f64::_EosBaseVecSlot{Float64}
    d1_slots::Dict{DataType,Any}
end
_EosBaseMemo() = _EosBaseMemo(_EosBaseVecSlot{Float64}(), Dict{DataType,Any}())

@inline function _get_eos_base_slot(d::Dict{DataType,Any}, ::Type{V}) where {V}
    sl = get(d, V, nothing)
    if sl === nothing
        sl = _EosBaseVecSlot{V}()
        d[V] = sl
    end
    return sl::_EosBaseVecSlot{V}
end

const _SLOT_EOS_BASE_MEMO = [_EosBaseMemo() for _ in 1:TITAN_MAX_SLOTS]

@inline function _get_eos_base_memo()
    s = titan_slot()
    s > 0 && return @inbounds _SLOT_EOS_BASE_MEMO[s]
    tls = task_local_storage()
    m = get(tls, :titan_eos_base_memo, nothing)
    if m === nothing
        m = _EosBaseMemo()
        tls[:titan_eos_base_memo] = m
    end
    return m::_EosBaseMemo
end

@inline function _eos_slot_check_and_store!(sl::_EosBaseVecSlot{V},
                                            ρ::V, T::V, nH2::V, nH::V, nHp::V, nHe::V, nHep::V, nHepp::V,
                                            nHm::V, nH2p::V, nLi::V, nLip::V, nD::V, nDp::V, nHD::V, n_n::V,
                                            hi::HeavyIons{V}, pairs::Bool, coulomb::Bool, hs::Bool, par::HSPar) where {V}
    fl = (hi.active, pairs, coulomb, hs, par)
    kv = sl.kv
    if sl.valid && sl.flags == fl &&
       @inbounds(kv[1] === ρ && kv[2] === T && kv[3] === nH2 && kv[4] === nH && kv[5] === nHp &&
                 kv[6] === nHe && kv[7] === nHep && kv[8] === nHepp && kv[9] === nHm && kv[10] === nH2p &&
                 kv[11] === nLi && kv[12] === nLip && kv[13] === nD && kv[14] === nDp && kv[15] === nHD &&
                 kv[16] === n_n && kv[17] === hi.n_I && kv[18] === hi.n_I_ion && kv[19] === hi.ne_I &&
                 kv[20] === hi.S53_I && kv[21] === hi.v_ub_I && kv[22] === hi.f_id_I && kv[23] === hi.e_ion_I)
        return sl.out
    end
    out = _eos_nonlte_base_terms(ρ, T, nH2, nH, nHp, nHe, nHep, nHepp, nHm, nH2p, nLi, nLip, nD, nDp, nHD, n_n, hi, pairs, coulomb, hs, par)
    @inbounds begin
        kv[1] = ρ; kv[2] = T; kv[3] = nH2; kv[4] = nH; kv[5] = nHp
        kv[6] = nHe; kv[7] = nHep; kv[8] = nHepp; kv[9] = nHm; kv[10] = nH2p
        kv[11] = nLi; kv[12] = nLip; kv[13] = nD; kv[14] = nDp; kv[15] = nHD
        kv[16] = n_n; kv[17] = hi.n_I; kv[18] = hi.n_I_ion; kv[19] = hi.ne_I
        kv[20] = hi.S53_I; kv[21] = hi.v_ub_I; kv[22] = hi.f_id_I; kv[23] = hi.e_ion_I
    end
    sl.flags = fl; sl.out = out; sl.valid = true
    return out
end

@inline function _eos_nonlte_base_cached(ρ::Float64, T::Float64, nH2::Float64, nH::Float64, nHp::Float64, nHe::Float64, nHep::Float64, nHepp::Float64,
                                         nHm::Float64, nH2p::Float64, nLi::Float64, nLip::Float64, nD::Float64, nDp::Float64, nHD::Float64, n_n::Float64,
                                         hi::HeavyIons{Float64}, pairs::Bool, coulomb::Bool, hs::Bool, par::HSPar)
    return _eos_slot_check_and_store!(_get_eos_base_memo().f64, ρ, T, nH2, nH, nHp, nHe, nHep, nHepp,
                                      nHm, nH2p, nLi, nLip, nD, nDp, nHD, n_n, hi, pairs, coulomb, hs, par)
end

@inline function _eos_nonlte_base_cached(ρ::V, T::V, nH2::V, nH::V, nHp::V, nHe::V, nHep::V, nHepp::V,
                                         nHm::V, nH2p::V, nLi::V, nLip::V, nD::V, nDp::V, nHD::V, n_n::V,
                                         hi::HeavyIons{V}, pairs::Bool, coulomb::Bool, hs::Bool, par::HSPar) where {Tag,C,V<:ForwardDiff.Dual{Tag,Float64,C}}
    if C <= 8
        sl1 = _get_eos_base_slot(_get_eos_base_memo().d1_slots, V)
        return _eos_slot_check_and_store!(sl1, ρ, T, nH2, nH, nHp, nHe, nHep, nHepp,
                                          nHm, nH2p, nLi, nLip, nD, nDp, nHD, n_n, hi, pairs, coulomb, hs, par)
    end
    return _eos_nonlte_base_terms(ρ, T, nH2, nH, nHp, nHe, nHep, nHepp, nHm, nH2p, nLi, nLip, nD, nDp, nHD, n_n, hi, pairs, coulomb, hs, par)
end

@inline function _eos_nonlte_base_cached(ρ::V, T::V, nH2::V, nH::V, nHp::V, nHe::V, nHep::V, nHepp::V,
                                         nHm::V, nH2p::V, nLi::V, nLip::V, nD::V, nDp::V, nHD::V, n_n::V,
                                         hi::HeavyIons{V}, pairs::Bool, coulomb::Bool, hs::Bool, par::HSPar) where {V}
    return _eos_nonlte_base_terms(ρ, T, nH2, nH, nHp, nHe, nHep, nHepp, nHm, nH2p, nLi, nLip, nD, nDp, nHD, n_n, hi, pairs, coulomb, hs, par)
end

@noinline function _eos_nonlte_base_terms(ρ::V, T::V, nH2::V, nH::V, nHp::V, nHe::V, nHep::V, nHepp::V,
                                nHm::V, nH2p::V, nLi::V, nLip::V, nD::V, nDp::V, nHD::V, n_n::V,
                                hi::HeavyIons{V}, pairs::Bool, coulomb::Bool, hs::Bool, par::HSPar) where {V}
    kT = K_BOLTZ * T
    n_heavy = nH2 + nH + nHp + nHe + nHep + nHepp + nHm + nH2p + nLi + nLip + nD + nDp + nHD + n_n + hi.n_I
    E_heavy = (1.5 * (n_heavy - nH2p) + 2.5 * nH2p) * kT +
              nH2 * E0_H2 + nH * E0_H + nHp * E0_HP + nHm * E0_HM + nH2p * E0_H2P +
              nHe * E0_HE + nHep * E0_HEP + nHepp * E0_HEPP +
              nLi * E0_LI + nLip * E0_LIP + nD * E0_D + nDp * E0_DP + nHD * E0_HD +
              hi.e_ion_I
    n_extra1 = nH2p + nLip + nDp
    ne = nHp + nHep + 2.0 * nHepp + n_extra1 - nHm + hi.ne_I
    ne_pos = pval(ne) > 0.0 ? ne : zero(ne)
    nc = ne_pos + nH + nH2 + nHe + nHep + nD + nHD + (hi.active ? hi.n_I : zero(ne))
    p_ub = hi.active ? (kT * nc * hi.v_ub_I) : zero(n_heavy * kT)
    if pval(nH2 + nHD) > 0.0
        e2, u2 = _h2_ep(T, nc; par)
        E_heavy += (nH2 + nHD) * e2
        p_ub    += (nH2 + nHD) * u2 * kT
    end
    has_nD = pval(nD) > 0.0
    nD_e1 = zero(V); nD_u1_kT = zero(V)
    if has_nD
        e1, u1 = _atom_ep(HI_DATA, T, nc, par.α_ub_H^3)
        nD_e1    = nD * e1
        nD_u1_kT = nD * u1 * kT
    end
    n_heavy_kT = n_heavy * kT
    Pe, Ee = electron_pe(ne_pos, T; pairs)
    n_neut_hs = nH2 + nH + nHe + nD + nHD
    has_ex = (coulomb && pval(ne_pos) > 0.0) || (hs && pval(n_neut_hs) > 0.0)
    dp_ex = zero(V); dE_ex = zero(V)
    if has_ex
        λ_s = _sdual_var(Val(2), one(V), 1)
        t_s = _sdual_var(Val(2), T, 2)
        fc = (coulomb && pval(ne_pos) > 0.0) ?
            f_coulomb(λ_s * ne_pos, λ_s * nHp, λ_s * nHep, λ_s * nHepp,
                      scale_heavy_ions(hi, λ_s), t_s; n_extra1 = λ_s * n_extra1) : zero(SDual{2,V})
        fh = (hs && pval(n_neut_hs) > 0.0) ?
            f_hs_bmcsl(λ_s * (nH2 + nHD), λ_s * (nH + nD), λ_s * nHe, λ_s * (nHp + nDp),
                       λ_s * nHep, λ_s * nHepp, t_s; par) : zero(SDual{2,V})
        f_s = fc + fh
        dp_ex = f_s.d[1] - f_s.v
        dE_ex = f_s.v - T * f_s.d[2]
    end
    return (E_heavy, p_ub, has_nD, nD_e1, nD_u1_kT, n_heavy_kT, Pe, Ee, has_ex, dp_ex, dE_ex)
end

"""Non-LTE specific internal energy and gas pressure in cgs.

With neutral_reference=true, subtract E0_H per H or D nucleus
before summation. Use only with conserved H and D inventories and
the same convention on storage, boundary and transport terms.
"""
function eos_nonlte_dens(ρ, T, nH2, nH, nHp, nHe, nHep, nHepp;
                         nHm = zero(ρ), nH2p = zero(ρ), nLi = zero(ρ), nLip = zero(ρ),
                         nD = zero(ρ), nDp = zero(ρ), nHD = zero(ρ), n_n = zero(ρ),
                         hi::HeavyIons = empty_heavy_ions(promote_type(typeof(ρ), typeof(T), Float64)),
                         pairs::Bool = true, coulomb::Bool = true, hs::Bool = true,
                         par::HSPar = DEFAULT_HSPAR,
                         cr_E_exc = nothing, cr_P_ub = nothing,
                         neutral_reference::Bool = false)
    # The cached base terms use the original energy convention.
    if !neutral_reference && cr_E_exc !== nothing && cr_P_ub !== nothing
        S_out = promote_type(typeof(ρ), typeof(T), typeof(nH2), typeof(nH), typeof(nHp), typeof(nHe),
                             typeof(nHep), typeof(nHepp), typeof(nHm), typeof(nH2p), typeof(nLi), typeof(nLip),
                             typeof(nD), typeof(nDp), typeof(nHD), typeof(n_n), typeof(hi.n_I),
                             typeof(cr_E_exc), typeof(cr_P_ub), Float64)
        if S_out <: ForwardDiff.Dual && _allfinite(cr_E_exc) && _allfinite(cr_P_ub)
            ρS = convert(S_out, ρ); TS = convert(S_out, T)
            sp8 = (convert(S_out, nH2), convert(S_out, nH), convert(S_out, nHp), convert(S_out, nHe),
                   convert(S_out, nHep), convert(S_out, nHepp))
            ex8 = (convert(S_out, nHm), convert(S_out, nH2p), convert(S_out, nLi), convert(S_out, nLip),
                   convert(S_out, nD), convert(S_out, nDp), convert(S_out, nHD), convert(S_out, n_n))
            if _outer_const(ρS) && _outer_const(TS) && all(_outer_const, sp8) && all(_outer_const, ex8) && _hi_outer_const(S_out, hi)
                V = ForwardDiff.valtype(S_out)
                ρV = ForwardDiff.value(ρS); TV = ForwardDiff.value(TS)
                hiV = _hi_value(V, _lift_hi_maybe(S_out, hi))
                bt = _eos_nonlte_base_cached(ρV, TV,
                                             map(ForwardDiff.value, sp8)...,
                                             map(ForwardDiff.value, ex8)...,
                                             hiV, pairs, coulomb, hs, par)
                E_h, p_u, has_nD, nD_e1, nD_u1_kT, nh_kT, Pe_v, Ee_v, has_ex, dp_ex, dE_ex = bt
                E_heavy = _lift_zero_outer(S_out, E_h) + convert(S_out, cr_E_exc)
                p_ub    = _lift_zero_outer(S_out, p_u) + convert(S_out, cr_P_ub)
                if has_nD
                    E_heavy += _lift_zero_outer(S_out, nD_e1)
                    p_ub    += _lift_zero_outer(S_out, nD_u1_kT)
                end
                p = _lift_zero_outer(S_out, nh_kT) + p_ub
                E = E_heavy
                p += _lift_zero_outer(S_out, Pe_v); E += _lift_zero_outer(S_out, Ee_v)
                if has_ex
                    p += _lift_zero_outer(S_out, dp_ex)
                    E += _lift_zero_outer(S_out, dE_ex)
                end
                return E / _lift_zero_outer(S_out, ρV), p
            end
            if ForwardDiff.valtype(S_out) <: ForwardDiff.Dual &&
               _val_const(ρS) && _val_const(TS) && all(_val_const, sp8) && all(_val_const, ex8) && _hi_val_const(S_out, hi)
                ρ1 = _strip_val_layer(ρS); T1 = _strip_val_layer(TS)
                hi1 = _hi_strip_val_layer(S_out, hi)
                bt = _eos_nonlte_base_cached(ρ1, T1,
                                             map(_strip_val_layer, sp8)...,
                                             map(_strip_val_layer, ex8)...,
                                             hi1, pairs, coulomb, hs, par)
                E_h, p_u, has_nD, nD_e1, nD_u1_kT, nh_kT, Pe_v, Ee_v, has_ex, dp_ex, dE_ex = bt
                E_heavy = _embed_val_layer(S_out, E_h) + convert(S_out, cr_E_exc)
                p_ub    = _embed_val_layer(S_out, p_u) + convert(S_out, cr_P_ub)
                if has_nD
                    E_heavy += _embed_val_layer(S_out, nD_e1)
                    p_ub    += _embed_val_layer(S_out, nD_u1_kT)
                end
                p = _embed_val_layer(S_out, nh_kT) + p_ub
                E = E_heavy
                p += _embed_val_layer(S_out, Pe_v); E += _embed_val_layer(S_out, Ee_v)
                if has_ex
                    p += _embed_val_layer(S_out, dp_ex)
                    E += _embed_val_layer(S_out, dE_ex)
                end
                return E / _embed_val_layer(S_out, ρ1), p
            end
        end
    end
    kT = K_BOLTZ * T
    n_heavy = nH2 + nH + nHp + nHe + nHep + nHepp + nHm + nH2p + nLi + nLip + nD + nDp + nHD + n_n + hi.n_I
    ref = neutral_reference ? E0_H : 0.0
    E_heavy = (1.5 * (n_heavy - nH2p) + 2.5 * nH2p) * kT +
              nH2 * (E0_H2 - 2ref) + nH * (E0_H - ref) + nHp * (E0_HP - ref) +
              nHm * (E0_HM - ref) + nH2p * (E0_H2P - 2ref) +
              nHe * E0_HE + nHep * E0_HEP + nHepp * E0_HEPP +
              nLi * E0_LI + nLip * E0_LIP + nD * (E0_D - ref) +
              nDp * (E0_DP - ref) + nHD * (E0_HD - 2ref) +
              hi.e_ion_I
    n_extra1 = nH2p + nLip + nDp
    ne = nHp + nHep + 2.0 * nHepp + n_extra1 - nHm + hi.ne_I
    ne_pos = pval(ne) > 0.0 ? ne : zero(ne)
    nc = ne_pos + nH + nH2 + nHe + nHep + nD + nHD + (hi.active ? hi.n_I : zero(ne))

    p_ub = hi.active ? (kT * nc * hi.v_ub_I) : zero(n_heavy * kT)
    if pval(nH2 + nHD) > 0.0
        e2, u2 = _h2_ep(T, nc; par)
        E_heavy += (nH2 + nHD) * e2
        p_ub += (nH2 + nHD) * u2 * kT
    end
    if cr_E_exc !== nothing && cr_P_ub !== nothing
        E_heavy += cr_E_exc
        p_ub    += cr_P_ub
        if pval(nD) > 0.0
            e1, u1 = _atom_ep(HI_DATA, T, nc, par.α_ub_H^3)
            E_heavy += nD * e1
            p_ub += nD * u1 * kT
        end
    else
        if pval(nH + nD) > 0.0
            e1, u1 = _atom_ep(HI_DATA, T, nc, par.α_ub_H^3)
            E_heavy += (nH + nD) * e1
            p_ub += (nH + nD) * u1 * kT
        end
        if pval(nHe) > 0.0
            eh0, uh0 = _atom_ep(HEI_DATA, T, nc, par.α_ub_He^3)
            E_heavy += nHe * eh0
            p_ub += nHe * uh0 * kT
        end
        if pval(nHep) > 0.0
            eh1, uh1 = _atom_ep(HEII_DATA, T, nc, par.α_ub_He^3)
            E_heavy += nHep * eh1
            p_ub += nHep * uh1 * kT
        end
    end
    p = n_heavy * kT + p_ub
    E = E_heavy

    Pe, Ee = electron_pe(ne_pos, T; pairs)
    p += Pe; E += Ee

    n_neut_hs = nH2 + nH + nHe + nD + nHD
    if (coulomb && pval(ne_pos) > 0.0) || (hs && pval(n_neut_hs) > 0.0)
        S_sd = promote_type(typeof(ρ), typeof(T), typeof(ne_pos), Float64)
        λ_s = _sdual_var(Val(2), one(S_sd), 1)
        t_s = _sdual_var(Val(2), convert(S_sd, T), 2)
        fc = (coulomb && pval(ne_pos) > 0.0) ?
            f_coulomb(λ_s * ne_pos, λ_s * nHp, λ_s * nHep, λ_s * nHepp,
                      scale_heavy_ions(hi, λ_s), t_s; n_extra1 = λ_s * n_extra1) : zero(SDual{2,S_sd})
        fh = (hs && pval(n_neut_hs) > 0.0) ?
            f_hs_bmcsl(λ_s * (nH2 + nHD), λ_s * (nH + nD), λ_s * nHe, λ_s * (nHp + nDp),
                       λ_s * nHep, λ_s * nHepp, t_s; par) : zero(SDual{2,S_sd})
        f_s = fc + fh
        p += f_s.d[1] - f_s.v
        E += f_s.v - T * f_s.d[2]
    end
    return E / ρ, p
end

"""
    eos_full_ion(ρ, T, X, Y, Z=0.0; ...) -> (u, p)

Fully-ionized primordial (`Z == 0`) continuation of `f_total` used solely by `LteCache`
above `log10(T) ≥ 6.6` or `log10(ρ) ≥ 2.0` where H and He are 100% ionized.
Fails loudly for `Z != 0`: metal-bearing compositions must use `eos_lte` or `eos_lte_nuc`.
"""
function eos_full_ion(ρ, T, X::Float64, Y::Float64, Z::Float64 = 0.0;
                      pairs::Bool = true, coulomb::Bool = true, par::HSPar = DEFAULT_HSPAR)
    Z == 0.0 || error("FreeEnergyEOS.eos_full_ion is restricted to primordial Z=0; use eos_lte or eos_lte_nuc for metals (Z=$Z)")
    z = zero(ρ)
    nHp   = ρ * X / M_H
    nHepp = ρ * Y / M_HE
    return eos_nonlte_dens(ρ, T, z, z, nHp, z, z, nHepp; pairs, coulomb, hs = false, par)
end

"""
    thermo_from_up(up_fn, ρ, T; radiation = false) -> NamedTuple

Compute exact thermodynamic derivatives `(P, e, cV, cP, dedρ, χρ, χT, Γ1, ∇ad, δ, cs)` from
any ForwardDiff-compatible `(u, p) = up_fn(ρ, T)` evaluator (gas-only or gas+radiation).
Generic in Dual numbers for TDC/LResp!
"""
function thermo_from_up(up_fn, ρ, T; radiation::Bool = false)
    function _pe(r, t)
        u, p = up_fn(r, t)
        if radiation
            p = p + A_RAD * t^4 / 3.0
            u = u + A_RAD * t^4 / r
        end
        return (p, u)
    end
    P, e = _pe(ρ, T)
    dP_dρ = ForwardDiff.derivative(r -> _pe(r, T)[1], ρ)
    dP_dT = ForwardDiff.derivative(t -> _pe(ρ, t)[1], T)
    de_dρ = ForwardDiff.derivative(r -> _pe(r, T)[2], ρ)
    de_dT = ForwardDiff.derivative(t -> _pe(ρ, t)[2], T)
    χρ  = ρ * dP_dρ / P
    χT  = T * dP_dT / P
    cV  = de_dT
    δ   = χT / χρ
    cP  = cV + (P / (ρ * T)) * (χT * χT / χρ)
    ∇ad = (P * δ) / (T * ρ * cP)
    α   = 1.0 / χρ
    Γ1  = χρ + (P / (ρ * T * cV)) * (χT * χT)
    cs  = sqrt(max(Γ1 * P / ρ, zero(P / ρ)))
    return (; P, e, cV, cP, dedρ = de_dρ, χρ, χT, Γ1, ∇ad, δ, α, cs,
              dP_dρ, dP_dT, de_dρ, de_dT)
end
