"""Compute zone thermodynamic derivatives `(Γ₁, δ, c_P, P_tot, c_s)` directly from the EXACT
SAME `eval_eos` call as the value path (zero duplicate EOS dispatch!)."""
function _zone_conv_thermo(rho, Tgas, cfg::TitanConfig, Yk, lte_tab::Union{Nothing,LTETable}, lrad::Bool;
                           nuc_pre::Union{Nothing,EosLteNucPrecomp} = nothing,
                           rad_wt::Real = 1.0)
    e, p, de_dρ, de_dT, dP_dρ, dP_dT = _eval_eos_up_derivs(rho, Tgas, cfg, Yk, lte_tab; nuc_pre)
    TR    = promote_type(typeof(rho), typeof(Tgas), typeof(rad_wt))
    rw    = lrad ? convert(TR, rad_wt) : zero(TR)
    P_tot = lrad ? (p + rw * (A_RAD * Tgas^4 / 3.0)) : p
    PT    = lrad ? (dP_dT + rw * ((4.0 / 3.0) * A_RAD * Tgas^3)) : dP_dT
    eT    = lrad ? (de_dT + rw * (4.0 * A_RAD * Tgas^3 / rho)) : de_dT
    χρ  = rho * dP_dρ / P_tot
    χT  = Tgas * PT / P_tot
    δ   = χT / χρ
    # Exact subtraction-free Mayer/Maxwell forms (zero cancellation when P_rad >> P_gas!)
    cP  = eT + (Tgas * PT * PT) / (rho * rho * dP_dρ)
    Γ1  = χρ + (Tgas * PT * PT) / (rho * P_tot * eT)
    cs  = _sqrt_nn(Γ1 * P_tot / rho)
    return (Γ1, δ, cP, P_tot, cs)
end

struct _SVec6{S} <: AbstractVector{S}
    t::NTuple{6,S}
    n::Int
end
Base.size(v::_SVec6) = (v.n,)
Base.IndexStyle(::Type{<:_SVec6}) = IndexLinear()
@inline Base.getindex(v::_SVec6, i::Int) = @inbounds v.t[i]

@inline _lr_compl(c) = pval(c) <= 0.0 ? c - pval(c) : c

@inline _lresp_flip_mask(x_col, ns::Int, inc_D::Bool)::Int =
    ((ns >= 2 && pval(x_col[1]) > 0.5) ? 1 : 0) |
    ((ns >= 4 && pval(x_col[4]) > 0.5) ? 2 : 0) |
    ((inc_D && ns >= 6 && pval(x_col[5]) > 0.5) ? 4 : 0)

# Response inputs start with density and temperature. Subtract the majority
# first (1 - major is exact above 1/2) and undo the operations in reverse.
# Subtracting the minor species last on decode can move the majority by an
# ulp even at zero increment. The memoization key uses the same encoding.
@inline function _lr_flip!(z, fm)
    (fm & 1) != 0 && (z[3] = _lr_compl(one(z[3]) - z[3] - z[4]))
    (fm & 2) != 0 && (z[6] = _lr_compl(one(z[6]) - z[6] - z[5]))
    (fm & 4) != 0 && (z[7] = _lr_compl(one(z[7]) - z[7] - z[8]))
    return z
end

@inline function _lr_species(z::AbstractVector{S}, ns, inc_D, fm) where {S}
    xH2   = ns >= 2 ? z[4] : zero(S)
    xHp   = ns >= 1 ? ((fm & 1) != 0 ? one(S) - (z[3] + xH2) : z[3]) : zero(S)
    xHep  = ns >= 4 ? z[5] : zero(S)
    xHepp = ns >= 4 ? ((fm & 2) != 0 ? one(S) - (z[6] + xHep) : z[6]) : zero(S)
    xHD   = inc_D ? z[8] : zero(S)
    xDp   = inc_D ? ((fm & 4) != 0 ? one(S) - (z[7] + xHD) : z[7]) : zero(S)
    return xHp, xH2, xHep, xHepp, xDp, xHD
end

const _AnyCRTripF64 = Union{Nothing,CRTripletSummary{Float64},CRTripletResult{Float64}}

struct _LRespLocal{PT}
    cfg::TitanConfig
    X::Float64
    Y::Float64
    d_over_h::Float64
    inc_D::Bool
    lrad::Bool
    ng_eff::Int
    ns::Int
    n_in::Int
    flip_mask::Int
    edges::Vector{Float64}
    pt::PT
    has_ynuc::Bool
    Y_nuc::Vector{Float64}                  # frozen abundances (`_EMPTY_F64_VEC` when `!has_ynuc`)
    cr::Base.RefValue{_AnyCRTripF64}        # Float64 CR-atom summary/triplet of the last evaluation (see `lresp_aux`)
end

struct _LRespLocalDynY{PT}
    cfg::TitanConfig
    inc_D::Bool
    lrad::Bool
    ng_eff::Int
    ns::Int
    n_base::Int
    flip_mask::Int
    edges::Vector{Float64}
    pt::PT
end

# Float64 copy of a (Dual-valued) CR-triplet / summary / any nested NamedTuple, Tuple or array of numbers.
@inline _strip_dual(x::ForwardDiff.Dual) = value(x)
@inline _strip_dual(x::Number) = x
_strip_dual(x::AbstractArray{<:Number}) = Float64[_strip_dual(z) for z in x]
@inline function _strip_dual(cr::CRTripletSummary)
    cr isa CRTripletSummary{Float64} && return cr
    buf = Vector{Float64}(undef, CR_TRIPLET_SUM_LEN)
    @inbounds for i in 1:CR_TRIPLET_SUM_LEN
        buf[i] = Float64(value(cr.buf[i]))
    end
    return CRTripletSummary{Float64}(cr.ng, buf, cr.line_slope)
end
function _strip_dual(a::CRAtomResult)
    return CRAtomResult{Float64}(
        Float64[value(z) for z in a.n_lev], Float64(value(a.n_tail)),
        Float64(value(a.S_CR)), Float64(value(a.α_CR_ne)),
        Float64(value(a.S_eff)), Float64(value(a.α_eff_ne)),
        Float64(value(a.net_ion)), Float64(value(a.Γ_1)),
        Float64(value(a.α_tot)), Float64(value(a.α_B)),
        Float64[value(z) for z in a.Λ_bb_g], Float64(value(a.Λ_bb_tot)), Float64(value(a.Λ_rec)),
        Float64[value(z) for z in a.α_bf_net_g], Float64[value(z) for z in a.α_E_sp_g],
        Float64(value(a.E_exc)), Float64(value(a.P_ub)),
        Float64(value(a.S1)), Float64(value(a.Sp)),
    )
end
_strip_dual(cr::CRTripletResult) = CRTripletResult{Float64}(_strip_dual(cr.H), _strip_dual(cr.He1), _strip_dual(cr.He2), cr.models)
_strip_dual(x::Union{NamedTuple,Tuple}) = map(_strip_dual, x)
_strip_dual(x) = x

lresp_aux(fl::_LRespLocal) = fl.cr[]

# Float64 constant lifted to the Dual type `T` with all-zero partials (same nesting as `_strip_dual`).
@inline _lift_const(::Type{T}, x::AbstractFloat) where {T} = convert(T, x)
@inline _lift_const(::Type{T}, x::Number) where {T} = x
_lift_const(::Type{T}, x::AbstractArray{<:AbstractFloat}) where {T} = T[convert(T, z) for z in x]
@inline function _lift_const(::Type{T}, cr::CRTripletSummary{Float64}) where {T}
    T === Float64 && return cr
    buf = _alloc_cr_sum_buf(T)
    @inbounds for i in 1:CR_TRIPLET_SUM_LEN
        buf[i] = convert(T, cr.buf[i])
    end
    return CRTripletSummary{T}(cr.ng, buf, cr.line_slope)
end
function _lift_const(::Type{T}, a::CRAtomResult{Float64}) where {T}
    return CRAtomResult{T}(
        T[convert(T, z) for z in a.n_lev], convert(T, a.n_tail),
        convert(T, a.S_CR), convert(T, a.α_CR_ne),
        convert(T, a.S_eff), convert(T, a.α_eff_ne),
        convert(T, a.net_ion), convert(T, a.Γ_1),
        convert(T, a.α_tot), convert(T, a.α_B),
        T[convert(T, z) for z in a.Λ_bb_g], convert(T, a.Λ_bb_tot), convert(T, a.Λ_rec),
        T[convert(T, z) for z in a.α_bf_net_g], T[convert(T, z) for z in a.α_E_sp_g],
        convert(T, a.E_exc), convert(T, a.P_ub),
        convert(T, a.S1), convert(T, a.Sp),
    )
end
_lift_const(::Type{T}, cr::CRTripletResult{Float64}) where {T} =
    CRTripletResult{T}(_lift_const(T, cr.H), _lift_const(T, cr.He1), _lift_const(T, cr.He2), cr.models)
_lift_const(::Type{T}, x::Union{NamedTuple,Tuple}) where {T} = map(z -> _lift_const(T, z), x)
_lift_const(::Type{T}, x) where {T} = x

@inline _no_partials(x::ForwardDiff.Dual) = iszero(ForwardDiff.partials(x))
@inline _no_partials(::Real) = true
@inline _const_in(x::Real) = _no_partials(x)
@inline _const_in(::Nothing) = true
@inline _const_in(x::AbstractVector) = all(_no_partials, x)
@inline _key_push!(key::Vector{Float64}, x::Real) = push!(key, Float64(pval(x)))
@inline _key_push!(key::Vector{Float64}, ::Nothing) = key
@inline function _key_push!(key::Vector{Float64}, x::AbstractVector)
    for z in x
        push!(key, Float64(pval(z)))
    end
    return key
end

const _SLOT_KEY_BUF = [sizehint!(Float64[], 64) for _ in 1:TITAN_MAX_SLOTS]
const _SLOT_EX_BUF    = [sizehint!(Float64[], 32) for _ in 1:TITAN_MAX_SLOTS]
const _SLOT_EXKEY_BUF = [sizehint!(Float64[], 32) for _ in 1:TITAN_MAX_SLOTS]
@inline function _get_key_buf()
    s = titan_slot()
    buf = s > 0 ? (@inbounds _SLOT_KEY_BUF[s]) :
          get!(() -> sizehint!(Float64[], 64), task_local_storage(), :titan_key_buf)::Vector{Float64}
    empty!(buf)
    return buf
end
@inline function _get_ex_buf()
    s = titan_slot()
    buf = s > 0 ? (@inbounds _SLOT_EX_BUF[s]) :
          get!(() -> sizehint!(Float64[], 32), task_local_storage(), :titan_ex_buf)::Vector{Float64}
    empty!(buf)
    return buf
end
@inline function _get_exkey_buf()
    s = titan_slot()
    buf = s > 0 ? (@inbounds _SLOT_EXKEY_BUF[s]) :
          get!(() -> sizehint!(Float64[], 32), task_local_storage(), :titan_exkey_buf)::Vector{Float64}
    empty!(buf)
    return buf
end

const _SLOT_INS_BUF = [Dict{DataType,Any}() for _ in 1:TITAN_MAX_SLOTS]
@inline function _get_ins_buf(::Type{T}, n_in::Int) where {T}
    s = titan_slot()
    d = s > 0 ? (@inbounds _SLOT_INS_BUF[s]) :
        get!(() -> Dict{DataType,Any}(), task_local_storage(), :titan_ins_buf)::Dict{DataType,Any}
    v = get(d, T, nothing)
    if v === nothing
        iv = Vector{T}(undef, n_in)
        d[T] = iv
        return iv
    end
    iv = v::Vector{T}
    length(iv) != n_in && resize!(iv, n_in)
    return iv
end

function (fl::_LRespLocal)(z::AbstractVector{S}) where {S}
    ρz = z[1]; Tz = z[2]
    fm = fl.flip_mask
    xHp, xH2, xHep, xHepp, xDp, xHD = _lr_species(z, fl.ns, fl.inc_D, fm)
    x_vec = _SVec6{S}((xHp, xH2, xHep, xHepp, xDp, xHD), fl.ns)
    Ez_all = view(z, (3 + fl.ns):(2 + fl.ns + fl.ng_eff))
    Ez_cr  = fl.lrad ? Ez_all : view(z, 1:0)
    N_H2_z     = z[fl.n_in - 4]
    N_out_Hz   = z[fl.n_in - 3]
    N_out_He1z = z[fl.n_in - 2]
    N_out_He2z = z[fl.n_in - 1]
    dr_z       = z[fl.n_in]
    sp_z = species_densities(ρz, fl.X, fl.Y, xHp, xH2, xHep, xHepp;
                             xDp = xDp, xHD = xHD, include_D = fl.inc_D, d_over_h = fl.d_over_h, straight_through = true)
    N_col_Hz   = N_out_Hz   + sp_z.nH   * dr_z
    N_col_He1z = N_out_He1z + sp_z.nHe  * dr_z
    N_col_He2z = N_out_He2z + sp_z.nHep * dr_z
    y_arg = fl.has_ynuc ? fl.Y_nuc : nothing
    mcomp = _coupled_metal_comp(ρz, fl.cfg, y_arg)
    hi_z = mcomp !== nothing ?
        metal_ions_fixed_hhe(ρz, Tz, sp_z.nH2, sp_z.nH, sp_z.nHp, sp_z.nHe, sp_z.nHep, sp_z.nHepp, sp_z.ne, mcomp;
                             par = eos_parameters(fl.cfg.microphysics), mode = fl.cfg.microphysics.metal_eos_mode) :
        empty_heavy_ions(S)
    # Exact SAME _eval_eos_cr call (including CR excited-state energy, excluded-volume pressure & cumulative Lyman columns!)
    b_z = Vector{S}(undef, fl.ng_eff)
    planck_group_fracs!(b_z, Tz, fl.ng_eff, fl.edges)
    pt_rhs = fl.lrad ? fl.pt : nothing
    out = Vector{S}(undef, fl.inc_D ? 8 : 6)
    if S <: ForwardDiff.Dual && ForwardDiff.valtype(S) <: ForwardDiff.Dual
        p_z, u_z, _, crt = _eval_eos_cr_thermo(ρz, Tz, fl.cfg; Y_nuc = y_arg, x_chem = x_vec, E_g = Ez_cr, dr = dr_z,
                                               N_col_H = N_col_Hz, N_col_He1 = N_col_He1z, N_col_He2 = N_col_He2z,
                                               straight_through = true)
        rhs = primordial_rhs(ρz, Tz, xHp, xH2, xHep, xHepp, Ez_cr, b_z, pt_rhs;
                             X = fl.X, Y = fl.Y, d_over_h = fl.d_over_h, hi = hi_z, par = eos_parameters(fl.cfg.microphysics),
                             xDp, xHD, include_D = fl.inc_D,
                             N_H2_col = N_H2_z, dr = dr_z,
                             N_col_H = N_col_Hz, N_col_He1 = N_col_He1z, N_col_He2 = N_col_He2z,
                             cr_trip = crt, straight_through = true)
        @inbounds begin
            out[1] = p_z; out[2] = u_z
            out[3] = (fm & 1) != 0 ? rhs.dx_H  : rhs.dx_Hp
            out[4] = rhs.dx_H2
            out[5] = rhs.dx_Hep
            out[6] = (fm & 2) != 0 ? rhs.dx_He : rhs.dx_Hepp
            if fl.inc_D
                out[7] = (fm & 4) != 0 ? rhs.dx_D : rhs.dx_Dp
                out[8] = rhs.dx_HD
            end
        end
        return out
    end
    p_z, u_z, _, cr_out = _eval_eos_cr(ρz, Tz, fl.cfg; Y_nuc = y_arg, x_chem = x_vec, E_g = Ez_cr, dr = dr_z,
                                       N_col_H = N_col_Hz, N_col_He1 = N_col_He1z, N_col_He2 = N_col_He2z,
                                       straight_through = true)
    rhs = primordial_rhs(ρz, Tz, xHp, xH2, xHep, xHepp, Ez_cr, b_z, pt_rhs;
                         X = fl.X, Y = fl.Y, d_over_h = fl.d_over_h, hi = hi_z, par = eos_parameters(fl.cfg.microphysics),
                         xDp, xHD, include_D = fl.inc_D,
                         N_H2_col = N_H2_z, dr = dr_z,
                         N_col_H = N_col_Hz, N_col_He1 = N_col_He1z, N_col_He2 = N_col_He2z,
                         cr_trip = cr_out, straight_through = true)
    fl.cr[] = cr_out === nothing ? nothing : _strip_dual(cr_out)
    @inbounds begin
        out[1] = p_z
        out[2] = u_z
        out[3] = (fm & 1) != 0 ? rhs.dx_H  : rhs.dx_Hp
        out[4] = rhs.dx_H2
        out[5] = rhs.dx_Hep
        out[6] = (fm & 2) != 0 ? rhs.dx_He : rhs.dx_Hepp
        if fl.inc_D
            out[7] = (fm & 4) != 0 ? rhs.dx_D : rhs.dx_Dp
            out[8] = rhs.dx_HD
        end
    end
    return out
end

function (fl::_LRespLocalDynY)(z::AbstractVector{S}) where {S}
    ρz = z[1]; Tz = z[2]
    fm = fl.flip_mask
    xHp, xH2, xHep, xHepp, xDp, xHD = _lr_species(z, fl.ns, fl.inc_D, fm)
    x_vec = _SVec6{S}((xHp, xH2, xHep, xHepp, xDp, xHD), fl.ns)
    Ez_all = view(z, (3 + fl.ns):(2 + fl.ns + fl.ng_eff))
    Ez_cr  = fl.lrad ? Ez_all : view(z, 1:0)
    N_H2_z     = z[fl.n_base - 4]
    N_out_Hz   = z[fl.n_base - 3]
    N_out_He1z = z[fl.n_base - 2]
    N_out_He2z = z[fl.n_base - 1]
    dr_z       = z[fl.n_base]
    Yz         = view(z, (fl.n_base + 1):(fl.n_base + NNUC_NS))
    Xz, Yhez, dohz, _ = _chem_comp_from_nuc(S, ρz, fl.cfg, Yz)
    sp_z = species_densities(ρz, Xz, Yhez, xHp, xH2, xHep, xHepp;
                             xDp = xDp, xHD = xHD, include_D = fl.inc_D, d_over_h = dohz, straight_through = true)
    N_col_Hz   = N_out_Hz   + sp_z.nH   * dr_z
    N_col_He1z = N_out_He1z + sp_z.nHe  * dr_z
    N_col_He2z = N_out_He2z + sp_z.nHep * dr_z
    mcomp = _coupled_metal_comp(ρz, fl.cfg, Yz)
    hi_z = mcomp !== nothing ?
        metal_ions_fixed_hhe(ρz, Tz, sp_z.nH2, sp_z.nH, sp_z.nHp, sp_z.nHe, sp_z.nHep, sp_z.nHepp, sp_z.ne, mcomp;
                             par = eos_parameters(fl.cfg.microphysics), mode = fl.cfg.microphysics.metal_eos_mode) :
        empty_heavy_ions(S)
    b_z = Vector{S}(undef, fl.ng_eff)
    planck_group_fracs!(b_z, Tz, fl.ng_eff, fl.edges)
    pt_rhs = fl.lrad ? fl.pt : nothing
    out = Vector{S}(undef, fl.inc_D ? 8 : 6)
    if S <: ForwardDiff.Dual && ForwardDiff.valtype(S) <: ForwardDiff.Dual
        p_z, u_z, _, crt = _eval_eos_cr_thermo(ρz, Tz, fl.cfg; Y_nuc = Yz, x_chem = x_vec, E_g = Ez_cr, dr = dr_z,
                                               N_col_H = N_col_Hz, N_col_He1 = N_col_He1z, N_col_He2 = N_col_He2z,
                                               straight_through = true)
        rhs = primordial_rhs(ρz, Tz, xHp, xH2, xHep, xHepp, Ez_cr, b_z, pt_rhs;
                             X = Xz, Y = Yhez, d_over_h = dohz, hi = hi_z, par = eos_parameters(fl.cfg.microphysics),
                             xDp, xHD, include_D = fl.inc_D,
                             N_H2_col = N_H2_z, dr = dr_z,
                             N_col_H = N_col_Hz, N_col_He1 = N_col_He1z, N_col_He2 = N_col_He2z,
                             cr_trip = crt, straight_through = true)
    else
        p_z, u_z, _, cr_out = _eval_eos_cr(ρz, Tz, fl.cfg; Y_nuc = Yz, x_chem = x_vec, E_g = Ez_cr, dr = dr_z,
                                           N_col_H = N_col_Hz, N_col_He1 = N_col_He1z, N_col_He2 = N_col_He2z,
                                           straight_through = true)
        rhs = primordial_rhs(ρz, Tz, xHp, xH2, xHep, xHepp, Ez_cr, b_z, pt_rhs;
                             X = Xz, Y = Yhez, d_over_h = dohz, hi = hi_z, par = eos_parameters(fl.cfg.microphysics),
                             xDp, xHD, include_D = fl.inc_D,
                             N_H2_col = N_H2_z, dr = dr_z,
                             N_col_H = N_col_Hz, N_col_He1 = N_col_He1z, N_col_He2 = N_col_He2z,
                             cr_trip = cr_out, straight_through = true)
    end
    @inbounds begin
        out[1] = p_z; out[2] = u_z
        out[3] = (fm & 1) != 0 ? rhs.dx_H  : rhs.dx_Hp
        out[4] = rhs.dx_H2
        out[5] = rhs.dx_Hep
        out[6] = (fm & 2) != 0 ? rhs.dx_He : rhs.dx_Hepp
        if fl.inc_D
            out[7] = (fm & 4) != 0 ? rhs.dx_D : rhs.dx_Dp
            out[8] = rhs.dx_HD
        end
    end
    return out
end

const _EMPTY_F64_VEC = Float64[]
const _HESS_INPUTS_FROZEN = [Int[1:(n - 5); n] for n in 6:32]
const _HESS_INPUTS_ALL    = [collect(1:n) for n in 6:32]
@inline _get_hess_inputs(n_in::Int, freeze_nonlocal::Bool) =
    (6 <= n_in <= 32) ? (freeze_nonlocal ? @inbounds(_HESS_INPUTS_FROZEN[n_in - 5]) : @inbounds(_HESS_INPUTS_ALL[n_in - 5])) :
                        (freeze_nonlocal ? [1:(n_in - 5); n_in] : collect(1:n_in))

"""
Local input tuple `[ρ, T, x_1..x_ns, E_1..E_ng_eff, N_H2_col, N_out_H, N_out_He1, N_out_He2, dr]` of the
zone's linear-response map, the map itself (`_LRespLocal`) and its frozen extra inputs (Float64 `Y_nuc`,
part of the memoization key).
"""
function _lresp_setup(rho::T, Tgas::T, x_col::AbstractVector{T}, E_col::AbstractVector{T},
                      N_H2_k::T, N_out_H_k::T, N_out_He1_k::T, N_out_He2_k::T,
                      dr_k::T, cfg::TitanConfig, ng::Int, ns::Int, lrad::Bool,
                      Y_nuc::Union{Nothing,AbstractVector}) where {T<:Real}
    inc_D = cfg.microphysics.include_deuterium && ns >= 6
    fm = _lresp_flip_mask(x_col, ns, inc_D)
    ng_eff = max(ng, 1)
    edges  = cfg.radiation.edges_ev
    pt     = get_photo_table(ng_eff, edges)
    n_in = 2 + ns + ng_eff + 5
    zT   = zero(T)
    ins  = _get_ins_buf(T, n_in)
    @inbounds begin
        ins[1] = rho
        ins[2] = Tgas
        for s in 1:ns
            ins[2 + s] = x_col[s]
        end
        _lr_flip!(ins, fm)
        for g in 1:ng_eff
            ins[2 + ns + g] = lrad ? E_col[g] : zT
        end
        ins[n_in - 4] = N_H2_k
        ins[n_in - 3] = N_out_H_k
        ins[n_in - 2] = N_out_He1_k
        ins[n_in - 1] = N_out_He2_k
        ins[n_in]     = dr_k
    end
    Yfro = if Y_nuc === nothing || isempty(Y_nuc)
        nothing
    elseif Y_nuc isa Vector{Float64}
        Y_nuc
    else
        eb = _get_ex_buf()
        resize!(eb, length(Y_nuc))
        @inbounds for i in eachindex(Y_nuc)
            eb[i] = Float64(pval(Y_nuc[i]))
        end
        eb
    end
    ex_key = if fm == 0
        Yfro === nothing ? _EMPTY_F64_VEC : Yfro
    else
        ek = _get_exkey_buf()
        if Yfro !== nothing
            append!(ek, Yfro)
        end
        push!(ek, -Float64(fm))
        ek
    end
    X, Y, d_over_h, _ = _chem_comp_from_nuc(Float64, Float64(pval(rho)), cfg, Yfro)
    has_yfro = Yfro !== nothing
    yfro_vec = has_yfro ? (Yfro::Vector{Float64}) : _EMPTY_F64_VEC
    f_local = _LRespLocal(cfg, X, Y, d_over_h, inc_D, lrad, ng_eff, ns, n_in, fm, edges, pt,
                          has_yfro, yfro_vec, Ref{_AnyCRTripF64}(nothing))
    return f_local, ins, ex_key
end

"""
Non-LTE coupled species linear-response zone thermodynamics `(Γ₁(ω), δ(ω), c_P(ω), P_tot, c_s)`
for `:primordial_coupled` mode via the exact nested-AD Dual lift of the Float64 response (`LinearResponse.lresp_eval_lifted`),
calling the EXACT SAME `_eval_eos_cr` (with unified CR atom) as the value path. `entry` is the zone's
exact memo of the Float64 base pass (value, response Jacobian, CR triplet, response Hessian).
"""
@noinline function _zone_conv_thermo_lresp_core(rho::T, Tgas::T, x_col::AbstractVector{T}, E_col::AbstractVector{T},
                                      N_H2_k::T, N_out_H_k::T, N_out_He1_k::T, N_out_He2_k::T,
                                      r_lo::T, r_hi::T, m_c::T, w_c::T,
                                      cfg::TitanConfig, ng::Int, ns::Int, sph::Bool, lrad::Bool,
                                      ext_halo::Union{Nothing,ExternalHalo};
                                      Y_nuc::Union{Nothing,AbstractVector} = nothing,
                                      entry::Union{Nothing,LRespEntry} = nothing,
                                      freeze_nonlocal::Bool = false,
                                      lresp_mode::Int = 0,
                                      rad_wt::T = (lrad ? one(T) : zero(T)),
                                      pe_pre::Union{Nothing,Tuple{T,T}} = nothing) where {T<:Real}
    dr_k   = r_hi - r_lo
    f_local, ins, ex = _lresp_setup(rho, Tgas, x_col, E_col, N_H2_k, N_out_H_k, N_out_He1_k, N_out_He2_k,
                                    dr_k, cfg, ng, ns, lrad, Y_nuc)
    # Inputs n_in-4:n_in-1 are the column densities (N_H2, N_out_{H,He1,He2}); with `freeze_nonlocal` they are Float64 constants
    # of the Newton unknowns (see `_accum_h2_col!`, `accum_lyman_cols!`), so the response Hessian has no column for them.
    n_in   = length(ins)
    d_lr = if T <: ForwardDiff.Dual && Y_nuc !== nothing && length(Y_nuc) == NNUC_NS && (_ynuc_eos_lane_mask(Y_nuc, cfg) != UInt64(0))
        m_resp = 2 + ns
        v_base = Float64[pval(ins[l]) for l in 1:n_in]
        y_val, J_resp, _ = lresp_base!(entry, f_local, v_base, m_resp, ex, cfg)
        p_raw, u_raw = if pe_pre !== nothing && lresp_mode == 1
            pe_pre
        else
            X_T, Y_T, doh_T, _ = _chem_comp_from_nuc(T, rho, cfg, Y_nuc)
            xDp_k = f_local.inc_D ? x_col[5] : zero(T)
            xHD_k = f_local.inc_D ? x_col[6] : zero(T)
            sp_T = species_densities(rho, X_T, Y_T, x_col[1], x_col[2], x_col[3], x_col[4];
                                     xDp = xDp_k, xHD = xHD_k, include_D = f_local.inc_D, d_over_h = doh_T, straight_through = true)
            NcH_T   = N_out_H_k   + sp_T.nH   * dr_k
            NcHe1_T = N_out_He1_k + sp_T.nHe  * dr_k
            NcHe2_T = N_out_He2_k + sp_T.nHep * dr_k
            pr, ur, _, _ = _eval_eos_cr(rho, Tgas, cfg; Y_nuc = Y_nuc, x_chem = x_col,
                                        E_g = lrad ? E_col : T[], dr = dr_k,
                                        N_col_H = NcH_T, N_col_He1 = NcHe1_T, N_col_He2 = NcHe2_T,
                                        straight_through = true, need_opac = false)
            (pr, ur)
        end
        p_D = T(y_val[1], ForwardDiff.partials(p_raw))
        u_D = T(y_val[2], ForwardDiff.partials(u_raw))
        zero_p = zero(ForwardDiff.partials(rho))
        if lresp_mode == 1
            dp_D1 = T[T(J_resp[1, j], zero_p) for j in 1:m_resp]
            du_D1 = T[T(J_resp[2, j], zero_p) for j in 1:m_resp]
            dS_D1 = Matrix{T}(undef, ns, m_resp)
            @inbounds for a in 1:ns, j in 1:m_resp
                dS_D1[a, j] = T(J_resp[2 + a, j], zero_p)
            end
            (; ρ = rho, T = Tgas, p = p_D, u = u_D, dp = dp_D1, du = du_D1, dS = dS_D1)
        else
            C_p = ForwardDiff.npartials(T)
            n_ext = n_in + NNUC_NS
            ins_ext = Vector{T}(undef, n_ext)
            @inbounds for l in 1:n_in; ins_ext[l] = ins[l]; end
            @inbounds for i in 1:NNUC_NS
                yi = Y_nuc[i]
                ins_ext[n_in + i] = (_inactive_metal(i, yi)) ?
                                    convert(T, pval(yi)) : convert(T, yi)
            end
            act = Int[]
            @inbounds for c in 1:C_p
                for l in 1:n_ext
                    if ForwardDiff.partials(ins_ext[l])[c] != 0.0
                        push!(act, c); break
                    end
                end
            end
            dJ_full = zeros(Float64, m_resp, m_resp, C_p)
            f_dyn = _LRespLocalDynY(cfg, f_local.inc_D, lrad, f_local.ng_eff, ns, n_in, f_local.flip_mask, f_local.edges, f_local.pt)
            if !isempty(act) && entry !== nothing && lresp_lookup(entry, v_base, ex, cfg) !== nothing
                if entry.Hdyn === nothing || size(entry.Hdyn, 3) != n_ext
                    if lresp_mode == 2 && entry.nlift < 12
                        _direct_lift!(dJ_full, f_dyn, ins_ext, act)
                        entry.nlift += 1
                    else
                        entry.Hdyn = zeros(Float64, m_resp, m_resp, n_ext)
                        entry.Hdyn_mask = fill(false, n_ext)
                    end
                end
                if entry.Hdyn !== nothing && size(entry.Hdyn, 3) == n_ext
                    Hdyn = entry.Hdyn::Array{Float64,3}
                    Hm_d = entry.Hdyn_mask
                    miss_cols = Int[]
                    @inbounds for l in 1:n_ext
                        Hm_d[l] && continue
                        pl = ForwardDiff.partials(ins_ext[l])
                        for c in act
                            if pl[c] != 0.0
                                push!(miss_cols, l)
                                break
                            end
                        end
                    end
                    if lresp_mode == 2 && length(miss_cols) >= 2 && entry.nlift < min(length(miss_cols), 12)
                        _direct_lift!(dJ_full, f_dyn, ins_ext, act)
                        entry.nlift += 1
                    else
                        if !isempty(miss_cols)
                            v_ext = Float64[pval(ins_ext[l]) for l in 1:n_ext]
                            nm_c  = length(miss_cols)
                            Dir_m = zeros(Float64, n_ext, nm_c)
                            @inbounds for (idx_m, l) in enumerate(miss_cols)
                                Dir_m[l, idx_m] = 1.0
                            end
                            dJ_m  = lresp_dJ(f_dyn, v_ext, m_resp, Dir_m; ny = m_resp)
                            @inbounds for (idx_m, l) in enumerate(miss_cols)
                                for j in 1:m_resp, i in 1:m_resp
                                    Hdyn[i, j, l] = dJ_m[i, j, idx_m]
                                end
                                Hm_d[l] = true
                            end
                        end
                        @inbounds for c in act
                            for l in 1:n_ext
                                dl = ForwardDiff.partials(ins_ext[l])[c]
                                dl == 0.0 && continue
                                for j in 1:m_resp, i in 1:m_resp
                                    dJ_full[i, j, c] += Hdyn[i, j, l] * dl
                                end
                            end
                        end
                        all(isfinite,dJ_full) || _direct_lift!(dJ_full,f_dyn,ins_ext,act)
                        entry.nlift += 1
                    end
                end
            elseif !isempty(act)
                _direct_lift!(dJ_full,f_dyn,ins_ext,act)
            end
            lift_d(i, j) = T(J_resp[i, j], ForwardDiff.Partials(ntuple(c -> @inbounds(dJ_full[i, j, c]), Val(C_p))))
            dp_D2 = T[lift_d(1, j) for j in 1:m_resp]
            du_D2 = T[lift_d(2, j) for j in 1:m_resp]
            dS_D2 = Matrix{T}(undef, ns, m_resp)
            @inbounds for a in 1:ns, j in 1:m_resp
                dS_D2[a, j] = lift_d(2 + a, j)
            end
            (; ρ = rho, T = Tgas, p = p_D, u = u_D, dp = dp_D2, du = du_D2, dS = dS_D2)
        end
    else
        hess_inputs = _get_hess_inputs(n_in, freeze_nonlocal)
        lresp_eval_lifted(f_local, ins, ns; entry, ex, owner = cfg, hess_inputs,
                          first_order_only = (lresp_mode == 1),
                          directional_only = (lresp_mode == 2))
    end
    th_fr  = lresp_frozen(d_lr; include_rad = lrad, rad_wt)
    P_tot  = th_fr.P
    cs_fr  = _sqrt_nn(th_fr.gam1 * P_tot / rho)

    # Local convective parcel frequency ω = w_eff / (α_mlt H_P)
    rc_k   = 0.5 * (r_lo + r_hi)
    m_gk   = ext_halo === nothing ? m_c : (m_c + halo_mass(ext_halo, rc_k))
    g_k    = grav_accel(rc_k, m_gk, rho, P_tot, d_lr.u, cfg.hydro.gravity, sph)
    HP_k   = if pval(g_k) > 0.0
        hp_raw = P_tot / (rho * g_k)
        sph ? (hp_raw * rc_k / (hp_raw + rc_k)) : hp_raw
    else
        dr_k
    end
    ell_k  = cfg.convection.alpha_mlt * HP_k
    w_eff  = cfg.convection.fb_eps > 0.0 ?
        sqrt(w_c * w_c + (cfg.convection.fb_eps * cs_fr)^2) :
        (pval(w_c) >= 0.0 ? w_c : -w_c)
    ω_k    = w_eff / ell_k

    th = lresp(d_lr, ω_k; include_rad = lrad, rad_wt)
    # Smooth C∞ thermodynamic-stability floors on parcel adiabatic index Γ₁ > 0.8 and expansion index δ > 1e-4:
    # < 5e-9 perturbation for Γ₁ ≥ 4/3 and < 2.5e-13 for δ ≥ 0.5, preventing non-causal Γ₁ ≤ 0 / δ ≤ 0 poles on
    # transient out-of-equilibrium non-LTE shock/ionization trial iterates.
    dg1 = th.gam1 - 0.8
    gam1_pos = 0.8 + 0.5 * (dg1 + sqrt(dg1 * dg1 + 1.0e-8))
    ddl = th.del - 1.0e-4
    del_pos = 1.0e-4 + 0.5 * (ddl + sqrt(ddl * ddl + 1.0e-12))
    cs = _sqrt_nn(gam1_pos * th.P / rho)
    return (gam1_pos, del_pos, th.cp, th.P, cs)
end

@noinline function _zone_conv_thermo_lresp_sub(::Type{T}, ::Val{K}, mask::UInt64,
                                     rho::T, Tgas::T, x_col::AbstractVector{T}, E_col::AbstractVector{T},
                                     N_H2_k::T, N_out_H_k::T, N_out_He1_k::T, N_out_He2_k::T,
                                     r_lo::T, r_hi::T, m_c::T, w_c::T, rad_wt::T,
                                     cfg::TitanConfig, ng::Int, ns::Int, sph::Bool, lrad::Bool,
                                     ext_halo::Union{Nothing,ExternalHalo},
                                     Y_nuc, entry, freeze_nonlocal::Bool,
                                     lresp_mode::Int = 0,
                                     pe_pre::Union{Nothing,Tuple{T,T}} = nothing) where {Tag,C,T<:ForwardDiff.Dual{Tag,Float64,C},K}
    Dsub = ForwardDiff.Dual{_MicroTag,Float64,K}
    lanes, inv_map = _build_lane_maps(mask, Val(C), Val(K))
    x_s = Dsub[_proj_dual(Dsub, z, lanes) for z in x_col]
    E_s = lrad ? Dsub[_proj_dual(Dsub, z, lanes) for z in E_col] : Vector{Dsub}(undef, 0)
    Y_s = (Y_nuc === nothing || isempty(Y_nuc)) ? nothing : _proj_any(Dsub, Y_nuc, lanes)
    pe_s = pe_pre === nothing ? nothing : (_proj_dual(Dsub, pe_pre[1], lanes), _proj_dual(Dsub, pe_pre[2], lanes))
    g1s, dls, cps, Ps, css = _zone_conv_thermo_lresp_core(
        _proj_dual(Dsub, rho, lanes), _proj_dual(Dsub, Tgas, lanes), x_s, E_s,
        _proj_dual(Dsub, N_H2_k, lanes), _proj_dual(Dsub, N_out_H_k, lanes),
        _proj_dual(Dsub, N_out_He1_k, lanes), _proj_dual(Dsub, N_out_He2_k, lanes),
        _proj_dual(Dsub, r_lo, lanes), _proj_dual(Dsub, r_hi, lanes),
        _proj_dual(Dsub, m_c, lanes), _proj_dual(Dsub, w_c, lanes),
        cfg, ng, ns, sph, lrad, ext_halo; Y_nuc = Y_s, entry, freeze_nonlocal, lresp_mode,
        rad_wt = _proj_dual(Dsub, rad_wt, lanes), pe_pre = pe_s
    )
    return (_scat_dual(T, g1s, inv_map), _scat_dual(T, dls, inv_map), _scat_dual(T, cps, inv_map),
            _scat_dual(T, Ps, inv_map), _scat_dual(T, css, inv_map))
end

function _zone_conv_thermo_lresp(rho::T, Tgas::T, x_col::AbstractVector{T}, E_col::AbstractVector{T},
                                 N_H2_k::T, N_out_H_k::T, N_out_He1_k::T, N_out_He2_k::T,
                                 r_lo::T, r_hi::T, m_c::T, w_c::T,
                                 cfg::TitanConfig, ng::Int, ns::Int, sph::Bool, lrad::Bool,
                                 ext_halo::Union{Nothing,ExternalHalo};
                                 Y_nuc::Union{Nothing,AbstractVector} = nothing,
                                 entry::Union{Nothing,LRespEntry} = nothing,
                                 freeze_nonlocal::Bool = false,
                                 lresp_mode::Int = 0,
                                 rad_wt::T = (lrad ? one(T) : zero(T)),
                                 pe_pre::Union{Nothing,Tuple{T,T}} = nothing) where {T<:Real}
    if !(T <: ForwardDiff.Dual) || !(ForwardDiff.valtype(T) === Float64) || ForwardDiff.npartials(T) > 64
        return _zone_conv_thermo_lresp_core(rho, Tgas, x_col, E_col, N_H2_k, N_out_H_k, N_out_He1_k, N_out_He2_k,
                                            r_lo, r_hi, m_c, w_c, cfg, ng, ns, sph, lrad, ext_halo;
                                            Y_nuc, entry, freeze_nonlocal, lresp_mode, rad_wt, pe_pre)
    end
    mask = _lane_mask(rho) | _lane_mask(Tgas) | _lane_mask(x_col) |
           (lrad ? (_lane_mask(E_col) | _lane_mask(rad_wt)) : UInt64(0)) |
           _lane_mask(N_H2_k) | _lane_mask(N_out_H_k) | _lane_mask(N_out_He1_k) | _lane_mask(N_out_He2_k) |
           _lane_mask(r_lo) | _lane_mask(r_hi) | _lane_mask(m_c) | _lane_mask(w_c) |
           _ynuc_eos_lane_mask(Y_nuc, cfg)
    n_act = count_ones(mask)
    if n_act == 0
        ckey = _get_key_buf()
        _key_push!(ckey, rho); _key_push!(ckey, Tgas); _key_push!(ckey, N_H2_k)
        _key_push!(ckey, N_out_H_k); _key_push!(ckey, N_out_He1_k); _key_push!(ckey, N_out_He2_k)
        _key_push!(ckey, r_lo); _key_push!(ckey, r_hi); _key_push!(ckey, m_c); _key_push!(ckey, w_c)
        _key_push!(ckey, x_col)
        if lrad
            _key_push!(ckey, E_col)
            _key_push!(ckey, rad_wt)
        end
        _key_push!(ckey, Y_nuc)
        if entry !== nothing && entry.conv_owner === cfg && entry.conv_key == ckey
            g1f, dlf, cpf, Pf, csf = entry.conv_val
        else
            ckey_saved = entry === nothing ? ckey : copy(ckey)
            xf = Float64[pval(z) for z in x_col]
            Ef = lrad ? Float64[pval(z) for z in E_col] : Float64[]
            Yf = (Y_nuc === nothing || isempty(Y_nuc)) ? nothing : Float64[pval(z) for z in Y_nuc]
            g1f, dlf, cpf, Pf, csf = _zone_conv_thermo_lresp_core(
                Float64(pval(rho)), Float64(pval(Tgas)), xf, Ef,
                Float64(pval(N_H2_k)), Float64(pval(N_out_H_k)), Float64(pval(N_out_He1_k)), Float64(pval(N_out_He2_k)),
                Float64(pval(r_lo)), Float64(pval(r_hi)), Float64(pval(m_c)), Float64(pval(w_c)),
                cfg, ng, ns, sph, lrad, ext_halo; Y_nuc = Yf, entry, rad_wt = Float64(pval(rad_wt))
            )
            if entry !== nothing && isfinite(g1f) && isfinite(dlf) && isfinite(cpf) && isfinite(Pf) && isfinite(csf)
                entry.conv_key = ckey_saved; entry.conv_owner = cfg; entry.conv_val = (g1f, dlf, cpf, Pf, csf)
            end
        end
        if isfinite(g1f) && isfinite(dlf) && isfinite(cpf) && isfinite(Pf) && isfinite(csf)
            return (convert(T, g1f), convert(T, dlf), convert(T, cpf), convert(T, Pf), convert(T, csf))
        end
        nd = _nan_dual(T)
        return (nd, nd, nd, nd, nd)
    elseif ForwardDiff.npartials(T) == 1 || n_act == 1
        if T === _NKJvDual
            return _zone_conv_thermo_lresp_core(rho, Tgas, x_col, E_col,
                                                N_H2_k, N_out_H_k, N_out_He1_k, N_out_He2_k,
                                                r_lo, r_hi, m_c, w_c, cfg, ng, ns, sph, lrad, ext_halo;
                                                Y_nuc, entry, freeze_nonlocal, lresp_mode, rad_wt, pe_pre)
        end
        return _zone_conv_thermo_lresp_sub(T, Val(1), mask, rho, Tgas, x_col, E_col,
                                           N_H2_k, N_out_H_k, N_out_He1_k, N_out_He2_k,
                                           r_lo, r_hi, m_c, w_c, rad_wt, cfg, ng, ns, sph, lrad, ext_halo, Y_nuc, entry, freeze_nonlocal, lresp_mode, pe_pre)
    elseif n_act <= 8
        return _zone_conv_thermo_lresp_sub(T, Val(8), mask, rho, Tgas, x_col, E_col,
                                           N_H2_k, N_out_H_k, N_out_He1_k, N_out_He2_k,
                                           r_lo, r_hi, m_c, w_c, rad_wt, cfg, ng, ns, sph, lrad, ext_halo, Y_nuc, entry, freeze_nonlocal, lresp_mode, pe_pre)
    elseif n_act <= 18
        return _zone_conv_thermo_lresp_sub(T, Val(18), mask, rho, Tgas, x_col, E_col,
                                           N_H2_k, N_out_H_k, N_out_He1_k, N_out_He2_k,
                                           r_lo, r_hi, m_c, w_c, rad_wt, cfg, ng, ns, sph, lrad, ext_halo, Y_nuc, entry, freeze_nonlocal, lresp_mode, pe_pre)
    else
        rem_mask = mask
        sub1 = _peel_submask(rem_mask, 18)
        rem_mask ⊻= sub1
        g1a, dla, cpa, Pa, csa = _zone_conv_thermo_lresp_sub(T, Val(18), sub1, rho, Tgas, x_col, E_col,
                                                             N_H2_k, N_out_H_k, N_out_He1_k, N_out_He2_k,
                                                             r_lo, r_hi, m_c, w_c, rad_wt, cfg, ng, ns, sph, lrad, ext_halo, Y_nuc, entry, freeze_nonlocal, lresp_mode, pe_pre)
        while rem_mask != UInt64(0)
            sub = _peel_submask(rem_mask, 18)
            rem_mask ⊻= sub
            g1b, dlb, cpb, Pb, csb = _zone_conv_thermo_lresp_sub(T, Val(18), sub, rho, Tgas, x_col, E_col,
                                                                 N_H2_k, N_out_H_k, N_out_He1_k, N_out_He2_k,
                                                                 r_lo, r_hi, m_c, w_c, rad_wt, cfg, ng, ns, sph, lrad, ext_halo, Y_nuc, entry, freeze_nonlocal, lresp_mode, pe_pre)
            g1a = _merge_dual_sub(g1a, g1b, sub)
            dla = _merge_dual_sub(dla, dlb, sub)
            cpa = _merge_dual_sub(cpa, cpb, sub)
            Pa  = _merge_dual_sub(Pa,  Pb,  sub)
            csa = _merge_dual_sub(csa, csb, sub)
        end
        return (g1a, dla, cpa, Pa, csa)
    end
end

# ---- Active-lane Dual compression helpers (100% IEEE-754 bit-identical on 1st-order Dual{Tag,Float64,C}) ----
# Uses a register UInt64 bitmask (C <= 64) + compile-time unrolled tuple recursion (zero heap allocations).
@inline function _lane_mask(x::ForwardDiff.Dual{Tag,Float64,C})::UInt64 where {Tag,C}
    p = ForwardDiff.partials(x)
    m = UInt64(0)
    @inbounds for c in 1:C
        pc = p[c]
        (pc != 0.0 || !isfinite(pc)) && (m |= (UInt64(1) << (c - 1)))
    end
    return m
end
@inline _lane_mask(::Real)::UInt64 = UInt64(0)
@inline _lane_mask(::Nothing)::UInt64 = UInt64(0)
@inline function _lane_mask(v::AbstractArray)::UInt64
    m = UInt64(0)
    @inbounds for z in v
        m |= _lane_mask(z)
    end
    return m
end

# Match the nonpositive branch in FreeEnergyEOS._comp_from_nuc.
# Every positive metal abundance contributes, including trace derivatives.
@inline _inactive_metal(i, yi) = NUC_ZZ[i] > 2.5 && pval(yi) <= 0.0

@inline function _ynuc_lane_mask(Y, cfg::TitanConfig, include_neutrons)::UInt64
    (Y === nothing || isempty(Y)) && return UInt64(0)
    if cfg.microphysics.kinetics !== :primordial_coupled || length(Y) != NNUC_NS
        return _lane_mask(Y)
    end
    mask = UInt64(0)
    @inbounds for i in 1:NNUC_NS
        (!include_neutrons && i == I_N) && continue
        _inactive_metal(i,Y[i]) || (mask |= _lane_mask(Y[i]))
    end
    mask
end

@inline _ynuc_eos_lane_mask(Y,cfg) = _ynuc_lane_mask(Y,cfg,true)
@inline _ynuc_chem_lane_mask(Y,cfg) = _ynuc_lane_mask(Y,cfg,false)

@inline function _lane_mask(cr::CRTripletSummary)::UInt64
    m = UInt64(0)
    @inbounds for i in 1:CR_TRIPLET_SUM_LEN
        m |= _lane_mask(cr.buf[i])
    end
    return m
end
@inline function _lane_mask(a::CRAtomResult)::UInt64
    return _lane_mask(a.n_lev) | _lane_mask(a.n_tail) |
           _lane_mask(a.S_CR) | _lane_mask(a.α_CR_ne) |
           _lane_mask(a.S_eff) | _lane_mask(a.α_eff_ne) |
           _lane_mask(a.net_ion) | _lane_mask(a.Γ_1) |
           _lane_mask(a.α_tot) | _lane_mask(a.α_B) |
           _lane_mask(a.Λ_bb_g) | _lane_mask(a.Λ_bb_tot) | _lane_mask(a.Λ_rec) |
           _lane_mask(a.α_bf_net_g) | _lane_mask(a.α_E_sp_g) |
           _lane_mask(a.E_exc) | _lane_mask(a.P_ub) |
           _lane_mask(a.S1) | _lane_mask(a.Sp)
end
@inline _lane_mask(cr::CRTripletResult)::UInt64 = _lane_mask(cr.H) | _lane_mask(cr.He1) | _lane_mask(cr.He2)
@inline _lane_mask(nt::NamedTuple)::UInt64 = _lane_mask_tup(values(nt)...)
@inline _lane_mask(t::Tuple)::UInt64 = _lane_mask_tup(t...)
@inline _lane_mask(::Any)::UInt64 = UInt64(0)
@inline _lane_mask_tup()::UInt64 = UInt64(0)
@inline _lane_mask_tup(z, rest...)::UInt64 = _lane_mask(z) | _lane_mask_tup(rest...)

@inline function _proj_dual(::Type{ForwardDiff.Dual{TagSub,Float64,K}},
                            x::ForwardDiff.Dual{TagOut,Float64,C},
                            lanes::NTuple{K,Int}) where {TagSub,TagOut,C,K}
    p = ForwardDiff.partials(x)
    return ForwardDiff.Dual{TagSub,Float64,K}(
        ForwardDiff.value(x),
        ForwardDiff.Partials{K,Float64}(ntuple(i -> (l = @inbounds(lanes[i]); l == 0 ? 0.0 : @inbounds(p[l])), Val(K)))
    )
end
@inline _proj_dual(::Type{Dsub}, x::AbstractFloat, ::NTuple{K,Int}) where {Dsub,K} = convert(Dsub, x)
@inline _proj_dual(::Type{Dsub}, ::Nothing, ::NTuple{K,Int}) where {Dsub,K} = nothing
@inline _proj_any(::Type{Dsub}, x::ForwardDiff.Dual, lanes::NTuple{K,Int}) where {Dsub,K} = _proj_dual(Dsub, x, lanes)
@inline _proj_any(::Type{Dsub}, x::AbstractFloat, ::NTuple{K,Int}) where {Dsub,K} = convert(Dsub, x)
@inline _proj_any(::Type{Dsub}, x::Number, ::NTuple{K,Int}) where {Dsub,K} = x
@inline _proj_any(::Type{Dsub}, ::Nothing, ::NTuple{K,Int}) where {Dsub,K} = nothing
@inline _proj_any(::Type{Dsub}, v::AbstractArray{<:Real}, lanes::NTuple{K,Int}) where {Dsub,K} =
    Dsub[_proj_any(Dsub, z, lanes) for z in v]
@inline function _proj_any(::Type{Dsub}, cr::CRTripletSummary, lanes::NTuple{K,Int}) where {Dsub,K}
    buf = _alloc_cr_sum_buf(Dsub)
    @inbounds for i in 1:CR_TRIPLET_SUM_LEN
        buf[i] = _proj_dual(Dsub, cr.buf[i], lanes)
    end
    return CRTripletSummary{Dsub}(cr.ng, buf, cr.line_slope)
end
function _proj_any(::Type{Dsub}, a::CRAtomResult, lanes::NTuple{K,Int}) where {Dsub,K}
    return CRAtomResult{Dsub}(
        Dsub[_proj_dual(Dsub, z, lanes) for z in a.n_lev], _proj_dual(Dsub, a.n_tail, lanes),
        _proj_dual(Dsub, a.S_CR, lanes), _proj_dual(Dsub, a.α_CR_ne, lanes),
        _proj_dual(Dsub, a.S_eff, lanes), _proj_dual(Dsub, a.α_eff_ne, lanes),
        _proj_dual(Dsub, a.net_ion, lanes), _proj_dual(Dsub, a.Γ_1, lanes),
        _proj_dual(Dsub, a.α_tot, lanes), _proj_dual(Dsub, a.α_B, lanes),
        Dsub[_proj_dual(Dsub, z, lanes) for z in a.Λ_bb_g], _proj_dual(Dsub, a.Λ_bb_tot, lanes), _proj_dual(Dsub, a.Λ_rec, lanes),
        Dsub[_proj_dual(Dsub, z, lanes) for z in a.α_bf_net_g], Dsub[_proj_dual(Dsub, z, lanes) for z in a.α_E_sp_g],
        _proj_dual(Dsub, a.E_exc, lanes), _proj_dual(Dsub, a.P_ub, lanes),
        _proj_dual(Dsub, a.S1, lanes), _proj_dual(Dsub, a.Sp, lanes),
    )
end
_proj_any(::Type{Dsub}, cr::CRTripletResult, lanes::NTuple{K,Int}) where {Dsub,K} =
    CRTripletResult{Dsub}(_proj_any(Dsub, cr.H, lanes), _proj_any(Dsub, cr.He1, lanes), _proj_any(Dsub, cr.He2, lanes), cr.models)
@inline _proj_any(::Type{Dsub}, nt::NamedTuple{Names}, lanes::NTuple{K,Int}) where {Dsub,Names,K} =
    NamedTuple{Names}(_proj_tup(Dsub, lanes, values(nt)...))
@inline _proj_any(::Type{Dsub}, t::Tuple, lanes::NTuple{K,Int}) where {Dsub,K} =
    _proj_tup(Dsub, lanes, t...)
@inline _proj_any(::Type{Dsub}, x, ::NTuple{K,Int}) where {Dsub,K} = x
@inline _proj_tup(::Type{Dsub}, ::NTuple{K,Int}) where {Dsub,K} = ()
@inline _proj_tup(::Type{Dsub}, lanes::NTuple{K,Int}, z, rest...) where {Dsub,K} =
    (_proj_any(Dsub, z, lanes), _proj_tup(Dsub, lanes, rest...)...)

@inline function _scat_dual(::Type{ForwardDiff.Dual{TagOut,Float64,C}},
                            y::ForwardDiff.Dual{TagSub,Float64,K},
                            inv_map::NTuple{C,Int}) where {TagOut,TagSub,C,K}
    val = ForwardDiff.value(y)
    py  = ForwardDiff.partials(y)
    z0  = isfinite(val) ? 0.0 : NaN
    return ForwardDiff.Dual{TagOut,Float64,C}(
        val,
        ForwardDiff.Partials{C,Float64}(ntuple(c -> (idx = @inbounds(inv_map[c]); idx == 0 ? z0 : @inbounds(py[idx])), Val(C)))
    )
end
@inline _scat_any(::Type{T}, y::ForwardDiff.Dual, inv_map::NTuple{C,Int}) where {T,C} = _scat_dual(T, y, inv_map)
@inline _scat_any(::Type{T}, y::Number, ::NTuple{C,Int}) where {T,C} = y
@inline _scat_any(::Type{T}, ::Nothing, ::NTuple{C,Int}) where {T,C} = nothing
@inline _scat_any(::Type{T}, v::AbstractArray{<:Real}, inv_map::NTuple{C,Int}) where {T,C} =
    T[_scat_any(T, z, inv_map) for z in v]
@inline function _scat_any(::Type{T}, cr::CRTripletSummary, inv_map::NTuple{C,Int}) where {T,C}
    buf = _alloc_cr_sum_buf(T)
    @inbounds for i in 1:CR_TRIPLET_SUM_LEN
        buf[i] = _scat_dual(T, cr.buf[i], inv_map)
    end
    return CRTripletSummary{T}(cr.ng, buf, cr.line_slope)
end
function _scat_any(::Type{T}, a::CRAtomResult, inv_map::NTuple{C,Int}) where {T,C}
    return CRAtomResult{T}(
        T[_scat_dual(T, z, inv_map) for z in a.n_lev], _scat_dual(T, a.n_tail, inv_map),
        _scat_dual(T, a.S_CR, inv_map), _scat_dual(T, a.α_CR_ne, inv_map),
        _scat_dual(T, a.S_eff, inv_map), _scat_dual(T, a.α_eff_ne, inv_map),
        _scat_dual(T, a.net_ion, inv_map), _scat_dual(T, a.Γ_1, inv_map),
        _scat_dual(T, a.α_tot, inv_map), _scat_dual(T, a.α_B, inv_map),
        T[_scat_dual(T, z, inv_map) for z in a.Λ_bb_g], _scat_dual(T, a.Λ_bb_tot, inv_map), _scat_dual(T, a.Λ_rec, inv_map),
        T[_scat_dual(T, z, inv_map) for z in a.α_bf_net_g], T[_scat_dual(T, z, inv_map) for z in a.α_E_sp_g],
        _scat_dual(T, a.E_exc, inv_map), _scat_dual(T, a.P_ub, inv_map),
        _scat_dual(T, a.S1, inv_map), _scat_dual(T, a.Sp, inv_map),
    )
end
_scat_any(::Type{T}, cr::CRTripletResult, inv_map::NTuple{C,Int}) where {T,C} =
    CRTripletResult{T}(_scat_any(T, cr.H, inv_map), _scat_any(T, cr.He1, inv_map), _scat_any(T, cr.He2, inv_map), cr.models)
@inline _scat_any(::Type{T}, nt::NamedTuple{Names}, inv_map::NTuple{C,Int}) where {T,Names,C} =
    NamedTuple{Names}(_scat_tup(T, inv_map, values(nt)...))
@inline _scat_any(::Type{T}, t::Tuple, inv_map::NTuple{C,Int}) where {T,C} =
    _scat_tup(T, inv_map, t...)
@inline _scat_any(::Type{T}, y, ::NTuple{C,Int}) where {T,C} = y
@inline _scat_tup(::Type{T}, ::NTuple{C,Int}) where {T,C} = ()
@inline _scat_tup(::Type{T}, inv_map::NTuple{C,Int}, y, rest...) where {T,C} =
    (_scat_any(T, y, inv_map), _scat_tup(T, inv_map, rest...)...)

@inline _fin_dual(x::ForwardDiff.Dual) = isfinite(ForwardDiff.value(x)) && all(isfinite, ForwardDiff.partials(x).values)
@inline _fin_dual(x::Real) = isfinite(x)
@inline _fin_dual(::Nothing) = true
@inline _fin_any(x::Real) = _fin_dual(x)
@inline _fin_any(::Nothing) = true
@inline _fin_any(v::AbstractArray) = all(_fin_any, v)
@inline _fin_any(cr::CRTripletSummary) = all(_fin_dual, cr.buf)
@inline function _fin_any(a::CRAtomResult)
    return _fin_any(a.n_lev) && _fin_dual(a.n_tail) &&
           _fin_dual(a.S_CR) && _fin_dual(a.α_CR_ne) &&
           _fin_dual(a.S_eff) && _fin_dual(a.α_eff_ne) &&
           _fin_dual(a.net_ion) && _fin_dual(a.Γ_1) &&
           _fin_dual(a.α_tot) && _fin_dual(a.α_B) &&
           _fin_any(a.Λ_bb_g) && _fin_dual(a.Λ_bb_tot) && _fin_dual(a.Λ_rec) &&
           _fin_any(a.α_bf_net_g) && _fin_any(a.α_E_sp_g) &&
           _fin_dual(a.E_exc) && _fin_dual(a.P_ub) &&
           _fin_dual(a.S1) && _fin_dual(a.Sp)
end
@inline _fin_any(cr::CRTripletResult) = _fin_any(cr.H) && _fin_any(cr.He1) && _fin_any(cr.He2)
@inline _fin_any(nt::NamedTuple) = _fin_tup(values(nt)...)
@inline _fin_any(t::Tuple) = _fin_tup(t...)
@inline _fin_any(::Any) = true
@inline _fin_tup() = true
@inline _fin_tup(z, rest...) = _fin_any(z) && _fin_tup(rest...)

@inline _extract_lanes(::UInt64, ::Val{0}) = ()
@inline function _extract_lanes(m::UInt64, ::Val{K}) where {K}
    c = m == UInt64(0) ? 0 : (trailing_zeros(m) + 1)
    return (c, _extract_lanes(m & (m - UInt64(1)), Val(K - 1))...)
end

@inline function _build_lane_maps(mask::UInt64, ::Val{C}, ::Val{K}) where {C,K}
    lanes = _extract_lanes(mask, Val(K))
    inv_map = ntuple(Val(C)) do c
        ((mask >> (c - 1)) & UInt64(1)) == 0 && return 0
        low_mask = c == 64 ? ~UInt64(0) : ((UInt64(1) << c) - UInt64(1))
        return count_ones(mask & low_mask)
    end
    return lanes, inv_map
end

@inline _nan_dual(::Type{ForwardDiff.Dual{Tag,Float64,C}}) where {Tag,C} =
    ForwardDiff.Dual{Tag,Float64,C}(NaN, ForwardDiff.Partials{C,Float64}(ntuple(_ -> NaN, Val(C))))

@inline function _peel_submask(mask::UInt64, kmax::Int)::UInt64
    sub = UInt64(0)
    rem = mask
    for _ in 1:kmax
        rem == UInt64(0) && break
        lsb = rem & (UInt64(0) - rem)
        sub |= lsb
        rem ⊻= lsb
    end
    return sub
end

@inline function _merge_dual_sub(acc::ForwardDiff.Dual{Tag,Float64,C},
                                 cur::ForwardDiff.Dual{Tag,Float64,C},
                                 submask::UInt64) where {Tag,C}
    pa = ForwardDiff.partials(acc)
    pc = ForwardDiff.partials(cur)
    return ForwardDiff.Dual{Tag,Float64,C}(
        ForwardDiff.value(acc),
        ForwardDiff.Partials{C,Float64}(ntuple(c -> (((submask >> (c - 1)) & UInt64(1)) != 0 ? @inbounds(pc[c]) : @inbounds(pa[c])), Val(C)))
    )
end
@inline _merge_any_sub(acc::ForwardDiff.Dual, cur::ForwardDiff.Dual, submask::UInt64) = _merge_dual_sub(acc, cur, submask)
@inline _merge_any_sub(::Nothing, ::Nothing, ::UInt64) = nothing
@inline _merge_any_sub(acc::Number, ::Number, ::UInt64) = acc
@inline _merge_any_sub(acc::Vector{T}, cur::Vector{T}, submask::UInt64) where {T<:ForwardDiff.Dual} =
    T[_merge_dual_sub(acc[i], cur[i], submask) for i in eachindex(acc)]
@inline function _merge_any_sub(a::CRTripletSummary{T}, b::CRTripletSummary{T}, submask::UInt64) where {T<:ForwardDiff.Dual}
    @inbounds for i in 1:CR_TRIPLET_SUM_LEN
        a.buf[i] = _merge_dual_sub(a.buf[i], b.buf[i], submask)
    end
    return a
end
function _merge_any_sub(a::CRAtomResult{T}, b::CRAtomResult{T}, submask::UInt64) where {T<:ForwardDiff.Dual}
    return CRAtomResult{T}(
        _merge_any_sub(a.n_lev, b.n_lev, submask), _merge_dual_sub(a.n_tail, b.n_tail, submask),
        _merge_dual_sub(a.S_CR, b.S_CR, submask), _merge_dual_sub(a.α_CR_ne, b.α_CR_ne, submask),
        _merge_dual_sub(a.S_eff, b.S_eff, submask), _merge_dual_sub(a.α_eff_ne, b.α_eff_ne, submask),
        _merge_dual_sub(a.net_ion, b.net_ion, submask), _merge_dual_sub(a.Γ_1, b.Γ_1, submask),
        _merge_dual_sub(a.α_tot, b.α_tot, submask), _merge_dual_sub(a.α_B, b.α_B, submask),
        _merge_any_sub(a.Λ_bb_g, b.Λ_bb_g, submask), _merge_dual_sub(a.Λ_bb_tot, b.Λ_bb_tot, submask), _merge_dual_sub(a.Λ_rec, b.Λ_rec, submask),
        _merge_any_sub(a.α_bf_net_g, b.α_bf_net_g, submask), _merge_any_sub(a.α_E_sp_g, b.α_E_sp_g, submask),
        _merge_dual_sub(a.E_exc, b.E_exc, submask), _merge_dual_sub(a.P_ub, b.P_ub, submask),
        _merge_dual_sub(a.S1, b.S1, submask), _merge_dual_sub(a.Sp, b.Sp, submask),
    )
end
_merge_any_sub(a::CRTripletResult{T}, b::CRTripletResult{T}, submask::UInt64) where {T<:ForwardDiff.Dual} =
    CRTripletResult{T}(_merge_any_sub(a.H, b.H, submask), _merge_any_sub(a.He1, b.He1, submask),
                       _merge_any_sub(a.He2, b.He2, submask), a.models)

@noinline function _eval_eos_cr_sub(::Type{T}, ::Val{K}, mask::UInt64,
                          rho::T, Tgas::T, cfg::TitanConfig,
                          Y_nuc, x_chem, lte_tab, E_g, dr::T,
                          N_col_H, N_col_He1, N_col_He2, nuc_pre,
                          need_cr::Bool) where {Tag,C,T<:ForwardDiff.Dual{Tag,Float64,C},K}
    Dsub = ForwardDiff.Dual{_MicroTag,Float64,K}
    lanes, inv_map = _build_lane_maps(mask, Val(C), Val(K))
    if !need_cr
        p_t, u_t, cs_t, _ = _eval_eos_cr_thermo(
            _proj_dual(Dsub, rho, lanes), _proj_dual(Dsub, Tgas, lanes), cfg;
            Y_nuc   = _proj_any(Dsub, Y_nuc, lanes),
            x_chem  = _proj_any(Dsub, x_chem, lanes),
            lte_tab = lte_tab,
            E_g     = _proj_any(Dsub, E_g, lanes),
            dr      = _proj_dual(Dsub, dr, lanes),
            N_col_H   = _proj_any(Dsub, N_col_H, lanes),
            N_col_He1 = _proj_any(Dsub, N_col_He1, lanes),
            N_col_He2 = _proj_any(Dsub, N_col_He2, lanes),
            nuc_pre   = nuc_pre,
        )
        return (_scat_dual(T, p_t, inv_map), _scat_dual(T, u_t, inv_map),
                _scat_dual(T, cs_t, inv_map), nothing)
    end
    p_s, u_s, cs_s, cr_s = _eval_eos_cr(
        _proj_dual(Dsub, rho, lanes), _proj_dual(Dsub, Tgas, lanes), cfg;
        Y_nuc   = _proj_any(Dsub, Y_nuc, lanes),
        x_chem  = _proj_any(Dsub, x_chem, lanes),
        lte_tab = lte_tab,
        E_g     = _proj_any(Dsub, E_g, lanes),
        dr      = _proj_dual(Dsub, dr, lanes),
        N_col_H   = _proj_any(Dsub, N_col_H, lanes),
        N_col_He1 = _proj_any(Dsub, N_col_He1, lanes),
        N_col_He2 = _proj_any(Dsub, N_col_He2, lanes),
        nuc_pre   = nuc_pre,
    )
    return (_scat_dual(T, p_s, inv_map), _scat_dual(T, u_s, inv_map),
            _scat_dual(T, cs_s, inv_map), _scat_any(T, cr_s, inv_map))
end

function _eval_eos_cr_compressed(rho::T, Tgas::T, cfg::TitanConfig,
                                 Y_nuc, x_chem, lte_tab::Union{Nothing,LTETable},
                                 E_g, dr::T,
                                 N_col_H::T, N_col_He1::T, N_col_He2::T,
                                 nuc_pre::Union{Nothing,EosLteNucPrecomp}, need_cr::Bool) where {T<:Real}
    if !(T <: ForwardDiff.Dual) || !(ForwardDiff.valtype(T) === Float64) || ForwardDiff.npartials(T) > 64
        return _eval_eos_cr(rho, Tgas, cfg; Y_nuc, x_chem, lte_tab, E_g, dr, N_col_H, N_col_He1, N_col_He2, nuc_pre, need_opac = need_cr)
    end
    mask = _lane_mask(rho) | _lane_mask(Tgas) | _lane_mask(dr) |
           _lane_mask(x_chem) | _lane_mask(E_g) |
           _lane_mask(N_col_H) | _lane_mask(N_col_He1) | _lane_mask(N_col_He2)
    if Y_nuc !== nothing && length(Y_nuc) == NNUC_NS
        mask |= _ynuc_eos_lane_mask(Y_nuc, cfg)
    end
    n_act = count_ones(mask)
    if n_act == 0
        Yf = (Y_nuc === nothing || isempty(Y_nuc)) ? nothing : (Y_nuc isa Vector{Float64} ? Y_nuc : Float64[pval(z) for z in Y_nuc])
        xf = (x_chem === nothing || isempty(x_chem)) ? nothing : Float64[pval(z) for z in x_chem]
        Ef = (E_g === nothing || isempty(E_g)) ? nothing : Float64[pval(z) for z in E_g]
        p_f, u_f, cs_f, cr_f = _eval_eos_cr(
            Float64(pval(rho)), Float64(pval(Tgas)), cfg;
            Y_nuc = Yf, x_chem = xf, lte_tab, E_g = Ef, dr = Float64(pval(dr)),
            N_col_H = Float64(pval(N_col_H)), N_col_He1 = Float64(pval(N_col_He1)), N_col_He2 = Float64(pval(N_col_He2)),
            nuc_pre, need_opac = need_cr, count_dual = true,
        )
        if isfinite(p_f) && isfinite(u_f) && isfinite(cs_f) && (!need_cr || cr_f === nothing || _fin_any(cr_f))
            return (convert(T, p_f), convert(T, u_f), convert(T, cs_f), need_cr ? cr_f : nothing)
        end
        nd = _nan_dual(T)
        return (nd, nd, nd, nothing)
    elseif ForwardDiff.npartials(T) == 1 || n_act == 1
        if T === _NKJvDual
            if !need_cr
                p_t, u_t, cs_t, _ = _eval_eos_cr_thermo(rho, Tgas, cfg; Y_nuc, x_chem, lte_tab, E_g, dr, N_col_H, N_col_He1, N_col_He2, nuc_pre)
                return (p_t, u_t, cs_t, nothing)
            end
            return _eval_eos_cr(rho, Tgas, cfg; Y_nuc, x_chem, lte_tab, E_g, dr, N_col_H, N_col_He1, N_col_He2, nuc_pre, need_opac = true)
        end
        return _eval_eos_cr_sub(T, Val(1), mask, rho, Tgas, cfg, Y_nuc, x_chem, lte_tab, E_g, dr, N_col_H, N_col_He1, N_col_He2, nuc_pre, need_cr)
    elseif n_act <= 8
        return _eval_eos_cr_sub(T, Val(8), mask, rho, Tgas, cfg, Y_nuc, x_chem, lte_tab, E_g, dr, N_col_H, N_col_He1, N_col_He2, nuc_pre, need_cr)
    elseif n_act <= 18
        return _eval_eos_cr_sub(T, Val(18), mask, rho, Tgas, cfg, Y_nuc, x_chem, lte_tab, E_g, dr, N_col_H, N_col_He1, N_col_He2, nuc_pre, need_cr)
    else
        rem_mask = mask
        sub1 = _peel_submask(rem_mask, 18)
        rem_mask ⊻= sub1
        pa, ua, csa, cra = _eval_eos_cr_sub(T, Val(18), sub1, rho, Tgas, cfg, Y_nuc, x_chem, lte_tab, E_g, dr, N_col_H, N_col_He1, N_col_He2, nuc_pre, need_cr)
        while rem_mask != UInt64(0)
            sub = _peel_submask(rem_mask, 18)
            rem_mask ⊻= sub
            pb, ub, csb, crb = _eval_eos_cr_sub(T, Val(18), sub, rho, Tgas, cfg, Y_nuc, x_chem, lte_tab, E_g, dr, N_col_H, N_col_He1, N_col_He2, nuc_pre, need_cr)
            pa  = _merge_dual_sub(pa,  pb,  sub)
            ua  = _merge_dual_sub(ua,  ub,  sub)
            csa = _merge_dual_sub(csa, csb, sub)
            cra = (cra === nothing || crb === nothing) ? nothing : _merge_any_sub(cra, crb, sub)
        end
        return (pa, ua, csa, cra)
    end
end

# The radial radiation stress and energy that enter gravity. Buoyancy
# uses this same stress in its background pressure (v1 TitanResidFast
# _tdc!, generalized to a separate Eddington factor per group).
@inline function _radiation_moments(f, E, k)
    P = U = zero(eltype(E))
    @inbounds for g in axes(E,1)
        P += f[g,k]*E[g,k]
        U += E[g,k]
    end
    return P, U
end

@inline function _tdc_face_geom_sup(r_j, drc, m_j, d_lo, d_hi, P_lo, P_hi, e_lo, e_hi,
                                    g1_lo, g1_hi, dl_lo, dl_hi,
                                    ext_halo::Union{Nothing,ExternalHalo}, cfg::TitanConfig, sph::Bool)
    rho_j  = 0.5 * (d_lo + d_hi)
    P_j    = 0.5 * (P_lo + P_hi)
    gam1_j = 0.5 * (g1_lo + g1_hi)
    del_j  = 0.5 * (dl_lo + dl_hi)
    m_gj   = ext_halo === nothing ? m_j : (m_j + halo_mass(ext_halo, r_j))
    g_raw  = grav_accel(r_j, m_gj, rho_j, P_j, 0.5 * (e_lo + e_hi), cfg.hydro.gravity, sph)
    if pval(g_raw) <= 0.0
        z = zero(g_raw)
        return (false, rho_j, P_j, g_raw, z, del_j, z)
    end
    HP_raw = P_j / (rho_j * g_raw)
    HP_j   = sph ? (HP_raw * r_j / (HP_raw + r_j)) : HP_raw
    # Two negative trial pressures could otherwise give a positive ratio.
    # Return a nonfinite residual for the line search, without a floor.
    ΔlnP    = pval(P_lo) > 0 && pval(P_hi) > 0 ? log(P_hi / P_lo) : P_j * NaN
    Δlnρ    = _log_nn(d_hi / d_lo)
    ΔlnP_hs = drc / HP_j
    sup_j, _ = blob_sup(ΔlnP, Δlnρ, gam1_j, del_j, ΔlnP_hs)
    return (true, rho_j, P_j, g_raw, HP_j, del_j, sup_j)
end

const _SLOT_WROSS_BUF = [Dict{DataType,Any}() for _ in 1:TITAN_MAX_SLOTS]
@inline function _get_wross_buf(::Type{T}, ng::Int) where {T}
    s = titan_slot()
    d = s > 0 ? (@inbounds _SLOT_WROSS_BUF[s]) :
        get!(() -> Dict{DataType,Any}(), task_local_storage(), :titan_wross_buf)::Dict{DataType,Any}
    v = get(d, T, nothing)
    if v === nothing
        v = Vector{T}(undef, ng)
        d[T] = v
    else
        vb = v::Vector{T}
        length(vb) != ng && resize!(vb, ng)
        return vb
    end
    return v::Vector{T}
end

@noinline function _eval_tdc_block!(F_conv::Vector{T}, Q_gas::Vector{T}, R_tdc::Vector{T},
                                    D_if::Vector{T},
                                    rθ::Vector{T}, rcθ::Vector{T}, Azθ::Vector{T}, Aθ::Vector{T},
                                    mθ::Vector{T}, uθ::Vector{T}, dθ::Vector{T}, Tθ::Vector{T}, eθ::Vector{T},
                                    dmn::Vector{T}, dm_old::Vector{Float64}, dmθ::Vector{T}, dmdt::Vector{T},
                                    wn::Vector{T}, wθ::Vector{T}, w_old::Vector{Float64}, Ptθ::Vector{T},
                                    chi_m::Matrix{T}, kcond::Vector{T}, lcond::Bool,
                                    pθ::Vector{T}, f_edd::Matrix{T},
                                    Eθ::Matrix{T}, xθ::Matrix{T}, Yθ::Matrix{T},
                                    N_H2_col::Vector{T},
                                    st::SimState, cfg::TitanConfig,
                                    lte_tab::Union{Nothing,LTETable}, tdc_par::TDCPar,
                                    dt::Float64, ng::Int, ns::Int, ny::Int,
                                    sph::Bool, lrad::Bool, lchem::Bool, has_nuc::Bool,
                                    ext_halo::Union{Nothing,ExternalHalo};
                                    nuc_pre_θ::Union{Nothing,Vector{EosLteNucPrecomp}} = nothing,
                                    lcache::Union{Nothing,LRespCache} = nothing,
                                    freeze_nonlocal::Bool = false,
                                    lresp_mode::Int = 0,
                                    N_out_H::Union{Nothing,Vector{T}} = nothing,
                                    N_out_He1::Union{Nothing,Vector{T}} = nothing,
                                    N_out_He2::Union{Nothing,Vector{T}} = nothing,
                                    F_out::Union{Nothing,AbstractVector{T}} = nothing,
                                    diag_out::Union{Nothing,AbstractDict{Symbol,Any}} = nothing,
                                    rws = nothing) where {T<:Real}
    nz = st.nz
    nb = nz + 1
    kapR_z = diag_out === nothing ? nothing : fill(NaN, nz)   # sink: Rosseland-mean extinction without conduction
    gam1_z = rws === nothing ? Vector{T}(undef, nz) : rws.gam1_z
    del_z  = rws === nothing ? Vector{T}(undef, nz) : rws.del_z
    cp_z   = rws === nothing ? Vector{T}(undef, nz) : rws.cp_z
    Pambient_z = rws === nothing ? Vector{T}(undef, nz) : rws.Pambient_z
    cs_z   = rws === nothing ? Vector{T}(undef, nz) : rws.cs_z
    kap_z  = rws === nothing ? Vector{T}(undef, nz) : rws.kap_z
    rad_wt_z = rws === nothing ? Vector{T}(undef, nz) : rws.ell_z

    can_skip_dJ = (lresp_mode == 3) && (cfg.convection.fb_eps == 0.0) &&
                  (lcache !== nothing && lcache.f_pos_valid && length(lcache.f_pos) == nb)

    titan_pfor(nz) do k
        w_ross = (lrad && ng > 1) ? _get_wross_buf(T, ng) : _get_wross_buf(T, 0)
        Yk = size(Yθ, 1) == NNUC_NS ? view(Yθ, :, k) : (has_nuc ? view(st.Y_nuc, :, k) : nothing)
        if lrad
            if ng == 1
                kapR_k = chi_m[1, k]
                kapR_z === nothing || (kapR_z[k] = pval(kapR_k))
                kap_z[k] = lcond ? one(T) / (one(T) / kapR_k + inv_kappa_cond(kcond[k])) : kapR_k
            else
                # Exact multigroup Rosseland mean opacity across all ng groups (reduces to chi_m[1,k] for ng=1)
                planck_dB_group_fracs!(w_ross, Tθ[k], ng, cfg.radiation.edges_ev)
                inv_kR = zero(T)
                w_sum  = zero(T)
                for g in 1:ng
                    inv_kR += w_ross[g] / chi_m[g, k]
                    w_sum  += w_ross[g]
                end
                kapR_k = w_sum / inv_kR
                # The blob's thermal diffusion (TDC) is a diffusion-limit quantity: it carries the photon AND the
                # electron-conduction flux, 1/κ_tot = 1/κ_R,rad + 1/κ_cond (conduction is not in chi_m).
                kapR_z === nothing || (kapR_z[k] = pval(kapR_k))
                lcond && (inv_kR += w_sum * inv_kappa_cond(kcond[k]))
                kap_z[k] = w_sum / inv_kR
            end
        else
            χk, _, _ = eval_opacity(dθ[k], Tθ[k], cfg; Y_nuc = Yk)
            kapR_k = χk
            kap_z[k] = lcond ? one(T) / (one(T) / χk + inv_kappa_cond(kcond[k])) : χk
        end
        # Smooth C∞ dynamic radiative Péclet photon-trapping weight w_rad(Pe_rad) = Pe_rad² / (1 + Pe_rad²) across
        # the parcel gas scale height H_{P,gas} (Mihalas & Mihalas 1984 §97; Blaes & Socrates 2003): photons remain
        # trapped inside a moving gas parcel iff t_diff = τ_rad H_{P,gas} / c ≫ t_sound = H_{P,gas} / c_{T,gas}, i.e.,
        # Pe_rad = τ_rad (c_{T,gas} / c) ≫ 1 (stellar interiors: Pe_rad ~ 10⁵–10⁹ ⟹ w_rad -> 1; leaky radiation-dominated
        # halos/winds where τ_rad ~ 1–100 but Pe_rad ~ 10⁻⁴ ≪ 1: photons stream out 10⁴× faster than parcel motion ⟹ w_rad -> 0).
        m_ck = 0.5 * (mθ[k] + mθ[k + 1])
        rad_wt_k = if lrad
            rc_k  = rcθ[k]
            m_gk  = ext_halo === nothing ? m_ck : (m_ck + halo_mass(ext_halo, rc_k))
            g_gk  = grav_accel(rc_k, m_gk, dθ[k], pθ[k], eθ[k], cfg.hydro.gravity, sph)
            hp_gk = if pval(g_gk) > 0.0
                hp_raw = pθ[k] / (dθ[k] * g_gk)
                sph ? (hp_raw * rc_k / (hp_raw + rc_k)) : hp_raw
            else
                rθ[k + 1] - rθ[k]
            end
            τ_rad_k = kapR_k * dθ[k] * hp_gk
            pe2_k   = if pval(pθ[k]) > 0.0 && pval(dθ[k]) > 0.0
                (τ_rad_k * τ_rad_k) * (pθ[k] / (dθ[k] * (C_LIGHT * C_LIGHT)))
            else
                zero(T)
            end
            pe2_k / (one(T) + pe2_k)
        else
            zero(T)
        end
        if lchem
            Ek = view(Eθ, :, k)
            NoH   = N_out_H   === nothing ? zero(T) : N_out_H[k]
            NoHe1 = N_out_He1 === nothing ? zero(T) : N_out_He1[k]
            NoHe2 = N_out_He2 === nothing ? zero(T) : N_out_He2[k]
            mode_k = if can_skip_dJ &&
                        (k == 1  || (pval(wn[k]) == 0.0     && pval(w_old[k]) == 0.0     && pval(wθ[k]) == 0.0     && lcache.f_pos[k])) &&
                        (k == nz || (pval(wn[k + 1]) == 0.0 && pval(w_old[k + 1]) == 0.0 && pval(wθ[k + 1]) == 0.0 && lcache.f_pos[k + 1]))
                1
            elseif lresp_mode == 3
                2
            else
                lresp_mode
            end
            pe_pre_k = (rws !== nothing && mode_k == 1) ? (rws.p_eos_θ[k], rws.u_eos_θ[k]) : nothing
            g1k, dk, cpk_raw, _, csk = _zone_conv_thermo_lresp(
                dθ[k], Tθ[k], view(xθ, :, k), Ek, N_H2_col[k], NoH, NoHe1, NoHe2,
                rθ[k], rθ[k + 1], m_ck, 0.5 * (wθ[k] + wθ[k + 1]),
                cfg, ng, ns, sph, lrad, ext_halo; Y_nuc = Yk,
                entry = lcache === nothing ? nothing : lcache.entries[k], freeze_nonlocal, lresp_mode = mode_k,
                rad_wt = rad_wt_k, pe_pre = pe_pre_k,
            )
            # Smooth C∞ positive heat capacity floor `c_{V,ideal} = 1.5 P_gas / (ρ T)` and physical latent-heat ceiling
            # `50 (c_{V,ideal} + 4 w_rad c_{V,rad})` when `lchem` is active so non-LTE chemically cooling/bleaching zones
            # never encounter `c_P ≤ 0` or out-of-equilibrium `LinearResponse` resonance poles (< 1e-10 shift in normal gas,
            # stored directly in `cp_z[k]` so `F_conv` and `sink[:cp]` satisfy the parcel flux identity to machine precision).
            cp_flr_k = 1.5 * pθ[k] / (dθ[k] * Tθ[k])
            cp_eps2  = (1.0e-3 * cp_flr_k)^2
            dcp_k    = cpk_raw - cp_flr_k
            cp_lo_k  = cp_flr_k + 0.5 * (dcp_k + sqrt(dcp_k * dcp_k + cp_eps2))
            cv_rad_k = lrad ? (rad_wt_k * (4.0 * A_RAD * Tθ[k]^3 / dθ[k])) : zero(T)
            cp_cap_k = 50.0 * (cp_flr_k + 4.0 * cv_rad_k)
            dcap_k   = cp_cap_k - cp_lo_k
            cpk      = cp_cap_k - 0.5 * (dcap_k + sqrt(dcap_k * dcap_k + cp_eps2))
        else
            pre_k = nuc_pre_θ === nothing ? nothing : nuc_pre_θ[k]
            g1k, dk, cpk, _, csk = _zone_conv_thermo(dθ[k], Tθ[k], cfg, Yk, lte_tab, lrad; nuc_pre = pre_k, rad_wt = rad_wt_k)
        end
        gam1_z[k] = g1k
        del_z[k]  = dk
        cp_z[k]   = cpk
        Pambient_z[k] = lrad ? first(_radiation_moments(f_edd, Eθ, k)) : zero(T)
        cs_z[k]   = csk
        rad_wt_z[k] = rad_wt_k
    end

    a_if       = rws === nothing ? zeros(T, nb) : (fill!(rws.a_if, zero(T)); rws.a_if)
    U_if       = rws === nothing ? zeros(T, nb) : (fill!(rws.U_if, zero(T)); rws.U_if)
    sup_if     = rws === nothing ? zeros(T, nb) : (fill!(rws.sup_if, zero(T)); rws.sup_if)
    ell_if     = rws === nothing ? zeros(T, nb) : (fill!(rws.ell_if, zero(T)); rws.ell_if)
    eps_if     = rws === nothing ? zeros(T, nb) : (fill!(rws.eps_if, zero(T)); rws.eps_if)
    inv_cs2_if = rws === nothing ? zeros(T, nb) : (fill!(rws.inv_cs2_if, zero(T)); rws.inv_cs2_if)
    vflow_if   = rws === nothing ? zeros(T, nb) : (fill!(rws.vflow_if, zero(T)); rws.vflow_if)
    has_g      = rws === nothing ? fill(false, nb) : (fill!(rws.has_g_tdc, false); rws.has_g_tdc)
    fill!(D_if, zero(T))

    @inbounds for j in 2:nz
        T_j   = 0.5 * (Tθ[j - 1] + Tθ[j])
        cp_j  = 0.5 * (cp_z[j - 1] + cp_z[j])
        kap_j = 0.5 * (kap_z[j - 1] + kap_z[j])
        cs_j  = 0.5 * (cs_z[j - 1] + cs_z[j])

        P_lo_j, P_hi_j = if lrad
            w_lo = rad_wt_z[j - 1]
            w_hi = rad_wt_z[j]
            w_if = (2.0 * w_lo * w_hi) / (w_lo + w_hi + 1.0e-300)
            (pθ[j - 1] + w_if * Pambient_z[j - 1], pθ[j] + w_if * Pambient_z[j])
        else
            (pθ[j - 1], pθ[j])
        end
        has_gj, rho_j, _, g_raw, HP_j, del_j, sup_j = _tdc_face_geom_sup(
            rθ[j], rcθ[j] - rcθ[j - 1], mθ[j], dθ[j - 1], dθ[j],
            P_lo_j, P_hi_j, eθ[j - 1], eθ[j],
            gam1_z[j - 1], gam1_z[j], del_z[j - 1], del_z[j], ext_halo, cfg, sph)
        if !has_gj
            # Zero gravity: convection cannot drive buoyancy; R_tdc[j] = wn[j], D_if[j] = 0
            F_conv[j] = zero(T)
            D_if[j]   = zero(T)
            continue
        end
        has_g[j] = true
        ell_j  = cfg.convection.alpha_mlt * HP_j
        ell_if[j] = ell_j

        a_j, U_j = tdc_ay(ell_j, g_raw, del_j, HP_j, cp_j, rho_j, kap_j, T_j)
        inv_cs2_j = (dθ[j - 1] + dθ[j]) / (pθ[j - 1] + pθ[j])
        f_mix_j = one(T)
        vflow_j = zero(T)
        if !cfg.hydro.hydrostatic
            # Equivalence-Principle buoyant pressure-support transform (C∞ analytic):
            # Archimedean buoyancy acts only through inward-increasing parcel-coupled pressure
            # g_P = A_j (P_lo - P_hi) / M_j. In hydrostatic equilibrium q_hs = g_P / g_raw ≈ 1;
            # in free-fall (Du/Dt ≈ -g ⟹ q_hs -> 0) or outward pressure inversions (q_hs <= 0)
            # effective restoring gravity vanishes/reverses (-N_BV² <= 0).
            Mj_θ = 0.5 * (dmθ[j - 1] + dmθ[j])
            if pval(Mj_θ) > 0.0 && pval(Aθ[j]) > 0.0 && pval(P_lo_j) > 0.0 && pval(P_hi_j) > 0.0
                P_reg = 0.125 * Aθ[j] * (P_lo_j + P_hi_j)
                q_hs  = (Aθ[j] * (P_lo_j - P_hi_j) + P_reg) / (Mj_θ * g_raw + P_reg)
                dq_hi = 1.05 - q_hs
                q_cap = 1.05 - 0.5 * (dq_hi + sqrt(dq_hi * dq_hi + 2.5e-3))
                q_rad = sqrt(q_cap * q_cap + 2.5e-3)
                q_pos = 0.5 * (q_cap + q_rad)
                q_neg = 0.5 * (q_cap - q_rad)
                s_ab0 = (sup_j * sup_j) / (sqrt(sup_j * sup_j + 1.0e-8) + 1.0e-4)
                sup_j = q_pos * sup_j + q_neg * s_ab0
                f_mix_j = q_pos
            end
            # Coordinate-invariant bulk-flow Mach suppression, pole-free Foglizzo advective residence
            # threshold (a_gas² sup_eff > u_b²/(1 + Ma_b²) with a_gas² = (α_MLT²/8) c_{T,gas}²), & eddy destruction:
            u_b_j = uθ[j]
            u2_b  = u_b_j * u_b_j
            if pval(inv_cs2_j) > 0.0
                m2_b    = u2_b * inv_cs2_j
                f_sub_j = one(T) / (one(T) + m2_b * m2_b * m2_b)
                aml2    = max(cfg.convection.alpha_mlt * cfg.convection.alpha_mlt, 1.0e-12)
                sup_adv = (8.0 / (tdc_par.A_s * aml2)) * (m2_b / (one(T) + m2_b))
                sup_j   = sup_j * f_sub_j - sup_adv
                f_mix_j = f_mix_j * f_sub_j
                vflow_j = (m2_b * u2_b * sqrt(inv_cs2_j)) / sqrt(one(T) + m2_b)
            end
        end
        a_if[j]       = a_j
        U_if[j]       = U_j
        sup_if[j]     = sup_j
        eps_if[j]     = cfg.convection.fb_eps * cs_j
        inv_cs2_if[j] = inv_cs2_j
        vflow_if[j]   = vflow_j
        F_conv[j] = tdc_flux(wθ[j], a_j, U_j, sup_j, ell_j, rho_j, cp_j, T_j, HP_j, tdc_par)
        D_if[j] = f_mix_j * tdc_dmix(wθ[j], ell_j, cs_j, tdc_par)
    end

    ell_z = rws === nothing ? Vector{T}(undef, nz) : rws.ell_z
    @inbounds for k in 1:nz
        el = if k == 1
            nz >= 2 ? ell_if[2] : (rθ[2] - rθ[1])
        elseif k == nz
            ell_if[nz]
        else
            0.5 * (ell_if[k] + ell_if[k + 1])
        end
        ell_z[k] = pval(el) > 0.0 ? el : (rθ[k + 1] - rθ[k])
    end

    dVdt = rws === nothing ? Vector{T}(undef, nz) : rws.dVdt_tdc
    @inbounds for k in 1:nz
        dVdt[k] = Aθ[k + 1] * uθ[k + 1] - Aθ[k] * uθ[k]
    end
    G_tdc = TDCGeom(nz, rθ, Azθ, dmn, dm_old, dmdt, dVdt)
    B_tdc = TDCBack(a_if, U_if, sup_if, ell_if, dθ, ell_z, inv_cs2_if, vflow_if)
    F_tdc = rws === nothing ? Vector{T}(undef, nb) : rws.F_tdc
    tdc_F!(F_tdc, wn, w_old, G_tdc, B_tdc, dt, tdc_par; wθ, dmθ)
    if lcache !== nothing && length(lcache.f_pos) == nb && (T === Float64 || !lcache.f_pos_valid)
        lcache.f_pos[1]  = true
        lcache.f_pos[nb] = true
        @inbounds for j in 2:nz
            lcache.f_pos[j] = !has_g[j] || (pval(F_tdc[j]) > 0.0)
        end
        lcache.f_pos_valid = true
    end
    F_out === nothing || copyto!(F_out, F_tdc)
    if diag_out !== nothing
        _sink!(diag_out, :kapR, kapR_z); _sink!(diag_out, :kap_tot, kap_z); _sink!(diag_out, :ell_if, ell_if)
        _sink!(diag_out, :sup_if, sup_if); _sink!(diag_out, :gam1, gam1_z); _sink!(diag_out, :delta, del_z)
        _sink!(diag_out, :cp, cp_z); _sink!(diag_out, :cs_tdc, cs_z); _sink!(diag_out, :a_if, a_if); _sink!(diag_out, :U_if, U_if)
        _sink!(diag_out, :has_g, Float64.(has_g)); _sink!(diag_out, :F_tdc, F_tdc)
    end
    R_tdc[1]  = wn[1]
    R_tdc[nb] = wn[nb]
    @inbounds for j in 2:nz
        R_tdc[j] = has_g[j] ? fb_smooth(wn[j], F_tdc[j], eps_if[j]) : wn[j]
    end
    tdc_gas_exchange!(Q_gas, wn, w_old, G_tdc, B_tdc, dt, tdc_par; Ptc = Ptθ, wθ)
    return nothing
end

"""Outward-accumulated H₂ column density `N_H2_col[k] = Σ_{m≥k} n_H2[m] Δr[m]` (live Dual partials unless `freeze_nonlocal`)."""
function _accum_h2_col!(N_H2_col::Vector{T}, rθ::Vector{T}, dθ::Vector{T}, xθ::Matrix{T},
                        X::Float64, freeze_nonlocal::Bool;
                        Y_nuc::Union{Nothing,AbstractMatrix} = nothing) where {T<:Real}
    nz = length(dθ)
    has_y = Y_nuc !== nothing && size(Y_nuc, 1) == NNUC_NS
    if freeze_nonlocal
        acc_f = 0.0
        @inbounds for k in nz:-1:1
            X_kf = has_y ? _hydrogen_fraction(value(Y_nuc[I_P,k]),value(Y_nuc[I_D,k])) : X
            nH2_k = 0.5 * (value(dθ[k]) * X_kf / M_H) * value(xθ[I_H2, k])
            acc_f += nH2_k * (value(rθ[k + 1]) - value(rθ[k]))
            N_H2_col[k] = T(acc_f)
        end
    else
        acc = zero(T)
        @inbounds for k in nz:-1:1
            X_k = has_y ? convert(T, _hydrogen_fraction(Y_nuc[I_P,k],Y_nuc[I_D,k])) : convert(T, X)
            nH2_k = 0.5 * (dθ[k] * X_k / M_H) * xθ[I_H2, k]
            acc += nH2_k * (rθ[k + 1] - rθ[k])
            N_H2_col[k] = acc
        end
    end
    return nothing
end

const _H2Sources = @NamedTuple{hm::Float64,ion::Float64,neutral::Float64,
                               electron::Float64,lw::Float64,hd::Float64}

# Only molecular rates assigned to the group have the form j(1 − E/Eeq).
# Carry their volume emission [erg cm⁻³ s⁻¹] and absorption [cm⁻¹] to
# the angular solver. A signed atomic net rate cannot serve as j.
@inline function _molecular_ir(T, sp, ne, E, b, analytic_h2, inc_D)
    j2 = analytic_h2 ? h2_emission_analytic(T, sp.nH, sp.nH2, sp.nHe, sp.nHp, ne) : zero(T)
    jd = inc_D ? hd_emission(T, sp.nH, sp.nHD) : zero(T)
    Eeq = A_RAD * T^4 * b
    balance = ir_balance(typeof(T), E, Eeq)
    j = j2 + jd
    α = pval(Eeq) > 0 ? j / (C_LIGHT * Eeq) : zero(j)
    # Preserve the energy equation's order of operations.
    return j2 * balance + jd * balance, (j, α)
end

@noinline function _eval_chem_rad_zone(::Type{S}, d_k::S, T_k::S, dr_k::S,
                             E_k::AbstractVector{S}, x_k::AbstractVector{S},
                             X_k::S, Y_k::S, N_H2_k::S,
                             NcH_k, NcHe1_k, NcHe2_k, cr_k, Y_nuc_k,
                             cfg::TitanConfig, inc_D::Bool,
                             ng::Int, ns::Int, ng_eff::Int, lrad::Bool, use_mg_opac::Bool,
                             edges_ev::Vector{Float64}, ot, pt, analytic_h2::Bool=true,
                             h2_sources=nothing, line_background=nothing) where {S<:Real}
    b_g    = Vector{S}(undef, ng_eff)
    E_col  = Vector{S}(undef, ng_eff)
    χ_col  = Vector{S}(undef, ng_eff)
    κP_c   = Vector{S}(undef, ng_eff)
    κE_c   = Vector{S}(undef, ng_eff)
    em_c   = Vector{S}(undef, ng_eff)
    sigS_c = Vector{S}(undef, ng_eff)
    planck_group_fracs!(b_g, T_k, ng_eff, edges_ev)
    if lrad
        @inbounds for g in 1:ng
            E_col[g] = E_k[g]
        end
    else
        E_col[1] = zero(S)
    end
    xHp_k   = x_k[I_HP]
    xH2_k   = x_k[I_H2]
    xHep_k  = x_k[I_HEP]
    xHepp_k = x_k[I_HEPP]
    xDp_k   = inc_D ? x_k[I_DP] : zero(S)
    xHD_k   = inc_D ? x_k[I_HD] : zero(S)

    _, _, doh_k, _ = _chem_comp_from_nuc(S, d_k, cfg, Y_nuc_k)
    sp = species_densities(d_k, X_k, Y_k, xHp_k, xH2_k, xHep_k, xHepp_k;
                           xDp = xDp_k, xHD = xHD_k, include_D = inc_D, d_over_h = doh_k)
    mcomp = _coupled_metal_comp(d_k, cfg, Y_nuc_k)
    if mcomp !== nothing
        hi = metal_ions_fixed_hhe(d_k, T_k, sp.nH2, sp.nH, sp.nHp, sp.nHe, sp.nHep, sp.nHepp, sp.ne, mcomp;
                                  par = eos_parameters(cfg.microphysics), mode = cfg.microphysics.metal_eos_mode)
        ne_tot = sp.ne + hi.ne_I
        n_I_op = hi.n_I
        n_z2_I = (pval(hi.n_I_ion) > 1.0e-100 && pval(hi.S53_I) > 1.0e-100) ?
                 ((hi.S53_I^1.2) / (hi.n_I_ion^0.2)) : zero(S)
    else
        hi = empty_heavy_ions(S)
        ne_tot = sp.ne
        n_I_op = zero(S)
        n_z2_I = zero(S)
    end
    E_rhs  = lrad ? E_col : S[]
    pt_rhs = lrad ? pt : nothing
    cr_S   = (cr_k !== nothing && !(S === Float64)) ? _lift_const_if_f64(S, cr_k) : cr_k
    rhs = primordial_rhs(d_k, T_k, xHp_k, xH2_k, xHep_k, xHepp_k,
                         E_rhs, b_g, pt_rhs;
                         X = X_k, Y = Y_k, d_over_h = doh_k, hi = hi, par = eos_parameters(cfg.microphysics),
                         xDp = xDp_k, xHD = xHD_k, include_D = inc_D,
                         N_H2_col = N_H2_k, dr = dr_k,
                         N_col_H = NcH_k, N_col_He1 = NcHe1_k, N_col_He2 = NcHe2_k,
                         cr_trip = cr_S, h2_sources)
    dx_out = Vector{S}(undef, ns)
    dx_out[I_HP]   = rhs.dx_Hp
    dx_out[I_H2]   = rhs.dx_H2
    dx_out[I_HEP]  = rhs.dx_Hep
    dx_out[I_HEPP] = rhs.dx_Hepp
    if inc_D
        dx_out[I_DP] = rhs.dx_Dp
        dx_out[I_HD] = rhs.dx_HD
    end
    if use_mg_opac
        eval_multigroup_opacity!(χ_col, κP_c, κE_c, em_c,
                                 d_k, T_k, E_col, b_g,
                                 sp.nH, sp.nHp, sp.nH2, sp.nHe, sp.nHep, sp.nHepp,
                                 ne_tot, rhs.nHm, ot;
                                 X = X_k, Y = Y_k, n_I = n_I_op, n_z2_I = n_z2_I, par = eos_parameters(cfg.microphysics),
                                 N_H2_col = N_H2_k,
                                 lnK_Hm1 = rhs.lnK_Hm1,
                                 cr_trip = rhs.cr_trip,
                                 sig_s_out = sigS_c, line_background)
    end
    E_ir = lrad ? E_col[pt.g_ir] : zero(S); b_ir = b_g[pt.g_ir]
    # Explicit transfer has its own escape channel in the thermal row.
    # HD and atomic emission still exchange with the multigroup field.
    Λ_ir, mol = _molecular_ir(T_k, sp, ne_tot, E_ir, b_ir, analytic_h2, inc_D)
    Λ_out = zeros(S, ng_eff)
    Λ_out[pt.g_ir] += Λ_ir
    cr_t = rhs.cr_trip
    if lrad
        @inbounds for g in 1:ng_eff
            Λ_out[g] += cr_t.H.Λ_bb_g[g] + cr_t.He1.Λ_bb_g[g] + cr_t.He2.Λ_bb_g[g]
        end
    else
        Λ_out[1] += cr_t.H.Λ_bb_tot + cr_t.He1.Λ_bb_tot + cr_t.He2.Λ_bb_tot +
                    cr_t.H.Λ_rec + cr_t.He1.Λ_rec + cr_t.He2.Λ_rec
    end
    return (dx_out, Λ_out, sp.nH, χ_col, κP_c, κE_c, em_c, sigS_c,
            Float64(pval(sp.nH_tot)), Float64(pval(ne_tot)), Float64(pval(rhs.nHm)), mol)
end

@inline _lift_const_if_f64(::Type{S}, ::Nothing) where {S} = nothing
@inline _lift_const_if_f64(::Type{S}, cr::Union{CRTripletSummary{Float64},CRTripletResult{Float64}}) where {S} = _lift_const(S, cr)
@inline _lift_const_if_f64(::Type{S}, cr) where {S} = cr

@inline _proj_cr_sub(::Type{Dsub}, ::Nothing, ::NTuple{K,Int}) where {Dsub,K} = nothing
@inline _proj_cr_sub(::Type{Dsub}, cr::Union{CRTripletSummary{Float64},CRTripletResult{Float64}}, ::NTuple{K,Int}) where {Dsub,K} = _lift_const(Dsub, cr)
@inline _proj_cr_sub(::Type{Dsub}, cr, lanes::NTuple{K,Int}) where {Dsub,K} = _proj_any(Dsub, cr, lanes)

@inline _cr_lane_mask(::Union{Nothing,CRTripletSummary{Float64},CRTripletResult{Float64}})::UInt64 = UInt64(0)
@inline _cr_lane_mask(cr)::UInt64 = _lane_mask(cr)

@noinline function _eval_chem_rad_zone_sub(::Type{T}, ::Val{K}, mask::UInt64,
                                 d_k::T, T_k::T, dr_k::T, E_k, x_k, X_k::T, Y_k::T, N_H2_k::T,
                                 NcH_k, NcHe1_k, NcHe2_k, cr_k, Y_nuc_k,
                                 cfg::TitanConfig, inc_D::Bool,
                                 ng::Int, ns::Int, ng_eff::Int, lrad::Bool, use_mg_opac::Bool,
                                 edges_ev::Vector{Float64}, ot, pt, analytic_h2::Bool) where {Tag,C,T<:ForwardDiff.Dual{Tag,Float64,C},K}
    Dsub = ForwardDiff.Dual{_MicroTag,Float64,K}
    lanes, inv_map = _build_lane_maps(mask, Val(C), Val(K))
    cr_sub = _proj_cr_sub(Dsub, cr_k, lanes)
    Y_sub = (Y_nuc_k === nothing || isempty(Y_nuc_k)) ? nothing : _proj_any(Dsub, Y_nuc_k, lanes)
    res = _eval_chem_rad_zone(
        Dsub, _proj_dual(Dsub, d_k, lanes), _proj_dual(Dsub, T_k, lanes), _proj_dual(Dsub, dr_k, lanes),
        _proj_any(Dsub, E_k, lanes), _proj_any(Dsub, x_k, lanes),
        _proj_dual(Dsub, X_k, lanes), _proj_dual(Dsub, Y_k, lanes), _proj_dual(Dsub, N_H2_k, lanes),
        _proj_any(Dsub, NcH_k, lanes), _proj_any(Dsub, NcHe1_k, lanes), _proj_any(Dsub, NcHe2_k, lanes),
        cr_sub, Y_sub, cfg, inc_D, ng, ns, ng_eff, lrad, use_mg_opac, edges_ev, ot, pt, analytic_h2
    )
    dx_s, Λ_s, nH_s, χ_s, κP_s, κE_s, em_s, sigS_s, nHt_f, ne_f, nHm_f, mol = res
    return (_scat_any(T, dx_s, inv_map), _scat_any(T, Λ_s, inv_map), _scat_dual(T, nH_s, inv_map),
            use_mg_opac ? _scat_any(T, χ_s, inv_map) : Vector{T}(undef, 0),
            use_mg_opac ? _scat_any(T, κP_s, inv_map) : Vector{T}(undef, 0),
            use_mg_opac ? _scat_any(T, κE_s, inv_map) : Vector{T}(undef, 0),
            use_mg_opac ? _scat_any(T, em_s, inv_map) : Vector{T}(undef, 0),
            use_mg_opac ? _scat_any(T, sigS_s, inv_map) : Vector{T}(undef, 0),
            nHt_f, ne_f, nHm_f, _scat_any(T, mol, inv_map))
end

@noinline function _eval_chem_rad_block!(dx_dt::Matrix{T}, Λ_line::Matrix{T}, nH_z::Vector{T},
                                         N_H2_col::Vector{T},
                                         chi_m::Matrix{T}, kap_P::Matrix{T}, kap_E::Matrix{T},
                                         emiss::Matrix{T}, sig_s_m::Matrix{T}, mol_ir::Vector{NTuple{2,T}},
                                         X_z::Vector{T}, Y_z::Vector{T},
                                         rθ::Vector{T}, dθ::Vector{T}, Tθ::Vector{T},
                                         Eθ::Matrix{T}, xθ::Matrix{T},
                                         cfg::TitanConfig, ng::Int, ns::Int, lrad::Bool;
                                         Yθ::Union{Nothing,AbstractMatrix} = nothing,
                                         analytic_h2::Bool = true,
                                         freeze_nonlocal::Bool = false,
                                         cr_trips_in = nothing,
                                         N_col_H::Union{Nothing,Vector{T}} = nothing,
                                         N_col_He1::Union{Nothing,Vector{T}} = nothing,
                                         N_col_He2::Union{Nothing,Vector{T}} = nothing,
                                         lcache::Union{Nothing,LRespCache} = nothing,
                                         diag_out::Union{Nothing,AbstractDict{Symbol,Any}} = nothing) where {T<:Real}
    nz = length(dθ)
    # Only materialize the breakdown for diagnostic value evaluations.
    # Each shell owns a separate slot, including in threaded runs.
    sources = diag_out !== nothing && T === Float64 ? Vector{_H2Sources}(undef,nz) : nothing
    nHm_s = diag_out === nothing ? nothing : zeros(Float64, nz)    # sink arrays (write-only)
    nHt_s = diag_out === nothing ? nothing : zeros(Float64, nz)
    ne_s  = diag_out === nothing ? nothing : zeros(Float64, nz)
    inc_D = cfg.microphysics.include_deuterium && ns >= 6
    ot = get_opacity_table(max(ng, 1), cfg.radiation.edges_ev, cfg.microphysics.cia_tables_sha256)
    background = sources !== nothing && ot.cia !== nothing ?
        (Matrix{Float64}(undef,ng,nz),Matrix{Float64}(undef,ng,nz)) : nothing
    pt = ot.pt
    use_mg_opac = lrad && (cfg.microphysics.opacity == :multigroup_primordial)
    ng_eff = max(ng, 1)
    edges_ev = cfg.radiation.edges_ev
    has_y = Yθ !== nothing && size(Yθ, 1) == NNUC_NS

    titan_pfor(nz) do k
        dr_k    = rθ[k + 1] - rθ[k]
        E_k     = view(Eθ, :, k)
        x_k     = view(xθ, :, k)
        Y_nuc_k = has_y ? view(Yθ, :, k) : nothing
        cr_k    = cr_trips_in === nothing ? nothing : cr_trips_in[k]
        NcH_k   = N_col_H   === nothing ? nothing : N_col_H[k]
        NcHe1_k = N_col_He1 === nothing ? nothing : N_col_He1[k]
        NcHe2_k = N_col_He2 === nothing ? nothing : N_col_He2[k]

        if (T <: ForwardDiff.Dual) && (ForwardDiff.valtype(T) === Float64) && (ForwardDiff.npartials(T) <= 64)
            mask = _lane_mask(dθ[k]) | _lane_mask(Tθ[k]) | _lane_mask(dr_k) |
                   _lane_mask(N_H2_col[k]) | _lane_mask(X_z[k]) | _lane_mask(Y_z[k]) |
                   _ynuc_chem_lane_mask(Y_nuc_k, cfg) |
                   (lrad ? _lane_mask(E_k) : UInt64(0)) | _lane_mask(x_k) |
                   _lane_mask(NcH_k) | _lane_mask(NcHe1_k) | _lane_mask(NcHe2_k) |
                   _cr_lane_mask(cr_k)
            n_act = count_ones(mask)
            if n_act == 0
                ent = lcache === nothing ? nothing : lcache.entries[k]
                ckey = _get_key_buf()
                _key_push!(ckey,analytic_h2)
                _key_push!(ckey, dθ[k]); _key_push!(ckey, Tθ[k]); _key_push!(ckey, dr_k)
                _key_push!(ckey, N_H2_col[k]); _key_push!(ckey, X_z[k]); _key_push!(ckey, Y_z[k])
                _key_push!(ckey, Y_nuc_k)
                lrad && _key_push!(ckey, E_k); _key_push!(ckey, x_k)
                _key_push!(ckey, NcH_k); _key_push!(ckey, NcHe1_k); _key_push!(ckey, NcHe2_k)
                hit = (ent !== nothing && ent.chem_owner === cfg && ent.chem_key == ckey && ent.chem_val !== nothing)
                cval = if hit
                    ent.chem_val::Tuple{Vector{Float64},Vector{Float64},Float64,Vector{Float64},Vector{Float64},Vector{Float64},Vector{Float64},Vector{Float64},Float64,Float64,Float64,NTuple{2,Float64}}
                else
                    ckey_saved = ent === nothing ? ckey : copy(ckey)
                    cr_f = cr_k === nothing ? nothing : _strip_dual(cr_k)
                    Ef = lrad ? Float64[pval(z) for z in E_k] : Float64[]
                    xf = Float64[pval(z) for z in x_k]
                    Yf = Y_nuc_k === nothing ? nothing : Float64[pval(z) for z in Y_nuc_k]
                    cv = _eval_chem_rad_zone(
                        Float64, Float64(pval(dθ[k])), Float64(pval(Tθ[k])), Float64(pval(dr_k)),
                        Ef, xf, Float64(pval(X_z[k])), Float64(pval(Y_z[k])), Float64(pval(N_H2_col[k])),
                        NcH_k === nothing ? nothing : Float64(pval(NcH_k)),
                        NcHe1_k === nothing ? nothing : Float64(pval(NcHe1_k)),
                        NcHe2_k === nothing ? nothing : Float64(pval(NcHe2_k)),
                        cr_f, Yf, cfg, inc_D, ng, ns, ng_eff, lrad, use_mg_opac, edges_ev, ot, pt, analytic_h2
                    )
                    if ent !== nothing && all(isfinite, cv[1]) && all(isfinite, cv[2]) && all(isfinite, last(cv)) && (!use_mg_opac || all(isfinite, cv[4]))
                        ent.chem_key = ckey_saved; ent.chem_owner = cfg; ent.chem_val = cv
                    end
                    cv
                end
                dx_f, Λ_f, nH_f, χ_f, κP_f, κE_f, em_f, sigS_f, nHt_f, ne_f, nHm_f, mol = cval
                mol_ir[k] = mol
                @inbounds for s in 1:ns; dx_dt[s, k] = convert(T, dx_f[s]); end
                @inbounds for g in 1:ng_eff; Λ_line[g, k] = convert(T, Λ_f[g]); end
                nH_z[k] = convert(T, nH_f)
                if use_mg_opac
                    @inbounds for g in 1:ng
                        chi_m[g, k] = convert(T, χ_f[g]); kap_P[g, k] = convert(T, κP_f[g])
                        kap_E[g, k] = convert(T, κE_f[g]); emiss[g, k] = convert(T, em_f[g])
                        sig_s_m[g, k] = convert(T, sigS_f[g])
                    end
                end
                if nHm_s !== nothing
                    nHt_s[k] = nHt_f; ne_s[k] = ne_f; nHm_s[k] = nHm_f
                end
                return nothing
            elseif ForwardDiff.npartials(T) == 1 || n_act == 1
                if T === _NKJvDual
                    res = _eval_chem_rad_zone(_NKJvDual, dθ[k], Tθ[k], dr_k, E_k, x_k, X_z[k], Y_z[k], N_H2_col[k],
                                              NcH_k, NcHe1_k, NcHe2_k, cr_k, Y_nuc_k, cfg, inc_D, ng, ns, ng_eff, lrad, use_mg_opac, edges_ev, ot, pt, analytic_h2)
                else
                    res = _eval_chem_rad_zone_sub(T, Val(1), mask, dθ[k], Tθ[k], dr_k, E_k, x_k, X_z[k], Y_z[k], N_H2_col[k],
                                                  NcH_k, NcHe1_k, NcHe2_k, cr_k, Y_nuc_k, cfg, inc_D, ng, ns, ng_eff, lrad, use_mg_opac, edges_ev, ot, pt, analytic_h2)
                end
            elseif n_act <= 8
                res = _eval_chem_rad_zone_sub(T, Val(8), mask, dθ[k], Tθ[k], dr_k, E_k, x_k, X_z[k], Y_z[k], N_H2_col[k],
                                              NcH_k, NcHe1_k, NcHe2_k, cr_k, Y_nuc_k, cfg, inc_D, ng, ns, ng_eff, lrad, use_mg_opac, edges_ev, ot, pt, analytic_h2)
            elseif n_act <= 18
                res = _eval_chem_rad_zone_sub(T, Val(18), mask, dθ[k], Tθ[k], dr_k, E_k, x_k, X_z[k], Y_z[k], N_H2_col[k],
                                              NcH_k, NcHe1_k, NcHe2_k, cr_k, Y_nuc_k, cfg, inc_D, ng, ns, ng_eff, lrad, use_mg_opac, edges_ev, ot, pt, analytic_h2)
            else
                rem_mask = mask
                sub1 = _peel_submask(rem_mask, 18)
                rem_mask ⊻= sub1
                dxa, Λa, nHa, χa, κPa, κEa, ema, sigSa, nHt_a, ne_a, nHm_a, mola = _eval_chem_rad_zone_sub(
                    T, Val(18), sub1, dθ[k], Tθ[k], dr_k, E_k, x_k, X_z[k], Y_z[k], N_H2_col[k],
                    NcH_k, NcHe1_k, NcHe2_k, cr_k, Y_nuc_k, cfg, inc_D, ng, ns, ng_eff, lrad, use_mg_opac, edges_ev, ot, pt, analytic_h2)
                while rem_mask != UInt64(0)
                    sub = _peel_submask(rem_mask, 18)
                    rem_mask ⊻= sub
                    dxb, Λb, nHb, χb, κPb, κEb, emb, sigSb, _, _, _, molb = _eval_chem_rad_zone_sub(
                        T, Val(18), sub, dθ[k], Tθ[k], dr_k, E_k, x_k, X_z[k], Y_z[k], N_H2_col[k],
                        NcH_k, NcHe1_k, NcHe2_k, cr_k, Y_nuc_k, cfg, inc_D, ng, ns, ng_eff, lrad, use_mg_opac, edges_ev, ot, pt, analytic_h2)
                    dxa   = _merge_any_sub(dxa,   dxb,   sub)
                    Λa    = _merge_any_sub(Λa,    Λb,    sub)
                    nHa   = _merge_dual_sub(nHa,  nHb,   sub)
                    mola = (_merge_dual_sub(mola[1], molb[1], sub),
                            _merge_dual_sub(mola[2], molb[2], sub))
                    if use_mg_opac
                        χa    = _merge_any_sub(χa,    χb,    sub)
                        κPa   = _merge_any_sub(κPa,   κPb,   sub)
                        κEa   = _merge_any_sub(κEa,   κEb,   sub)
                        ema   = _merge_any_sub(ema,   emb,   sub)
                        sigSa = _merge_any_sub(sigSa, sigSb, sub)
                    end
                end
                res = (dxa, Λa, nHa, χa, κPa, κEa, ema, sigSa, nHt_a, ne_a, nHm_a, mola)
            end
        else
            res = _eval_chem_rad_zone(T, dθ[k], Tθ[k], dr_k, E_k, x_k, X_z[k], Y_z[k], N_H2_col[k],
                                      NcH_k, NcHe1_k, NcHe2_k, cr_k, Y_nuc_k, cfg, inc_D, ng, ns, ng_eff, lrad, use_mg_opac, edges_ev, ot, pt, analytic_h2,
                                      sources === nothing ? nothing : view(sources,k),
                                      background === nothing ? nothing : (view(background[1],:,k),view(background[2],:,k)))
        end
        dx_o, Λ_o, nH_o, χ_o, κP_o, κE_o, em_o, sigS_o, nHt_f, ne_f, nHm_f, mol = res
        mol_ir[k] = mol
        @inbounds for s in 1:ns; dx_dt[s, k] = dx_o[s]; end
        @inbounds for g in 1:ng_eff; Λ_line[g, k] = Λ_o[g]; end
        nH_z[k] = nH_o
        if use_mg_opac
            @inbounds for g in 1:ng
                chi_m[g, k] = χ_o[g]; kap_P[g, k] = κP_o[g]
                kap_E[g, k] = κE_o[g]; emiss[g, k] = em_o[g]
                sig_s_m[g, k] = sigS_o[g]
            end
        end
        if nHm_s !== nothing
            nHt_s[k] = nHt_f; ne_s[k] = ne_f; nHm_s[k] = nHm_f
        end
    end
    if diag_out !== nothing
        if sources !== nothing
            diag_out[:h2_sources] = sources
            if background !== nothing
                diag_out[:h2_background_kap],diag_out[:h2_background_emiss] = background
            end
            _sink!(diag_out,:dxH2_dt,view(dx_dt,I_H2,:))
        end
        _sink!(diag_out, :nHm, nHm_s); _sink!(diag_out, :nH_tot, nHt_s); _sink!(diag_out, :ne, ne_s)
    end
    return pt.g_ir
end

"""Precompute immutable primal `eos_lte_nuc` equilibrium & IFT LU per zone at `δ = 0` for `assemble_band!` / `gmres_solve!`."""
function precomp_nuc_eos(st::SimState, old::OldStageData, cfg::TitanConfig, θ::Float64)
    if cfg.microphysics.kinetics == :primordial_coupled
        # Coupled kinetics has no nuclear-EOS precompute; the per-iteration state is the exact memo of the
        # TDC linear-response base pass (see `LRespCache`), reused by residual!/jv_ad!/assemble_band!.
        return (cfg.convection.enabled && cfg.microphysics.eos != :ideal) ? LRespCache(st.nz) : nothing
    end
    if cfg.microphysics.eos != :free_energy || st.nnuc != NNUC_NS
        return nothing
    end
    nz = st.nz
    need_J = cfg.convection.enabled
    pre_n = Vector{EosLteNucPrecomp}(undef, nz)
    Ybuf = Vector{Float64}(undef, NNUC_NS)
    @inbounds for k in 1:nz
        for i in 1:NNUC_NS
            Ybuf[i] = st.Y_nuc[i, k] > 0.0 ? st.Y_nuc[i, k] : 1.0e-30
        end
        pre_n[k] = precomp_eos_lte_nuc(st.rho[k], st.T[k], Ybuf, NUC_ZZ, NUC_AA; with_derivs = (need_J && θ == 1.0))
    end
    if θ == 1.0
        return (pre_n, pre_n)
    end
    pre_θ = Vector{EosLteNucPrecomp}(undef, nz)
    @inbounds for k in 1:nz
        ρθ = θ * st.rho[k] + (1.0 - θ) * old.rho[k]
        Tθ = θ * st.T[k]   + (1.0 - θ) * old.T[k]
        for i in 1:NNUC_NS
            yn = st.Y_nuc[i, k] > 0.0 ? st.Y_nuc[i, k] : 1.0e-30
            Ybuf[i] = θ * yn + (1.0 - θ) * old.Y_nuc[i, k]
        end
        pre_θ[k] = precomp_eos_lte_nuc(ρθ, Tθ, Ybuf, NUC_ZZ, NUC_AA; with_derivs = need_J)
    end
    return (pre_n, pre_θ)
end

# Diagnostic output sink (explorer frame recorder): `nothing` by default; with a `Dict{Symbol,Any}` it receives Float64 copies of
# locals that the residual computes anyway.  Write-only: no value of the residual depends on it.
@inline _sink!(::Nothing, ::Symbol, A) = nothing
@inline function _sink!(d::AbstractDict, key::Symbol, A)
    d[key] = A isa AbstractArray ? Float64.(pval.(A)) : Float64(pval(A))
    return nothing
end

struct _ResidWS{T}
    rn::Vector{T}; mn::Vector{T}; un::Vector{T}; wn::Vector{T}
    dn::Vector{T}; Tn::Vector{T}
    En::Matrix{T}; Fn::Matrix{T}; xn::Matrix{T}; Yn::Matrix{T}
    E_lo::Matrix{Float64}
    rho_lo::Vector{Float64}
    rθ::Vector{T}; uθ::Vector{T}; mθ::Vector{T}; wθ::Vector{T}
    Aθ::Vector{T}; ug::Vector{T}; ur::Vector{T}
    dVn::Vector{T}; dVθ::Vector{T}; dmn::Vector{T}; dmθ::Vector{T}
    rcθ::Vector{T}; Azθ::Vector{T}; dθ::Vector{T}; Tθ::Vector{T}
    Eθ::Matrix{T}; xθ::Matrix{T}; Yθ::Matrix{T}
    pn::Vector{T}; en::Vector{T}; pθ::Vector{T}; eθ::Vector{T}
    csθ::Vector{T}; Ptθ::Vector{T}
    cr_trips::Vector{Union{Nothing,CRTripletSummary{T},CRTripletSummary{Float64}}}
    cr_trips_full::Vector{Union{Nothing,CRTripletResult{T},CRTripletResult{Float64}}}
    cr_bufs::Vector{Vector{T}}
    N_col_H_n::Vector{T}; N_col_He1_n::Vector{T}; N_col_He2_n::Vector{T}
    N_col_H_θ::Vector{T}; N_col_He1_θ::Vector{T}; N_col_He2_θ::Vector{T}
    N_out_H_θ::Vector{T}; N_out_He1_θ::Vector{T}; N_out_He2_θ::Vector{T}
    N_H2_col::Vector{T}
    qf_av::Vector{T}; r3z::Vector{T}; av_heat::Vector{T}
    dmdt::Vector{T}; e_face::Vector{T}; dm_z::Vector{T}; u_z::Vector{T}
    Fθ::Matrix{T}; chi_m::Matrix{T}; kap_P::Matrix{T}; kap_E::Matrix{T}
    emiss::Matrix{T}; sig_s_m::Matrix{T}; mol_ir::Vector{NTuple{2,T}}
    kcond::Vector{T}; X_z::Vector{T}; Y_z::Vector{T}
    f_edd::Matrix{T}; h_edd::Matrix{T}; avchi::Matrix{T}; chi_mom::Matrix{T}; g_out::Vector{T}
    dx_dt::Matrix{T}; Λ_line::Matrix{T}; nH_z::Vector{T}
    Ydot_z::Matrix{T}; eps_n_z::Vector{T}
    F_conv::Vector{T}; Q_gas::Vector{T}; R_tdc::Vector{T}; D_if::Vector{T}; C_mix::Vector{T}; F_cond::Vector{T}
    gam1_z::Vector{T}; del_z::Vector{T}; cp_z::Vector{T}; Pambient_z::Vector{T}; cs_z::Vector{T}; kap_z::Vector{T}
    ell_z::Vector{T}; dVdt_tdc::Vector{T}
    a_if::Vector{T}; U_if::Vector{T}; sup_if::Vector{T}; ell_if::Vector{T}; eps_if::Vector{T}; inv_cs2_if::Vector{T}; vflow_if::Vector{T}; F_tdc::Vector{T}
    has_g_tdc::Vector{Bool}
    row_z::Vector{T}; row_f1::Vector{T}; row_f2::Vector{T}
    p_eos_θ::Vector{T}; u_eos_θ::Vector{T}
    w_uv_f::Vector{T}; h_cone_c_f::Vector{T}; tau_cin_buf::Vector{T}; tau_cin_f_buf::Vector{Float64}
    grav_gap::Vector{T}; grav_left::Vector{T}
    E_adv_m::Matrix{T}; work_m::Matrix{T}; tau0_m1_m::Matrix{T}; rsrc2_m1_m::Matrix{T}
    xf_m::Matrix{T}; Yf_bal::Matrix{T}
end

function _ResidWS(::Type{T}, nz::Int, ng::Int, ns::Int, ny_eff::Int) where {T}
    nb = nz + 1
    CRSum  = Union{Nothing,CRTripletSummary{T},CRTripletSummary{Float64}}
    CRFull = Union{Nothing,CRTripletResult{T},CRTripletResult{Float64}}
    return _ResidWS{T}(
        Vector{T}(undef, nb), Vector{T}(undef, nb), Vector{T}(undef, nb), Vector{T}(undef, nb),
        Vector{T}(undef, nz), Vector{T}(undef, nz),
        Matrix{T}(undef, ng, nz), Matrix{T}(undef, ng, nb), Matrix{T}(undef, ns, nz), Matrix{T}(undef, ny_eff, nz),
        Matrix{Float64}(undef, ng, nz), Vector{Float64}(undef,nz),
        Vector{T}(undef, nb), Vector{T}(undef, nb), Vector{T}(undef, nb), Vector{T}(undef, nb),
        Vector{T}(undef, nb), Vector{T}(undef, nb), Vector{T}(undef, nb),
        Vector{T}(undef, nz), Vector{T}(undef, nz), Vector{T}(undef, nz), Vector{T}(undef, nz),
        Vector{T}(undef, nz), Vector{T}(undef, nz), Vector{T}(undef, nz), Vector{T}(undef, nz),
        Matrix{T}(undef, ng, nz), Matrix{T}(undef, ns, nz), Matrix{T}(undef, ny_eff, nz),
        Vector{T}(undef, nz), Vector{T}(undef, nz), Vector{T}(undef, nz), Vector{T}(undef, nz),
        Vector{T}(undef, nz), Vector{T}(undef, nz),
        fill!(Vector{CRSum}(undef, nz), nothing),
        fill!(Vector{CRFull}(undef, ng > CR_SUMMARY_MAXG ? nz : 0), nothing),
        [Vector{T}(undef, CR_TRIPLET_SUM_LEN) for _ in 1:nz],
        Vector{T}(undef, nz), Vector{T}(undef, nz), Vector{T}(undef, nz),
        Vector{T}(undef, nz), Vector{T}(undef, nz), Vector{T}(undef, nz),
        Vector{T}(undef, nz), Vector{T}(undef, nz), Vector{T}(undef, nz),
        Vector{T}(undef, nz),
        Vector{T}(undef, nz), Vector{T}(undef, nz), Vector{T}(undef, nz),
        Vector{T}(undef, nb), Vector{T}(undef, nb), Vector{T}(undef, nz), Vector{T}(undef, nz),
        Matrix{T}(undef, ng, nb), Matrix{T}(undef, ng, nz), Matrix{T}(undef, ng, nz), Matrix{T}(undef, ng, nz),
        Matrix{T}(undef, ng, nz), Matrix{T}(undef, ng, nz), Vector{NTuple{2,T}}(undef, nz),
        Vector{T}(undef, nz), Vector{T}(undef, nz), Vector{T}(undef, nz),
        Matrix{T}(undef, ng, nz), Matrix{T}(undef, ng, nb), Matrix{T}(undef, ng, nb), Matrix{T}(undef, ng, nb), Vector{T}(undef, ng),
        Matrix{T}(undef, ns, nz), Matrix{T}(undef, max(ng, 1), nz), Vector{T}(undef, nz),
        Matrix{T}(undef, ny_eff, nz), Vector{T}(undef, nz),
        Vector{T}(undef, nb), Vector{T}(undef, nz), Vector{T}(undef, nb), Vector{T}(undef, nb), Vector{T}(undef, nb), Vector{T}(undef, nb),
        Vector{T}(undef, nz), Vector{T}(undef, nz), Vector{T}(undef, nz), Vector{T}(undef, nz), Vector{T}(undef, nz), Vector{T}(undef, nz),
        Vector{T}(undef, nz), Vector{T}(undef, nz),
        Vector{T}(undef, nb), Vector{T}(undef, nb), Vector{T}(undef, nb), Vector{T}(undef, nb), Vector{T}(undef, nb), Vector{T}(undef, nb), Vector{T}(undef, nb), Vector{T}(undef, nb),
        Vector{Bool}(undef, nb),
        Vector{T}(undef, nz), Vector{T}(undef, nb), Vector{T}(undef, nb),
        Vector{T}(undef, nz), Vector{T}(undef, nz),
        Vector{T}(undef, nb), Vector{T}(undef, nb), Vector{T}(undef, nb), Vector{Float64}(undef, nb),
        Vector{T}(undef, nb), Vector{T}(undef, nb),
        Matrix{T}(undef, ng, nb), Matrix{T}(undef, ng, nb), Matrix{T}(undef, ng, nb), Matrix{T}(undef, ng, nb),
        Matrix{T}(undef, ns, nb), Matrix{T}(undef, ny_eff, nb),
    )
end

const _SLOT_RESID_WS = [Dict{Tuple{DataType,Int,Int,Int,Int},Any}() for _ in 1:TITAN_MAX_SLOTS]

function _resid_ws(::Type{T}, nz::Int, ng::Int, ns::Int, ny_eff::Int) where {T}
    s = titan_slot()
    d = s > 0 ? (@inbounds _SLOT_RESID_WS[s]) :
        get!(() -> Dict{Tuple{DataType,Int,Int,Int,Int},Any}(), task_local_storage(), :titan_resid_ws)::Dict{Tuple{DataType,Int,Int,Int,Int},Any}
    key = (T, nz, ng, ns, ny_eff)
    ws = get(d, key, nothing)
    if ws === nothing
        ws = _ResidWS(T, nz, ng, ns, ny_eff)
        d[key] = ws
    end
    return ws::_ResidWS{T}
end

# Same composition convention at the transfer call and at Newton iterates.
function _line_colliders(cfg,ρ,x,Y)
    X,He,doh,_ = _chem_comp_from_nuc(typeof(ρ),ρ,cfg,Y)
    D = cfg.microphysics.include_deuterium && length(x) >= 6
    species_densities(ρ,X,He,x[I_HP],x[I_H2],x[I_HEP],x[I_HEPP];
        xDp=D ? x[I_DP] : zero(ρ),xHD=D ? x[I_HD] : zero(ρ),include_D=D,d_over_h=doh)
end

function _line_losses(stage::H2Stage,cfg,ρ,T,x,Y)
    map(eachindex(ρ)) do k
        s = _line_colliders(cfg,ρ[k],view(x,:,k),view(Y,:,k))
        material_cooling!(stage,k,ρ[k],T[k],s.nH,s.nH2,s.nHe,s.nHp)
    end
end
