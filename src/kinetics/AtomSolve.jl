"""
    solve_atom_qss(cr::CRAtom, T, ne, n_bound, n_ion, E_g, r_sc_g, inv_norm_g;
                   N_col=zero(T), nc=zero(T), α3=1.0, dmu_nonub=zero(T))

Solve the Bates–Kingston–McWhirter (1962) collisional–radiative excited-state QSS system
for `cr::CRAtom` with analytical IFT `ForwardDiff.Dual` support. Works identically for
multigroup (`cr.ng ≥ 1`) and radiation-free (`cr.ng == 0`) configurations with zero
`caseB` or fallback switches:
- All ground-state resonance/Lyman lines (`l == 1`) receive their derived single-flight
  escape probability `β(τ_{1u})` from `N_col` (`N_col = 0` → optically thin Case A;
  large `N_col` → optically thick Case B).
- Radiative recombination into Rydberg shells `n = nmax+1 .. 500` cascades into the top
  resolved shell with exact Milne LTE detailed balance.

Returns a NamedTuple with:
- `n_lev::Vector{S}`, `n_tail::S`: level populations `1..N` and Rydberg tail `n > nmax` [cm⁻³]
- `S_CR, α_CR_ne, S_eff, α_eff_ne, net_ion`: effective CR ionization/recombination rates
- `Γ_1, α_tot, α_B`: ground-state photoionization [s⁻¹], total recombination [cm³ s⁻¹], and
  excited-shell (`n ≥ 2`) Case-B recombination [cm³ s⁻¹]
- `Λ_bb_g::Vector{S}`, `Λ_bb_tot::S`: per-group (`length = cr.ng`) and total net bound–bound + 2γ cooling [erg cm⁻³ s⁻¹]
- `α_bf_net_g::Vector{S}`, `α_E_sp_g::Vector{S}`: per-group bound–free net absorption [cm⁻¹] & spontaneous emissivity [erg cm⁻³ s⁻¹]
- `E_exc::S`, `P_ub::S`, `u1, up, S1, Sp`: excitation energy, Potekhin pressure & QSS response vectors.
"""
struct CRAtomResult{S}
    n_lev::Vector{S}
    n_tail::S
    S_CR::S
    α_CR_ne::S
    S_eff::S
    α_eff_ne::S
    net_ion::S
    Γ_1::S
    α_tot::S
    α_B::S
    Λ_bb_g::Vector{S}
    Λ_bb_tot::S
    Λ_rec::S
    α_bf_net_g::Vector{S}
    α_E_sp_g::Vector{S}
    E_exc::S
    P_ub::S
    S1::S
    Sp::S
end

struct CRTripletResult{S}
    H::CRAtomResult{S}
    He1::CRAtomResult{S}
    He2::CRAtomResult{S}
    models::Tuple{CRAtom,CRAtom,CRAtom}
end

const CR_SUMMARY_NSH     = 16
const CR_SUMMARY_MAXG    = 8
const CR_ATOM_SUM_LEN    = 49   # 1..16: n_sh | 17..24: Λ_bb_g | 25..32: α_bf_net_g | 33..40: α_E_sp_g | 41..49: 9 scalars
const CR_TRIPLET_SUM_LEN = 3 * CR_ATOM_SUM_LEN

struct CRSliceView{S}
    buf::Vector{S}
    off::Int
end
@inline Base.getindex(v::CRSliceView, i::Int) = @inbounds v.buf[v.off + i]

"""
Zero-allocation flat-buffer view of an atom's hot-path CR summary (`off ∈ {0, 49, 98}` inside `CRTripletSummary.buf`),
avoiding both per-field heap `Vector` allocations and large by-value `NTuple{N, Dual{43}}` LLVM SROA register bloat.
"""
struct CRAtomSummary{S}
    buf::Vector{S}
    off::Int
end

@inline function Base.getproperty(a::CRAtomSummary{S}, sym::Symbol) where {S}
    buf = getfield(a, :buf)
    off = getfield(a, :off)
    sym === :buf        && return buf
    sym === :off        && return off
    sym === :n_sh       && return CRSliceView{S}(buf, off)
    sym === :Λ_bb_g     && return CRSliceView{S}(buf, off + 16)
    sym === :α_bf_net_g && return CRSliceView{S}(buf, off + 24)
    sym === :α_E_sp_g   && return CRSliceView{S}(buf, off + 32)
    sym === :S_eff      && return @inbounds buf[off + 41]
    sym === :α_eff_ne   && return @inbounds buf[off + 42]
    sym === :net_ion    && return @inbounds buf[off + 43]
    sym === :Γ_1        && return @inbounds buf[off + 44]
    sym === :α_tot      && return @inbounds buf[off + 45]
    sym === :Λ_bb_tot   && return @inbounds buf[off + 46]
    sym === :Λ_rec      && return @inbounds buf[off + 47]
    sym === :E_exc      && return @inbounds buf[off + 48]
    sym === :P_ub       && return @inbounds buf[off + 49]
    return getfield(a, sym)
end

struct CRTripletSummary{S}
    ng::Int
    buf::Vector{S}
    # Direct response at fixed populations for thermal corrections and
    # the energy remainder. AD still differentiates the full rate.
    line_slope::Union{Nothing,Vector{Float64}}
end
CRTripletSummary{S}(ng,buf) where {S} = CRTripletSummary{S}(ng,buf,nothing)

@inline function Base.getproperty(cr::CRTripletSummary{S}, sym::Symbol) where {S}
    sym === :ng  && return getfield(cr, :ng)
    sym === :buf && return getfield(cr, :buf)
    sym === :line_slope && return getfield(cr, :line_slope)
    buf = getfield(cr, :buf)
    sym === :H   && return CRAtomSummary{S}(buf, 0)
    sym === :He1 && return CRAtomSummary{S}(buf, CR_ATOM_SUM_LEN)
    sym === :He2 && return CRAtomSummary{S}(buf, 2 * CR_ATOM_SUM_LEN)
    return getfield(cr, sym)
end

const _CR_SUM_RING_SIZE = 16
mutable struct _CRSumRing{S}
    idx::Int
    bufs::Vector{Vector{S}}
end
_CRSumRing{S}() where {S} = _CRSumRing{S}(0, [Vector{S}(undef, CR_TRIPLET_SUM_LEN) for _ in 1:_CR_SUM_RING_SIZE])

const _SLOT_CR_SUM_RING = [Dict{DataType,Any}() for _ in 1:TITAN_MAX_SLOTS]

@inline _alloc_cr_sum_buf(::Type{Float64}) = Vector{Float64}(undef, CR_TRIPLET_SUM_LEN)
@inline function _alloc_cr_sum_buf(::Type{S}) where {S}
    s = titan_slot()
    d = s > 0 ? (@inbounds _SLOT_CR_SUM_RING[s]) :
        get!(() -> Dict{DataType,Any}(), task_local_storage(), :titan_cr_sum_ring)::Dict{DataType,Any}
    ring = get(d, S, nothing)
    if ring === nothing
        ring = _CRSumRing{S}()
        d[S] = ring
    end
    r = ring::_CRSumRing{S}
    nxt = (r.idx & (_CR_SUM_RING_SIZE - 1)) + 1
    r.idx = nxt
    return @inbounds r.bufs[nxt]
end

@inline function _write_const_atom_summary!(dest::Vector{S}, off::Int, v::S) where {S}
    @inbounds for i in 1:CR_ATOM_SUM_LEN
        dest[off + i] = v
    end
    return nothing
end

@inline function _write_lifted_atom_summary!(dest::Vector{S}, off::Int, src::Vector{Float64}, src_off::Int) where {S}
    @inbounds for i in 1:CR_ATOM_SUM_LEN
        dest[off + i] = convert(S, src[src_off + i])
    end
    return nothing
end

@inline function _pack_atom_summary!(dest::Vector{S}, off::Int, cr::CRAtom, n_lev::Vector{S},
                                     S_eff::S, α_eff_ne::S, net_ion::S, Γ_1::S, α_tot::S,
                                     Λ_bb_g::Vector{S}, Λ_bb_tot::S, Λ_rec::S,
                                     α_bf_net_g::Vector{S}, α_E_sp_g::Vector{S},
                                     E_exc::S, P_ub::S) where {S}
    z = zero(S)
    @inbounds for k in 1:CR_SUMMARY_NSH
        dest[off + k] = z
    end
    if cr.Z == 0
        @inbounds dest[off + 1] = n_lev[1]
        n2 = z
        @inbounds for i in 2:cr.N
            cr.shell_n[i] == 2 && (n2 += n_lev[i])
        end
        @inbounds dest[off + 2] = n2
    else
        @inbounds for i in 1:cr.N
            sn = cr.shell_n[i]
            sn <= CR_SUMMARY_NSH && (dest[off + sn] += n_lev[i])
        end
    end
    ng = length(Λ_bb_g)
    @inbounds for g in 1:CR_SUMMARY_MAXG
        dest[off + 16 + g] = g <= ng ? Λ_bb_g[g]     : z
        dest[off + 24 + g] = g <= ng ? α_bf_net_g[g] : z
        dest[off + 32 + g] = g <= ng ? α_E_sp_g[g]   : z
    end
    @inbounds begin
        dest[off + 41] = S_eff
        dest[off + 42] = α_eff_ne
        dest[off + 43] = net_ion
        dest[off + 44] = Γ_1
        dest[off + 45] = α_tot
        dest[off + 46] = Λ_bb_tot
        dest[off + 47] = Λ_rec
        dest[off + 48] = E_exc
        dest[off + 49] = P_ub
    end
    return nothing
end

@inline function _eos_tail_sums(cr::CRAtom, Ts::S, kT::S, ncs::S, α3::Float64) where {S}
    r_tail = zero(S); r_tail_E = zero(S); r_tail_v = zero(S)
    if !isempty(cr.eos_tail)
        inv_gtop = 1.0 / cr.g_top
        @inbounds for (Em, gm, vm) in cr.eos_tail
            arg = (Em - cr.E_top) / kT + ncs * α3 * (vm - cr.v_top)
            wt  = (gm * inv_gtop) * _exp_neg_safe(arg)
            r_tail   += wt
            r_tail_E += wt * Em
            r_tail_v += wt * vm
        end
    end
    return (r_tail, r_tail_E, r_tail_v)
end

@inline function _eos_tail_sums(cr::CRAtom, Ts::S, kT::S, ncs::S,
                                α3::Float64) where {Tag,V<:ForwardDiff.Dual,C,S<:ForwardDiff.Dual{Tag,V,C}}
    if !isempty(cr.eos_tail) && _is_vconst(Ts) && _is_vconst(ncs)
        S1   = ForwardDiff.Dual{Tag,Float64,C}
        Ts1  = _strip_v(S1, Ts)
        kT1  = K_BOLTZ * Ts1
        ncs1 = _strip_v(S1, ncs)
        rt1, rte1, rtv1 = _eos_tail_sums(cr, Ts1, kT1, ncs1, α3)
        return (_embed_v(S, rt1), _embed_v(S, rte1), _embed_v(S, rtv1))
    end
    r_tail = zero(S); r_tail_E = zero(S); r_tail_v = zero(S)
    if !isempty(cr.eos_tail)
        inv_gtop = 1.0 / cr.g_top
        @inbounds for (Em, gm, vm) in cr.eos_tail
            arg = (Em - cr.E_top) / kT + ncs * α3 * (vm - cr.v_top)
            wt  = (gm * inv_gtop) * _exp_neg_safe(arg)
            r_tail   += wt
            r_tail_E += wt * Em
            r_tail_v += wt * vm
        end
    end
    return (r_tail, r_tail_E, r_tail_v)
end

function _fill_bb_2ph_nested!(P::Matrix{S}, bl::Vector{S}, wdv::Vector{S}, cr::CRAtom, Ts::S, inv_kT::S, inv_sT::S,
                              Ncol::S,
                              r_sc_g::AbstractVector) where {Tag,V<:ForwardDiff.Dual,C,S<:ForwardDiff.Dual{Tag,V,C}}
    S1 = ForwardDiff.Dual{Tag,Float64,C}
    ng = cr.ng
    has_ncol = pval(Ncol) > 0.0
    vc_T     = _is_vconst(Ts)
    inv_kT1  = vc_T ? (one(S1) / (K_BOLTZ * _strip_v(S1, Ts))) : zero(S1)
    inv_kT_f = Float64(pval(inv_kT))
    pos_invT = isfinite(inv_kT_f) && inv_kT_f > 0.0
    oS = one(S)
    @inbounds for (kl, ln) in enumerate(cr.lines)
        use_res = ln.is_res && has_ncol
        b = use_res ? _voigt_beta(Ncol * (ln.sigma0_T1 * inv_sT), ln.av_T1 * inv_sT) : oS
        bl[kl] = b
        pval(b) > 0.0 || continue
        if ng > 0
            g = ln.g_line
            dE_lo = ln.ΔE - cr.lo_ev[g] * EV_ERG
            e_om = if pos_invT && (dE_lo * inv_kT_f >= 705.0)
                zero(S)
            elseif vc_T
                x1  = ln.ΔE * inv_kT1
                dx1 = dE_lo * inv_kT1
                om1 = pval(x1) > 35.0 ? one(S1) : -expm1(-x1)
                _embed_v(S, _exp_neg_safe(dx1) / om1)
            else
                x  = ln.ΔE * inv_kT
                dx = dE_lo * inv_kT
                om = pval(x) > 35.0 ? oS : -expm1(-x)
                _exp_neg_safe(dx) / om
            end
            nbar = r_sc_g[g] * e_om
            w_ul = wdv[ln.dv_idx]
            if use_res
                bA = b * ln.Aul
                P[ln.u, ln.l] += bA * (oS + nbar)
                P[ln.l, ln.u] += bA * ln.g_ratio * w_ul * nbar
            else
                P[ln.u, ln.l] += ln.Aul * (oS + nbar)
                P[ln.l, ln.u] += (ln.Aul * ln.g_ratio) * (w_ul * nbar)
            end
        else
            P[ln.u, ln.l] += use_res ? (b * ln.Aul) : convert(S, ln.Aul)
        end
    end
    @inbounds for tp in cr.twoph
        P[tp.u, tp.l] += tp.A2
        if ng > 0
            g = tp.g_mid
            rg = r_sc_g[g]
            if pval(rg) > 0.0
                dE2 = tp.ΔE - 2.0 * cr.lo_ev[g] * EV_ERG
                ex_dx2 = if pos_invT && (dE2 * inv_kT_f >= 705.0)
                    zero(S)
                elseif vc_T
                    _embed_v(S, _exp_neg_safe(dE2 * inv_kT1))
                else
                    _exp_neg_safe(dE2 * inv_kT)
                end
                w_ul = wdv[tp.dv_idx]
                P[tp.l, tp.u] += (tp.A2 * tp.g_ratio) * (w_ul * (rg * rg) * ex_dx2)
            end
        end
    end
    return nothing
end

function _solve_atom_vconst_noopac(cr::CRAtom, Ts::S, nes::S, nb::S, ni_::S,
                                   r_sc_g::AbstractVector, Ncol::S, ncs::S, α3::Float64,
                                   dm::S) where {Tag,V<:ForwardDiff.Dual,C,S<:ForwardDiff.Dual{Tag,V,C}}
    S1  = ForwardDiff.Dual{Tag,Float64,C}
    N   = cr.N
    ng  = cr.ng
    ws1 = _atom_ws(S1, N, ng)
    r1  = ws1.r_sc
    in1 = ws1.inv_norm
    @inbounds for g in 1:ng
        r1[g]  = _strip_v(S1, r_sc_g[g])
        in1[g] = zero(S1)
    end
    r = solve_atom_qss(cr, _strip_v(S1, Ts), _strip_v(S1, nes), _strip_v(S1, nb), _strip_v(S1, ni_),
                       ws1.empty_g, r1, in1;
                       N_col = _strip_v(S1, Ncol), nc = _strip_v(S1, ncs), α3 = α3,
                       dmu_nonub = _strip_v(S1, dm), need_opac = false)
    ws = _atom_ws(S, N, ng)
    nl = cr.Z == 1 ? ws.n_lev_a : ws.n_lev_b
    @inbounds for i in 1:N
        nl[i] = _embed_v(S, r.n_lev[i])
    end
    z = zero(S)
    return CRAtomResult{S}(nl, _embed_v(S, r.n_tail), _embed_v(S, r.S_CR), _embed_v(S, r.α_CR_ne),
                           _embed_v(S, r.S_eff), _embed_v(S, r.α_eff_ne), _embed_v(S, r.net_ion),
                           _embed_v(S, r.Γ_1), _embed_v(S, r.α_tot), _embed_v(S, r.α_B),
                           ws.empty_g, z, z, ws.empty_g, ws.empty_g,
                           _embed_v(S, r.E_exc), _embed_v(S, r.P_ub), _embed_v(S, r.S1), _embed_v(S, r.Sp))
end

function solve_atom_qss(cr::CRAtom, T, ne, n_bound, n_ion,
                        E_g::AbstractVector, r_sc_g::AbstractVector, inv_norm_g::AbstractVector;
                        N_col = zero(T), nc = zero(T), α3::Float64 = 1.0,
                        dmu_nonub = zero(T), need_opac::Bool = true)
    return _solve_atom_qss_impl(Val(false), nothing, 0, cr, T, ne, n_bound, n_ion, E_g, r_sc_g, inv_norm_g,
                                N_col, nc, α3, dmu_nonub, need_opac)
end

# Near detailed balance the subtraction can discard almost all of both
# rates. Round once after the products, retaining the original physical
# derivatives just as for the continuum source in ResidualAssembly.
const _LineWide = Base.TwicePrecision{Float64}
# All six MG6 bands (including He I 21.2 eV and He II 30.4/40.8/48.4 eV lines
# above 13.6 eV in T ~ 1.5e5..4e5 K stellar interiors). Near balance, bound-bound
# and two-photon lines lose net exchange if emission and absorption round separately.
const COMPENSATED_LINE_GROUPS = 1:6
@inline _line_primal(x::Float64,y) = Float64(y)
@inline _line_primal(x,y) = (x-pval(x))+Float64(y)

@inline function _single_power(E,norm,boltz,om,nu,nl,ratio,w,pref)
    o = _LineWide(E)*norm*boltz/om
    pref*(nu*(1.0+o)-_LineWide(nl)*ratio*w*o)
end

@inline function _double_power(E,norm,boltz,nu,nl,ratio,w,pref)
    r = _LineWide(E)*norm
    pref*(_LineWide(nu)-_LineWide(nl)*ratio*w*r*r*boltz)
end

function solve_atom_qss_summary!(dest_buf::Vector, dest_off::Int,
                                 cr::CRAtom, T, ne, n_bound, n_ion,
                                 E_g::AbstractVector, r_sc_g::AbstractVector, inv_norm_g::AbstractVector;
                                 N_col = zero(T), nc = zero(T), α3::Float64 = 1.0,
                                 dmu_nonub = zero(T), need_opac::Bool = true, line_slope = nothing,
                                 compensated_lines::Bool = false)
    line_slope === nothing || length(line_slope)==cr.ng || throw(DimensionMismatch("Atomic line slope"))
    return _solve_atom_qss_impl(Val(true), dest_buf, dest_off, cr, T, ne, n_bound, n_ion, E_g, r_sc_g, inv_norm_g,
                                N_col, nc, α3, dmu_nonub, need_opac, line_slope, compensated_lines)
end

function _solve_atom_qss_impl(::Val{Summary}, dest_buf, dest_off::Int,
                              cr::CRAtom, T, ne, n_bound, n_ion,
                              E_g::AbstractVector, r_sc_g::AbstractVector, inv_norm_g::AbstractVector,
                              N_col, nc, α3::Float64, dmu_nonub, need_opac::Bool, line_slope=nothing,
                              compensated_lines::Bool=false) where {Summary}
    S = promote_type(typeof(T), typeof(ne), typeof(n_bound), typeof(n_ion),
                     eltype(E_g), typeof(N_col), typeof(nc), typeof(dmu_nonub), Float64)
    N  = cr.N
    ng = cr.ng
    kT = K_BOLTZ * convert(S, T)
    Ts = convert(S, T)
    nes = convert(S, ne)
    ncs = convert(S, nc)
    nb  = convert(S, n_bound)
    ni_ = convert(S, n_ion)
    Ncol = convert(S, N_col)
    dm  = convert(S, dmu_nonub)

    # Outside the domain of the model (T not finite or not positive: the Boltzmann factors, the Voigt table index and the
    # radiation factors are undefined) the result is NaN throughout, the same outcome as a non-finite linear system.
    if !(isfinite(pval(Ts)) && pval(Ts) > 0.0)
        nn = _nan_of(S)
        if Summary
            _write_const_atom_summary!(dest_buf::Vector{S}, dest_off, nn)
            return nn
        end
        return CRAtomResult{S}(fill(nn, N), nn, nn, nn, nn, nn, nn, nn, nn, nn,
                               fill(nn, ng), nn, nn, fill(nn, ng), fill(nn, ng),
                               nn, nn, nn, nn)
    end

    # Zero-element fast path (e.g. pure-H Y=0 runs skip He I / He II cleanly with exact zero types!)
    if pval(nb) == 0.0 && pval(ni_) == 0.0
        z = zero(S)
        if Summary
            _write_const_atom_summary!(dest_buf::Vector{S}, dest_off, z)
            return z
        end
        if !need_opac
            wsz = _atom_ws(S, N, ng)
            nlz = cr.Z == 1 ? wsz.n_lev_a : wsz.n_lev_b
            fill!(nlz, z)
            return CRAtomResult{S}(nlz, z, z, z, z, z, z, z, z, z,
                                   wsz.empty_g, z, z, wsz.empty_g, wsz.empty_g,
                                   z, z, z, z)
        end
        return CRAtomResult{S}(zeros(S, N), z, z, z, z, z, z, z, z, z,
                               zeros(S, ng), z, z, zeros(S, ng), zeros(S, ng),
                               z, z, z, z)
    end

    # Exact zero-partial ForwardDiff.Dual fast path (skips Dual arithmetic on inactive zones in assemble_band!)
    if S <: ForwardDiff.Dual
        zpart = true
        for x in (Ts, nes, nb, ni_, Ncol, ncs, dm)
            if _hasder(x)
                zpart = false; break
            end
        end
        if zpart && ng > 0
            for g in 1:ng
                if _hasder(E_g[g]) || _hasder(r_sc_g[g]) || _hasder(inv_norm_g[g])
                    zpart = false; break
                end
            end
        end
        if zpart
            wsf  = _atom_ws(Float64, N, ng)
            r_f  = wsf.r_sc
            in_f = wsf.inv_norm
            E_f  = wsf.ef_buf
            @inbounds for g in 1:ng
                r_f[g]  = pval(r_sc_g[g])
                in_f[g] = pval(inv_norm_g[g])
                E_f[g]  = pval(E_g[g])
            end
            if Summary
                fbuf = wsf.out_sh
                n1f = _solve_atom_qss_impl(Val(true), fbuf, 0, cr, pval(Ts), pval(nes), pval(nb), pval(ni_), E_f, r_f, in_f,
                                           pval(Ncol), pval(ncs), α3, pval(dm), need_opac, line_slope, compensated_lines)
                _write_lifted_atom_summary!(dest_buf::Vector{S}, dest_off, fbuf, 0)
                return S(n1f)
            end
            rf = _solve_atom_qss_impl(Val(false), nothing, 0, cr, pval(Ts), pval(nes), pval(nb), pval(ni_), E_f, r_f, in_f,
                                      pval(Ncol), pval(ncs), α3, pval(dm), need_opac)
            if !need_opac
                wsz = _atom_ws(S, N, ng)
                nlz = cr.Z == 1 ? wsz.n_lev_a : wsz.n_lev_b
                @inbounds for i in 1:N
                    nlz[i] = S(rf.n_lev[i])
                end
                return CRAtomResult{S}(nlz, S(rf.n_tail), S(rf.S_CR), S(rf.α_CR_ne),
                                       S(rf.S_eff), S(rf.α_eff_ne), S(rf.net_ion), S(rf.Γ_1), S(rf.α_tot), S(rf.α_B),
                                       wsz.empty_g, S(rf.Λ_bb_tot), S(rf.Λ_rec),
                                       wsz.empty_g, wsz.empty_g,
                                       S(rf.E_exc), S(rf.P_ub), S(rf.S1), S(rf.Sp))
            end
            return CRAtomResult{S}(S.(rf.n_lev), S(rf.n_tail), S(rf.S_CR), S(rf.α_CR_ne),
                                   S(rf.S_eff), S(rf.α_eff_ne), S(rf.net_ion), S(rf.Γ_1), S(rf.α_tot), S(rf.α_B),
                                   S.(rf.Λ_bb_g), S(rf.Λ_bb_tot), S(rf.Λ_rec),
                                   S.(rf.α_bf_net_g), S.(rf.α_E_sp_g),
                                   S(rf.E_exc), S(rf.P_ub), S(rf.S1), S(rf.Sp))
        end
    end

    if !Summary && !need_opac && S <: ForwardDiff.Dual && ForwardDiff.valtype(S) <: ForwardDiff.Dual &&
       _is_vconst(Ts) && _is_vconst(nes) && _is_vconst(nb) && _is_vconst(ni_) &&
       _is_vconst(Ncol) && _is_vconst(ncs) && _is_vconst(dm) &&
       (ng == 0 || all(_is_vconst, r_sc_g))
        return _solve_atom_vconst_noopac(cr, Ts, nes, nb, ni_, r_sc_g, Ncol, ncs, α3, dm)
    end

    ws = _atom_ws(S, N, ng, cr.Z + 1)
    P = ws.P
    fill!(P, zero(S))

    # 1. Bound–bound radiative rates (all resonance/Lyman lines use derived Voigt β_V(τ_{1u}, a_v), exact LTE balance!)
    inv_kT = one(S) / kT
    inv_sT = one(S) / sqrt(Ts)
    has_ncol = pval(Ncol) > 0.0
    nlines = length(cr.lines)
    bl = ws.bl
    length(bl) < nlines && resize!(bl, nlines)
    nbar_line = ws.nbar_line
    (ng > 0 && length(nbar_line) < nlines) && resize!(nbar_line, nlines)
    is_nested = S <: ForwardDiff.Dual && ForwardDiff.valtype(S) <: ForwardDiff.Dual
    is_nested_noopac = !need_opac && is_nested
    has_dT = (S <: ForwardDiff.Dual) && _hasder(Ts)
    c_T, dT_val = is_nested ? (has_dT ? -1 : 0, 0.0) : _t_lane_info(Ts)

    # Fetch cached temperature-jet block (per-atom 2-way 2048-set `_Jet1` cache for `Float64` and all 1st-order `Dual`s)
    # and precompute deduplicated Potekhin excluded-volume factors once across lines, 2γ, and collisions.
    blk = if is_nested
        _t_block(ws, cr, has_dT ? _t_jet(S, pval(Ts)) : pval(Ts))
    else
        _t_block_j1(ws, cr, Float64(pval(Ts)))
    end
    wdv = _fill_potekhin_dv!(ws, cr, ncs, α3)

    if is_nested_noopac
        _fill_bb_2ph_nested!(P, bl, wdv, cr, Ts, inv_kT, inv_sT, Ncol, r_sc_g)
    else
        ng > 0 && _tb_lines!(blk, cr, blk.last_t1)
        @inbounds for (kl, ln) in enumerate(cr.lines)
            use_res = ln.is_res && has_ncol
            if use_res
                b = _voigt_beta(Ncol * (ln.sigma0_T1 * inv_sT), ln.av_T1 * inv_sT)
                bl[kl] = b
                pval(b) > 0.0 || continue
                bA = b * ln.Aul
                if ng > 0
                    g    = ln.g_line
                    nbar = _mul_lift_t1_fast(r_sc_g[g], blk.line_eom[kl], Ts, c_T, dT_val)
                    nbar_line[kl] = nbar
                    w_ul = wdv[ln.dv_idx]
                    P[ln.u, ln.l] += bA * (one(S) + nbar)
                    P[ln.l, ln.u] += bA * ln.g_ratio * w_ul * nbar
                else
                    P[ln.u, ln.l] += bA
                end
            else
                bl[kl] = one(S)
                if ng > 0
                    g    = ln.g_line
                    nbar = _mul_lift_t1_fast(r_sc_g[g], blk.line_eom[kl], Ts, c_T, dT_val)
                    nbar_line[kl] = nbar
                    w_ul = wdv[ln.dv_idx]
                    P[ln.u, ln.l] += ln.Aul * (one(S) + nbar)
                    P[ln.l, ln.u] += ((ln.Aul * ln.g_ratio) * w_ul) * nbar
                else
                    P[ln.u, ln.l] += ln.Aul
                end
            end
        end

        # 2. Two-photon decays (exact LTE reverse when ng > 0)
        @inbounds for (kt, tp) in enumerate(cr.twoph)
            P[tp.u, tp.l] += tp.A2
            if ng > 0
                g  = tp.g_mid
                rg = r_sc_g[g]
                if pval(rg) > 0.0
                    w_ul = wdv[tp.dv_idx]
                    P[tp.l, tp.u] += _mul_lift_t1_fast(((tp.A2 * tp.g_ratio) * w_ul) * (rg * rg), blk.twoph_boltz[kt], Ts, c_T, dT_val)
                end
            end
        end
    end

    I_E_abs = ws.I_abs; I_E_st = ws.I_st; I_E_sp = ws.I_sp
    if need_opac
        fill!(I_E_abs, zero(S)); fill!(I_E_st, zero(S)); fill!(I_E_sp, zero(S))
    end
    Γ_1, α_E_sp_tot, σ_0 = if is_nested_noopac && _is_vconst(Ts) && _is_vconst(nes) && _is_vconst(ncs) && _is_vconst(dm)
        _fill_T_rates_vconst_noopac!(ws, cr, Ts, nes, ncs, dm, α3, r_sc_g)
    else
        _fill_T_rates!(ws, cr, blk, c_T, dT_val, Ts, nes, ncs, dm, α3, r_sc_g, need_opac)
    end

    # 5. Assemble & solve strictly diagonally dominant (N-1)×(N-1) excited-state M-matrix via exact IFT
    m = N - 1
    U = if is_nested
        A_exc = ws.A   # every entry is assigned below
        B_exc = ws.B
        zS = zero(S)
        if is_nested_noopac
            @inbounds for r in 1:m
                i = r + 1
                s_out = zS
                for j in 1:(N + 1)
                    j == i && continue
                    pij = P[i, j]
                    if _anynz(pij) || !_allfinite(pij)
                        s_out += pij
                    end
                end
                A_exc[r, r] = s_out
                for q in 1:m
                    q == r && continue
                    j = q + 1
                    pji = P[j, i]
                    A_exc[r, q] = (_anynz(pji) || !_allfinite(pji)) ? (-pji) : zS
                end
                B_exc[r, 1] = P[1, i]
                B_exc[r, 2] = P[N + 1, i]
            end
        else
            @inbounds for r in 1:m
                i = r + 1
                s_out = zS
                for j in 1:(N + 1)
                    j == i && continue
                    s_out += P[i, j]
                end
                A_exc[r, r] = s_out
                for q in 1:m
                    q == r && continue
                    j = q + 1
                    A_exc[r, q] = -P[j, i]
                end
                B_exc[r, 1] = P[1, i]
                B_exc[r, 2] = P[N + 1, i]
            end
        end
        _solve_mmat_ift_ws(ws, A_exc, B_exc)
    else
        _solve_mmat_from_P_ws!(ws, P, cr, Ts, nes, ncs, dm, Ncol, α3, r_sc_g)
    end

    # 6. Exact FreeEnergyEOS Rydberg tail closure (coupled to top resolved shell nmax)
    r_tail, r_tail_E, r_tail_v = _eos_tail_sums(cr, Ts, kT, ncs, α3)
    u1_top = zero(S); up_top = zero(S)
    @inbounds for idx in cr.top_indices
        u1_top += U[idx - 1, 1]
        up_top += U[idx - 1, 2]
    end
    u_tail_1 = r_tail * u1_top
    u_tail_p = r_tail * up_top

    S1 = u_tail_1; Sp = u_tail_p
    @inbounds for r in 1:m
        S1 += U[r, 1]
        Sp += U[r, 2]
    end

    # 7. Exact Bates–Kingston–McWhirter (1962) effective CR ionization & recombination rates
    S_CR    = P[1, N + 1]
    α_CR_ne = P[N + 1, 1]
    α_B_ne  = zero(S)
    if is_nested_noopac
        @inbounds for r in 1:m
            i = r + 1
            pin = P[i, N + 1]
            u1r = U[r, 1]
            if _anynz(pin) || !_allfinite(pin) || !_allfinite(u1r)
                S_CR += u1r * pin
            end
            pi1 = P[i, 1]
            u2r = U[r, 2]
            if _anynz(pi1) || !_allfinite(pi1) || !_allfinite(u2r)
                c_i      = u2r * pi1
                α_CR_ne += c_i
                α_B_ne  += c_i
            end
        end
    else
        @inbounds for r in 1:m
            i = r + 1
            S_CR    += U[r, 1] * P[i, N + 1]
            c_i      = U[r, 2] * P[i, 1]
            α_CR_ne += c_i
            α_B_ne  += c_i
        end
    end
    inv_1S1  = one(S) / (one(S) + S1)
    S_eff    = S_CR * inv_1S1
    α_eff_ne = α_CR_ne + S_CR * Sp * inv_1S1
    ni_sat   = false
    ni_eff   = if σ_0 == 0.0
        ni_
    elseif pval(ni_) <= 0.0
        zero(S)
    else
        ln_ni_eff = log(ni_) + σ_0
        if pval(ln_ni_eff) <= 680.0
            exp(ln_ni_eff)
        else
            ni_sat = true
            exp(ln_ni_eff - (Float64(pval(ln_ni_eff)) - 680.0))
        end
    end
    net_ion  = S_eff * nb - α_eff_ne * ni_eff
    if σ_0 > 0.0
        g_fac = exp(min(σ_0, 680.0))
        α_CR_ne  *= g_fac
        α_B_ne   *= g_fac
        α_eff_ne *= g_fac
    end
    α_tot    = pval(nes) > 0.0 ? (α_CR_ne / nes) : zero(S)
    α_B      = pval(nes) > 0.0 ? (α_B_ne  / nes) : zero(S)

    # 8. Reconstruct level populations n_lev[1..N] + n_tail (exact conservation & positivity)
    n_lev = (!Summary && need_opac) ? Vector{S}(undef, N) : (cr.Z == 1 ? ws.n_lev_a : ws.n_lev_b)
    n_tail = zero(S)
    if pval(nb) <= 0.0
        n_lev[1] = zero(S)
        @inbounds for r in 1:m
            n_lev[r + 1] = U[r, 2] * ni_eff
        end
        n_tail = u_tail_p * ni_eff
    elseif ni_sat && pval(Sp) > 0.0
        # e^{σ_0} and ni_ cancel identically in (U[r, 2] * ni_) / (Sp * ni_) = U[r, 2] / Sp
        n_lev[1] = zero(S)
        inv_Sp = nb / Sp
        @inbounds for r in 1:m
            n_lev[r + 1] = inv_Sp * U[r, 2]
        end
        n_tail = inv_Sp * u_tail_p
    else
        n1_raw = (nb - Sp * ni_eff) * inv_1S1
        if pval(n1_raw) > 0.0
            n_lev[1] = n1_raw
            @inbounds for r in 1:m
                n_lev[r + 1] = U[r, 1] * n1_raw + U[r, 2] * ni_eff
            end
            n_tail = u_tail_1 * n1_raw + u_tail_p * ni_eff
        else
            n_lev[1] = zero(S)
            sc_p = pval(Sp * ni_eff) > 0.0 ? (nb / (Sp * ni_eff)) : zero(S)
            @inbounds for r in 1:m
                n_lev[r + 1] = sc_p * U[r, 2] * ni_eff
            end
            n_tail = sc_p * u_tail_p * ni_eff
        end
    end

    if need_opac
        # 9. Exact per-group and total net bound–bound + two-photon cooling/heating
        Λ_bb_g   = Summary ? fill!(ws.out_Lbb, zero(S)) : zeros(S, ng)
        Λ_bb_tot = zero(S)
        @inbounds for (kl, ln) in enumerate(cr.lines)
            use_res = ln.is_res && has_ncol
            if use_res
                b = bl[kl]   # identical expression and inputs as in the rate pass above
                pval(b) > 0.0 || continue
                bA = b * ln.Aul
                if ng > 0
                    g    = ln.g_line
                    nbar = nbar_line[kl]
                    w_ul = wdv[ln.dv_idx]
                    if line_slope !== nothing
                        docc = pval(inv_norm_g[g]) * pval(blk.line_boltz[kl]) / pval(blk.line_om[kl])
                        diff = pval(n_lev[ln.u]) - pval(n_lev[ln.l]) * ln.g_ratio * pval(w_ul)
                        line_slope[g] += ln.ΔE * pval(bA) * diff * docc
                    end
                    dL = ln.ΔE * bA * (n_lev[ln.u] * (one(S) + nbar) - n_lev[ln.l] * ln.g_ratio * w_ul * nbar)
                    if compensated_lines && g in COMPENSATED_LINE_GROUPS
                        dL = _line_primal(dL, _single_power(pval(E_g[g]), pval(inv_norm_g[g]),
                            pval(blk.line_boltz[kl]), pval(blk.line_om[kl]),
                            pval(n_lev[ln.u]), pval(n_lev[ln.l]), ln.g_ratio, pval(w_ul), ln.ΔE * pval(bA)))
                    end
                    Λ_bb_g[g] += dL
                    Λ_bb_tot  += dL
                else
                    Λ_bb_tot += ln.ΔE * bA * n_lev[ln.u]
                end
            else
                if ng > 0
                    g    = ln.g_line
                    nbar = nbar_line[kl]
                    w_ul = wdv[ln.dv_idx]
                    eA   = ln.ΔE * ln.Aul
                    if line_slope !== nothing
                        docc = pval(inv_norm_g[g]) * pval(blk.line_boltz[kl]) / pval(blk.line_om[kl])
                        diff = pval(n_lev[ln.u]) - pval(n_lev[ln.l]) * ln.g_ratio * pval(w_ul)
                        line_slope[g] += eA * diff * docc
                    end
                    dL = eA * (n_lev[ln.u] * (one(S) + nbar) - n_lev[ln.l] * ln.g_ratio * w_ul * nbar)
                    if compensated_lines && g in COMPENSATED_LINE_GROUPS
                        dL = _line_primal(dL, _single_power(pval(E_g[g]), pval(inv_norm_g[g]),
                            pval(blk.line_boltz[kl]), pval(blk.line_om[kl]),
                            pval(n_lev[ln.u]), pval(n_lev[ln.l]), ln.g_ratio, pval(w_ul), eA))
                    end
                    Λ_bb_g[g] += dL
                    Λ_bb_tot  += dL
                else
                    Λ_bb_tot += (ln.ΔE * ln.Aul) * n_lev[ln.u]
                end
            end
        end
        @inbounds for (kt, tp) in enumerate(cr.twoph)
            if ng > 0
                g = tp.g_mid
                rg = r_sc_g[g]
                rev = zero(S)
                w_ul = zero(S)
                boltz2_p = 0.0
                if pval(rg) > 0.0
                    w_ul = wdv[tp.dv_idx]
                    factor = tp.g_ratio * w_ul
                    boltz2_p = pval(blk.twoph_boltz[kt])
                    rev = _mul_lift_t1_fast(factor * (rg * rg), blk.twoph_boltz[kt], Ts, c_T, dT_val)
                    if line_slope !== nothing
                        # Reverse two-photon rate is quadratic in E_g.
                        coeff = pval(factor) * boltz2_p
                        line_slope[g] -= tp.ΔE * tp.A2 * pval(n_lev[tp.l]) * coeff * (2 * pval(rg)) * pval(inv_norm_g[g])
                    end
                end
                dL = (tp.ΔE * tp.A2) * (n_lev[tp.u] - n_lev[tp.l] * rev)
                if compensated_lines && g in COMPENSATED_LINE_GROUPS && pval(rg) > 0.0
                    dL = _line_primal(dL, _double_power(pval(E_g[g]), pval(inv_norm_g[g]), boltz2_p,
                        pval(n_lev[tp.u]), pval(n_lev[tp.l]), tp.g_ratio, pval(w_ul), tp.ΔE * tp.A2))
                end
                Λ_bb_g[g] += dL
                Λ_bb_tot  += dL
            else
                Λ_bb_tot += tp.ΔE * tp.A2 * n_lev[tp.u]
            end
        end

        # 10. Exact per-group bound–free net absorption α_bf_net_g [cm⁻¹] & spontaneous emissivity α_E_sp_g [erg cm⁻³ s⁻¹]
        α_bf_net_g = Summary ? fill!(ws.out_abf, zero(S)) : zeros(S, ng)
        α_E_sp_g   = Summary ? fill!(ws.out_esp, zero(S)) : zeros(S, ng)
        if ng > 0
            ne_ni = nes * ni_eff
            @inbounds for g in 1:ng
                acc_net = zero(S)
                acc_sp  = zero(S)
                for i in 1:N
                    acc_net += n_lev[i] * I_E_abs[i, g] - ne_ni * I_E_st[i, g]
                    acc_sp  += ne_ni * I_E_sp[i, g]
                end
                α_bf_net_g[g] = (acc_net * inv_norm_g[g]) / C_LIGHT
                α_E_sp_g[g]   = acc_sp
            end
        end
        Λ_rec = nes * ni_eff * α_E_sp_tot
    else
        Λ_bb_g     = ws.empty_g
        Λ_bb_tot   = zero(S)
        α_bf_net_g = ws.empty_g
        α_E_sp_g   = ws.empty_g
        Λ_rec      = zero(S)
    end

    # 11. Exact internal excitation energy Σ n_i E_i & Potekhin unbounding pressure
    E_exc = zero(S)
    v_sum = zero(S)
    @inbounds for i in 1:N
        E_exc += n_lev[i] * cr.E[i]
        v_sum += n_lev[i] * cr.v_ub[i]
    end
    n_top = zero(S)
    @inbounds for idx in cr.top_indices
        n_top += n_lev[idx]
    end
    E_exc += r_tail_E * n_top
    v_sum += r_tail_v * n_top
    P_ub  = kT * ncs * α3 * v_sum

    if σ_0 > 0.0
        Sp *= exp(min(σ_0, 680.0))
    end

    if Summary
        n1_out = @inbounds n_lev[1]
        _pack_atom_summary!(dest_buf::Vector{S}, dest_off, cr, n_lev, S_eff, α_eff_ne, net_ion, Γ_1, α_tot,
                            Λ_bb_g, Λ_bb_tot, Λ_rec, α_bf_net_g, α_E_sp_g, E_exc, P_ub)
        return n1_out
    end

    return CRAtomResult{S}(n_lev, n_tail, S_CR, α_CR_ne, S_eff, α_eff_ne, net_ion,
                           Γ_1, α_tot, α_B, Λ_bb_g, Λ_bb_tot, Λ_rec, α_bf_net_g, α_E_sp_g,
                           E_exc, P_ub, S1, Sp)
end

"""Sum escaping line emissivity `4π j = Σ n_u A_ul β h ν_lu` [erg cm⁻³ s⁻¹] between shells `nl` and `nu` on a `CRAtom`."""
function shell_line_emissivity(cr::CRAtom, n_lev::AbstractVector, nl::Int, nu::Int;
                               N_col::Float64 = 0.0, T::Float64 = 1.0e4)
    em = 0.0
    inv_sT = 1.0 / sqrt(T)
    @inbounds for ln in cr.lines
        (cr.shell_n[ln.l] == nl && cr.shell_n[ln.u] == nu) || continue
        b = (ln.is_res && N_col > 0.0) ? _voigt_beta(N_col * ln.sigma0_T1 * inv_sT, ln.av_T1 * inv_sT) : 1.0
        em += pval(n_lev[ln.u]) * ln.Aul * b * ln.ΔE
    end
    return em
end

# Cached default runtime CR triplets (immutable data, thread-safe memoization for custom ng)
const _CR_CACHE_LOCK = ReentrantLock()
const _CR_CACHE = Dict{Tuple{Int,Vector{Float64}},Tuple{CRAtom,CRAtom,CRAtom}}()

function _build_cr_triplet(ng::Int, edges_ev::Vector{Float64})
    # Default runtime models (justified by §6 N-convergence & QSS validity study):
    # - H I & He II: l-resolved n_lres=5 (n=1..5 resolved) + n=6..16 collapsed (26 levels, exact 2s->1s 2γ,
    #   Pengelly-Seaton 2s<->2p, derived escape probabilities for all Lyman lines, n=17..500
    #   recombination cascade feed, exact FreeEnergyEOS partition closure)
    # - He I: 29 CHIANTI v10.1 n≤5 terms + n=6..8 singlet/triplet (35 levels + exact HEI_DATA[35:end] closure + n=9..500 feed)
    a_H   = build_hydrogenic_lres(1; n_lres = 5, nmax = 16, coll = :chianti)
    a_He1 = build_he1(; nmax = 8)
    a_He2 = build_hydrogenic_lres(2; n_lres = 5, nmax = 16, coll = :chianti)
    return (build_cr_atom(a_H, ng, edges_ev),
            build_cr_atom(a_He1, ng, edges_ev),
            build_cr_atom(a_He2, ng, edges_ev))
end

const _DEFAULT_CR_EDGES_MG6 = collect(DEFAULT_MG6_EDGES_EV)
const DEFAULT_CR_MG6  = _build_cr_triplet(6, _DEFAULT_CR_EDGES_MG6)
const DEFAULT_CR_GREY = _build_cr_triplet(1, Float64[])
const DEFAULT_CR_ZERO = _build_cr_triplet(0, Float64[])

function get_cr_atoms(ng::Int, edges_ev::Vector{Float64})
    if ng <= 0
        return DEFAULT_CR_ZERO
    elseif ng == 1
        return DEFAULT_CR_GREY
    elseif ng == 6 && edges_ev == _DEFAULT_CR_EDGES_MG6
        return DEFAULT_CR_MG6
    end
    key = (ng, copy(edges_ev))
    return lock(_CR_CACHE_LOCK) do
        get!(_CR_CACHE, key) do
            _build_cr_triplet(ng, edges_ev)
        end
    end
end

"""
    solve_cr_triplet(T, ne, nH, nHp, nHe, nHep, nHepp, E_g, ng, edges_ev;
                     dr=zero(T), N_col_H=nothing, N_col_He1=nothing, N_col_He2=nothing,
                     nc=zero(T), α3_H=1.0, α3_He=1.0,
                     dmu_H=zero(T), dmu_He1=zero(T), dmu_He2=zero(T))

Solve the coupled H I, He I, He II collisional–radiative atomic triplet consistently
(He I recombining from the actual solved He II `1s` ground-state density `cr_He2.n_lev[1]`,
sharing exact group radiation factors `r_sc_g` and `inv_norm_g`). Works identically for
multigroup (`ng ≥ 1`) and zero-group (`ng == 0`) configurations.
"""
function solve_cr_triplet(T, ne, nH, nHp, nHe, nHep, nHepp,
                          E_g::AbstractVector, ng::Int, edges_ev::Vector{Float64};
                          dr = zero(T),
                          N_col_H = nothing, N_col_He1 = nothing, N_col_He2 = nothing,
                          nc = zero(T), α3_H::Float64 = 1.0, α3_He::Float64 = 1.0,
                          dmu_H = zero(T), dmu_He1 = zero(T), dmu_He2 = zero(T),
                          need_opac::Bool = true)
    cr_H_m, cr_He1_m, cr_He2_m = get_cr_atoms(ng, edges_ev)
    S = promote_type(typeof(T), typeof(ne), typeof(nH), typeof(nHp), typeof(nHe),
                     typeof(nHep), typeof(nHepp), eltype(E_g), typeof(dr), typeof(nc), Float64)
    ng_eff = cr_H_m.ng
    r_sc_g, inv_norm_g = _triplet_rad_ws(S, ng_eff)
    if ng_eff > 0 && !(isfinite(pval(T)) && pval(T) > 0.0)
        fill!(r_sc_g, _nan_of(S)); fill!(inv_norm_g, _nan_of(S))     # invalid T: `solve_atom_qss` returns NaN
    elseif ng_eff > 0
        kT   = K_BOLTZ * convert(S, T)
        Btot = A_RAD * convert(S, T)^4
        @inbounds for g in 1:ng_eff
            xlo = cr_H_m.lo_ev[g] * EV_ERG / kT
            xhi = isfinite(cr_H_m.hi_ev[g]) ? (cr_H_m.hi_ev[g] * EV_ERG / kT) : Inf
            bs  = planck_frac_scaled(xlo, xhi)
            inv_norm_g[g] = one(S) / (Btot * bs)
            Eg = g <= length(E_g) ? convert(S, E_g[g]) : zero(S)
            r_sc_g[g] = Eg * inv_norm_g[g]
        end
    end

    nc_H   = N_col_H   === nothing ? (nH   * dr) : N_col_H
    nc_He2 = N_col_He2 === nothing ? (nHep * dr) : N_col_He2
    nc_He1 = N_col_He1 === nothing ? (nHe  * dr) : N_col_He1

    # Solve H I, He II (first, so He⁺ 1s ground state is exact!), then He I
    res_H   = solve_atom_qss(cr_H_m,   T, ne, nH,   nHp,   E_g, r_sc_g, inv_norm_g;
                             N_col = nc_H, nc = nc, α3 = α3_H,  dmu_nonub = dmu_H, need_opac = need_opac)
    res_He2 = solve_atom_qss(cr_He2_m, T, ne, nHep, nHepp, E_g, r_sc_g, inv_norm_g;
                             N_col = nc_He2, nc = nc, α3 = α3_He, dmu_nonub = dmu_He2, need_opac = need_opac)
    nHep_1s = res_He2.n_lev[1]
    res_He1 = solve_atom_qss(cr_He1_m, T, ne, nHe,  nHep_1s, E_g, r_sc_g, inv_norm_g;
                             N_col = nc_He1, nc = nc, α3 = α3_He, dmu_nonub = dmu_He1, need_opac = need_opac)
    return CRTripletResult{S}(res_H, res_He1, res_He2, (cr_H_m, cr_He1_m, cr_He2_m))
end

"""
Stack-allocated (`isbits`) hot-path counterpart of `solve_cr_triplet` (`ng <= CR_SUMMARY_MAXG`),
returning `CRTripletSummary{S}` with zero heap vector allocations and bit-identical values/derivatives.
"""
function solve_cr_triplet_summary(T, ne, nH, nHp, nHe, nHep, nHepp,
                                  E_g::AbstractVector, ng::Int, edges_ev::Vector{Float64};
                                  dr = zero(T),
                                  N_col_H = nothing, N_col_He1 = nothing, N_col_He2 = nothing,
                                  nc = zero(T), α3_H::Float64 = 1.0, α3_He::Float64 = 1.0,
                                  dmu_H = zero(T), dmu_He1 = zero(T), dmu_He2 = zero(T),
                                  need_opac::Bool = true, track_line_slope::Bool = false,
                                  compensated_lines::Bool = false)
    compensated_lines && length(E_g)!=ng && throw(DimensionMismatch("Atomic group energies"))
    cr_H_m, cr_He1_m, cr_He2_m = get_cr_atoms(ng, edges_ev)
    S = promote_type(typeof(T), typeof(ne), typeof(nH), typeof(nHp), typeof(nHe),
                     typeof(nHep), typeof(nHepp), eltype(E_g), typeof(dr), typeof(nc), Float64)
    ng_eff = cr_H_m.ng
    r_sc_g, inv_norm_g = _triplet_rad_ws(S, ng_eff)
    if ng_eff > 0 && !(isfinite(pval(T)) && pval(T) > 0.0)
        fill!(r_sc_g, _nan_of(S)); fill!(inv_norm_g, _nan_of(S))
    elseif ng_eff > 0
        kT   = K_BOLTZ * convert(S, T)
        Btot = A_RAD * convert(S, T)^4
        @inbounds for g in 1:ng_eff
            xlo = cr_H_m.lo_ev[g] * EV_ERG / kT
            xhi = isfinite(cr_H_m.hi_ev[g]) ? (cr_H_m.hi_ev[g] * EV_ERG / kT) : Inf
            bs  = planck_frac_scaled(xlo, xhi)
            inv_norm_g[g] = one(S) / (Btot * bs)
            Eg = g <= length(E_g) ? convert(S, E_g[g]) : zero(S)
            r_sc_g[g] = Eg * inv_norm_g[g]
        end
    end

    nc_H   = N_col_H   === nothing ? (nH   * dr) : N_col_H
    nc_He2 = N_col_He2 === nothing ? (nHep * dr) : N_col_He2
    nc_He1 = N_col_He1 === nothing ? (nHe  * dr) : N_col_He1

    buf = _alloc_cr_sum_buf(S)
    line_slope = track_line_slope && need_opac ? zeros(ng_eff) : nothing
    solve_atom_qss_summary!(buf, 0, cr_H_m, T, ne, nH, nHp, E_g, r_sc_g, inv_norm_g;
                            N_col = nc_H, nc = nc, α3 = α3_H, dmu_nonub = dmu_H, need_opac, line_slope, compensated_lines)
    nHep_1s = solve_atom_qss_summary!(buf, 2 * CR_ATOM_SUM_LEN, cr_He2_m, T, ne, nHep, nHepp, E_g, r_sc_g, inv_norm_g;
                                      N_col = nc_He2, nc = nc, α3 = α3_He, dmu_nonub = dmu_He2, need_opac, line_slope, compensated_lines)
    solve_atom_qss_summary!(buf, CR_ATOM_SUM_LEN, cr_He1_m, T, ne, nHe, nHep_1s, E_g, r_sc_g, inv_norm_g;
                            N_col = nc_He1, nc = nc, α3 = α3_He, dmu_nonub = dmu_He1, need_opac, line_slope, compensated_lines)
    return CRTripletSummary{S}(ng_eff, buf, line_slope)
end

struct CRTripletThermo{S}
    E_exc::S
    P_ub::S
    net_ion_H::S
    net_ion_He1::S
    net_ion_He2::S
    S_eff_H::S
    α_eff_ne_H::S
end

function solve_cr_triplet_thermo(T, ne, nH, nHp, nHe, nHep, nHepp,
                                 E_g::AbstractVector, ng::Int, edges_ev::Vector{Float64};
                                 dr = zero(T),
                                 N_col_H = nothing, N_col_He1 = nothing, N_col_He2 = nothing,
                                 nc = zero(T), α3_H::Float64 = 1.0, α3_He::Float64 = 1.0,
                                 dmu_H = zero(T), dmu_He1 = zero(T), dmu_He2 = zero(T))
    cr_H_m, cr_He1_m, cr_He2_m = get_cr_atoms(ng, edges_ev)
    S = promote_type(typeof(T), typeof(ne), typeof(nH), typeof(nHp), typeof(nHe),
                     typeof(nHep), typeof(nHepp), eltype(E_g), typeof(dr), typeof(nc), Float64)
    ng_eff = cr_H_m.ng
    r_sc_g, inv_norm_g = _triplet_rad_ws(S, ng_eff)
    if ng_eff > 0 && !(isfinite(pval(T)) && pval(T) > 0.0)
        fill!(r_sc_g, _nan_of(S)); fill!(inv_norm_g, _nan_of(S))
    elseif ng_eff > 0
        kT   = K_BOLTZ * convert(S, T)
        Btot = A_RAD * convert(S, T)^4
        @inbounds for g in 1:ng_eff
            xlo = cr_H_m.lo_ev[g] * EV_ERG / kT
            xhi = isfinite(cr_H_m.hi_ev[g]) ? (cr_H_m.hi_ev[g] * EV_ERG / kT) : Inf
            bs  = planck_frac_scaled(xlo, xhi)
            inv_norm_g[g] = one(S) / (Btot * bs)
            Eg = g <= length(E_g) ? convert(S, E_g[g]) : zero(S)
            r_sc_g[g] = Eg * inv_norm_g[g]
        end
    end

    nc_H   = N_col_H   === nothing ? (nH   * dr) : N_col_H
    nc_He2 = N_col_He2 === nothing ? (nHep * dr) : N_col_He2
    nc_He1 = N_col_He1 === nothing ? (nHe  * dr) : N_col_He1

    res_H   = solve_atom_qss(cr_H_m,   T, ne, nH,   nHp,   E_g, r_sc_g, inv_norm_g;
                             N_col = nc_H, nc = nc, α3 = α3_H,  dmu_nonub = dmu_H, need_opac = false)
    res_He2 = solve_atom_qss(cr_He2_m, T, ne, nHep, nHepp, E_g, r_sc_g, inv_norm_g;
                             N_col = nc_He2, nc = nc, α3 = α3_He, dmu_nonub = dmu_He2, need_opac = false)
    nHep_1s = res_He2.n_lev[1]
    res_He1 = solve_atom_qss(cr_He1_m, T, ne, nHe,  nHep_1s, E_g, r_sc_g, inv_norm_g;
                             N_col = nc_He1, nc = nc, α3 = α3_He, dmu_nonub = dmu_He1, need_opac = false)
    return CRTripletThermo{S}(
        res_H.E_exc + res_He1.E_exc + res_He2.E_exc,
        res_H.P_ub  + res_He1.P_ub  + res_He2.P_ub,
        res_H.net_ion, res_He1.net_ion, res_He2.net_ion,
        res_H.S_eff, res_H.α_eff_ne,
    )
end
