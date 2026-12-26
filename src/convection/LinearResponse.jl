"""
Chemical linear-response thermodynamics (`LResp`) wired directly to `FreeEnergyEOS` and
`PrimordialNet` for Titan.jl v2 (zero ENV, zero mutable globals, AD-safe via pure-Float64
`(y, J, H)` Dual lift).

Computes frequency-dependent convective parcel thermodynamics `(Γ₁(ω), δ(ω), c_P(ω), ∇_ad(ω), α(ω))`
for arbitrary coupled species count `ns` (2, 4, or 6), bridging smoothly between equilibrium
latent-heat response (`ω → 0`) and frozen-composition response (`ω → ∞`), with exact
cancellation-free radiation thermodynamics.
"""
module LinearResponse

using LinearAlgebra: I
using ForwardDiff
using ForwardDiff: Dual, value, partials
using ..Constants: A_RAD, TITAN_MAX_SLOTS, titan_slot
using ..FermiDirac: pval
using ..FreeEnergyEOS: thermo_from_up

"""Lightweight complex number generic over any real or `ForwardDiff.Dual`."""
struct CC{R<:Real}
    re::R
    im::R
end
CC(a::Real, b::Real) = (p = promote(a, b); CC{typeof(p[1])}(p[1], p[2]))
CC(a::Real) = CC(a, zero(a))

Base.:+(a::CC, b::CC) = CC(a.re + b.re, a.im + b.im)
Base.:-(a::CC, b::CC) = CC(a.re - b.re, a.im - b.im)
Base.:-(a::CC)        = CC(-a.re, -a.im)
Base.:*(a::CC, b::CC) = CC(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re)
Base.:*(a::Real, b::CC) = CC(a * b.re, a * b.im)
Base.:*(a::CC, b::Real) = b * a
Base.:+(a::Real, b::CC) = CC(a + b.re, b.im)
Base.:+(a::CC, b::Real) = b + a
Base.:-(a::CC, b::Real) = CC(a.re - b, a.im)
Base.:-(a::Real, b::CC) = CC(a - b.re, -b.im)
function Base.:/(a::CC, b::CC)
    ar = abs(pval(b.re)); ai = abs(pval(b.im))
    mx = max(ar, ai)
    if !(1.0e-120 < mx < 1.0e120)
        # Smith's overflow/underflow-safe complex division outside [1e-120, 1e120] (bit-identical inside)
        if ar >= ai
            r = b.im / b.re
            d = b.re + b.im * r
            return CC((a.re + a.im * r) / d, (a.im - a.re * r) / d)
        else
            r = b.re / b.im
            d = b.im + b.re * r
            return CC((a.re * r + a.im) / d, (a.im * r - a.re) / d)
        end
    end
    n = b.re * b.re + b.im * b.im
    return CC((a.re * b.re + a.im * b.im) / n, (a.im * b.re - a.re * b.im) / n)
end
Base.:/(a::CC, b::Real) = CC(a.re / b, a.im / b)
Base.:/(a::Real, b::CC) = CC(a) / b

# Small ns × ns complex linear solver (ns = 2..6) with partial pivoting over CC{R} (AD-safe, mutates A, b1, b2 in place!)
function _solve_cc_2rhs!(A::Matrix{CC{R}}, b1::Vector{CC{R}}, b2::Vector{CC{R}}) where {R<:Real}
    n = size(A, 1)
    @inbounds for k in 1:n
        # Partial pivot on overflow/underflow-free Euclidean modulus hypot(|re|, |im|)
        piv = k
        best = hypot(pval(A[k, k].re), pval(A[k, k].im))
        for i in (k + 1):n
            v = hypot(pval(A[i, k].re), pval(A[i, k].im))
            if v > best
                best = v
                piv  = i
            end
        end
        if piv != k
            for j in k:n
                A[k, j], A[piv, j] = A[piv, j], A[k, j]
            end
            b1[k], b1[piv] = b1[piv], b1[k]
            b2[k], b2[piv] = b2[piv], b2[k]
        end
        best == 0.0 && continue
        akk = A[k, k]
        for i in (k + 1):n
            f = A[i, k] / akk
            for j in (k + 1):n
                A[i, j] -= f * A[k, j]
            end
            b1[i] -= f * b1[k]
            b2[i] -= f * b2[k]
        end
    end
    zcc = CC(zero(R), zero(R))
    @inbounds for i in n:-1:1
        aii = A[i, i]
        if pval(aii.re) == 0.0 && pval(aii.im) == 0.0
            b1[i] = zcc
            b2[i] = zcc
            continue
        end
        s1 = b1[i]; s2 = b2[i]
        for j in (i + 1):n
            s1 -= A[i, j] * b1[j]
            s2 -= A[i, j] * b2[j]
        end
        b1[i] = s1 / aii
        b2[i] = s2 / aii
    end
    return b1, b2
end
_solve_cc_2rhs(A_in::Matrix{CC{R}}, b1_in::Vector{CC{R}}, b2_in::Vector{CC{R}}) where {R<:Real} =
    _solve_cc_2rhs!(copy(A_in), copy(b1_in), copy(b2_in))

struct _LRCCBuf{R}
    M::Matrix{CC{R}}
    bρ::Vector{CC{R}}
    bT::Vector{CC{R}}
end
_LRCCBuf(::Type{R}, ns::Int) where {R} = _LRCCBuf{R}(Matrix{CC{R}}(undef, ns, ns), Vector{CC{R}}(undef, ns), Vector{CC{R}}(undef, ns))

const _SLOT_LR_CC_WS = [Dict{Tuple{DataType,Int},Any}() for _ in 1:TITAN_MAX_SLOTS]

@inline function _get_lr_cc_buf(::Type{R}, ns::Int) where {R}
    s = titan_slot()
    d = s > 0 ? (@inbounds _SLOT_LR_CC_WS[s]) :
        get!(() -> Dict{Tuple{DataType,Int},Any}(), task_local_storage(), :titan_lr_cc_ws)::Dict{Tuple{DataType,Int},Any}
    key = (R, ns)
    buf = get(d, key, nothing)
    if buf === nothing
        buf = _LRCCBuf(R, ns)
        d[key] = buf
    end
    return buf::_LRCCBuf{R}
end

function _lresp_cc_solve!(buf::_LRCCBuf{R}, dS, dp, du, Pρ_g, PT_g, eρ_g, eT_g, ω) where {R}
    ns = size(dS, 1)
    M, bρ, bT = buf.M, buf.bρ, buf.bT
    @inbounds for a in 1:ns
        bρ[a] = CC(convert(R, dS[a, 1]), zero(R))
        bT[a] = CC(convert(R, dS[a, 2]), zero(R))
        for b in 1:ns
            M[a, b] = CC(convert(R, -dS[a, 2 + b]), a == b ? convert(R, ω) : zero(R))
        end
    end
    Xρ, XT = _solve_cc_2rhs!(M, bρ, bT)
    Pρ_c = CC(convert(R, Pρ_g), zero(R))
    PT_c = CC(convert(R, PT_g), zero(R))
    eρ_c = CC(convert(R, eρ_g), zero(R))
    eT_c = CC(convert(R, eT_g), zero(R))
    @inbounds for a in 1:ns
        Pρ_c += dp[2 + a] * Xρ[a]
        PT_c += dp[2 + a] * XT[a]
        eρ_c += du[2 + a] * Xρ[a]
        eT_c += du[2 + a] * XT[a]
    end
    return Pρ_c, PT_c, eρ_c, eT_c
end

"""
    lresp_derivs(d, ω; include_rad = true) -> (Pρ, PT, eρ, eT)

Dynamic complex derivatives of gas (+ radiation when `include_rad == true`) `(P, e)` at
angular frequency `ω` (`ω = nothing` returns the frozen-composition limit).
Supports both:
- Legacy 2-species NamedTuple `(ρ, T, p, u, dp, du, dS1, dS2)`
- General `ns`-species NamedTuple `(ρ, T, p, u, dp, du, dS)` where `dS` is `ns × (2 + ns)`.
"""
function lresp_derivs(d, ω; include_rad::Bool = true, rad_wt::Real = 1.0)
    ρ, T = d.ρ, d.T
    Pρ_g = d.dp[1]
    PT_g = d.dp[2]
    eρ_g = d.du[1]
    eT_g = d.du[2]
    if ω !== nothing
        if hasproperty(d, :dS)
            dS = d.dS
            ns = size(dS, 1)
            R  = promote_type(typeof(Pρ_g), typeof(PT_g), eltype(dS), typeof(ω))
            Pρ_c, PT_c, eρ_c, eT_c = _lresp_cc_solve!(_get_lr_cc_buf(R, ns), dS, d.dp, d.du, Pρ_g, PT_g, eρ_g, eT_g, ω)
        else
            # Legacy 2-species closed-form Cramér solve
            m11 = -d.dS1[3]; m12 = -d.dS1[4]
            m21 = -d.dS2[3]; m22 = -d.dS2[4]
            Dr  = m11 * m22 - m12 * m21 - ω * ω
            Di  = ω * (m11 + m22)
            det = CC(Dr, Di)
            function resp(s1, s2)
                n1 = CC(m22 * s1 - m12 * s2, ω * s1)
                n2 = CC(-m21 * s1 + m11 * s2, ω * s2)
                return n1 / det, n2 / det
            end
            X1ρ, X2ρ = resp(d.dS1[1], d.dS2[1])
            X1T, X2T = resp(d.dS1[2], d.dS2[2])
            Pρ_c = Pρ_g + d.dp[3] * X1ρ + d.dp[4] * X2ρ
            PT_c = PT_g + d.dp[3] * X1T + d.dp[4] * X2T
            eρ_c = eρ_g + d.du[3] * X1ρ + d.du[4] * X2ρ
            eT_c = eT_g + d.du[3] * X1T + d.du[4] * X2T
        end
    else
        Pρ_c = CC(Pρ_g); PT_c = CC(PT_g); eρ_c = CC(eρ_g); eT_c = CC(eT_g)
    end
    TR = promote_type(typeof(ρ), typeof(T), typeof(rad_wt))
    rw = include_rad ? convert(TR, rad_wt) : zero(TR)
    a4 = include_rad ? rw * (A_RAD * T^4) : zero(TR)
    PT = PT_c + (include_rad ? rw * ((4.0 / 3.0) * A_RAD * T^3) : zero(TR))
    eρ = eρ_c - a4 / (ρ * ρ)
    eT = eT_c + (include_rad ? rw * (4.0 * A_RAD * T^3 / ρ) : zero(TR))
    return Pρ_c, PT, eρ, eT
end

function _thermo(d, ω; include_rad::Bool = true, rad_wt::Real = 1.0)
    Pρ, PT, eρ, eT = lresp_derivs(d, ω; include_rad, rad_wt)
    ρ, T = d.ρ, d.T
    TR = promote_type(typeof(ρ), typeof(T), typeof(rad_wt))
    rw = include_rad ? convert(TR, rad_wt) : zero(TR)
    P  = include_rad ? d.p + rw * (A_RAD * T^4 / 3.0) : d.p

    # Along a closed parcel adiabat, eT dT = (P/ρ² - eρ) dρ.
    # The equilibrium identity P/ρ² - eρ = T PT/ρ² need not hold
    # for the complex chemical response. Keep the derivatives coupled
    # through the first law until the final in-phase projection.
    Q = P / (ρ * ρ) - eρ
    PT_Pρ = PT / Pρ
    cP = eT + Q * PT_Pρ
    δ = (T / ρ) * PT_Pρ
    α = P / (ρ * Pρ)
    nad = (P / T) * ((Q / Pρ) / cP)
    # Equivalent to ρ/P * (Pρ + PT Q/eT). Avoid subtracting the
    # large, nearly equal α and δ ∇ad in radiation-dominated gas.
    Γ = (ρ * Pρ / P) * (cP / eT)
    return (; gam1 = Γ.re, del = δ.re, cp = cP.re, nad = nad.re, alpha = α.re, P = P)
end

lresp(d, ω; include_rad::Bool = true, rad_wt::Real = 1.0)     = _thermo(d, ω; include_rad, rad_wt)
lresp_frozen(d; include_rad::Bool = true, rad_wt::Real = 1.0) = _thermo(d, nothing; include_rad, rad_wt)

function lresp_tau(d)
    a, b, c, e = d.dS1[3], d.dS1[4], d.dS2[3], d.dS2[4]
    tr = a + e
    dt = a * e - b * c
    disc = 0.25 * tr * tr - dt
    if disc >= 0.0
        s = sqrt(disc)
        l1 = abs(0.5 * tr + s)
        l2 = abs(0.5 * tr - s)
    else
        l1 = l2 = sqrt(dt)
    end
    return (inv(min(l1, l2)), inv(max(l1, l2)))
end

struct _LRSubF{F}
    f::F
    ext::Vector{Float64}
end
@inline function (s::_LRSubF)(w::AbstractVector{S}) where {S}
    m = length(w)
    e = length(s.ext)
    z = Vector{S}(undef, m + e)
    @inbounds for i in 1:m
        z[i] = w[i]
    end
    @inbounds for i in 1:e
        z[m + i] = convert(S, s.ext[i])
    end
    return s.f(z)
end

# One first-order Dual pass (chunk = m_resp) keeping the value parts of the Dual
# outputs: it yields BOTH `y = f(z)` and `J = ∂f/∂z[1:m]`. Value parts of Dual arithmetic are
# the Float64 arithmetic of the same expressions, so `y` is bit-identical to `f_local(z)`.
@noinline _lr_val_jac_dyn(sf::SF, w0::Vector{Float64}, m_resp::Int) where {SF} =
    _lr_val_jac_n(sf, w0, Val(m_resp))::Tuple{Vector{Float64},Matrix{Float64}}

function _lr_val_jac(f_local::F, z_full::Vector{Float64}, m_resp::Int) where {F}
    w0  = z_full[1:m_resp]
    ext = z_full[(m_resp + 1):end]
    sf  = _LRSubF{F}(f_local, ext)
    m_resp == 8 && return _lr_val_jac_n(sf, w0, Val(8))
    m_resp == 6 && return _lr_val_jac_n(sf, w0, Val(6))
    m_resp == 4 && return _lr_val_jac_n(sf, w0, Val(4))
    m_resp == 2 && return _lr_val_jac_n(sf, w0, Val(2))
    return _lr_val_jac_dyn(sf, w0, m_resp)
end

function _lr_val_jac_n(sf::SF, w0::Vector{Float64}, ::Val{N}) where {SF,N}
    Tg = ForwardDiff.Tag{SF,Float64}
    D  = Dual{Tg,Float64,N}
    w  = Vector{D}(undef, N)
    @inbounds for i in 1:N
        w[i] = D(w0[i], ForwardDiff.Partials(ntuple(j -> i == j ? 1.0 : 0.0, Val(N))))
    end
    yd = sf(w)
    ny = length(yd)
    y  = Vector{Float64}(undef, ny)
    J  = Matrix{Float64}(undef, ny, N)
    @inbounds for i in 1:ny
        y[i] = value(yd[i])
        pi_ = partials(yd[i])
        for j in 1:N
            J[i, j] = pi_[j]
        end
    end
    return y, J
end

# Explicit ForwardDiff tags of the nested pass with a DECLARED order (outer ≺ inner ≺ every other tag defined here, e.g. the
# metal-field Jacobian tag of `FreeEnergyEOS`).  `ForwardDiff.Tag{F,V}` orders by a counter that is assigned when the tag's
# `tagcount` method is first generated, which is the order in which the compiler first meets the types, not the order of
# nesting; a declared order cannot be wrong.
struct _LRTagOuter end
struct _LRTagInner end
ForwardDiff.:≺(::Type{_LRTagOuter}, ::Type{_LRTagInner}) = true
ForwardDiff.:≺(::Type{_LRTagInner}, ::Type{_LRTagOuter}) = false
ForwardDiff.:≺(::Type{_LRTagOuter}, ::Type{_LRTagOuter}) = false
ForwardDiff.:≺(::Type{_LRTagInner}, ::Type{_LRTagInner}) = false

# Outer chunk of the nested pass.  Fixed (independent of the residual's chunk and of the number of directions) so that the
# nested method specializations are compiled once per process; the direction count is padded to a multiple of it.
const _LR_HESS_CHUNK = 4

struct _LRNestedWS{SO,WI,CO,CI}
    ε0::Vector{Float64}
    cfg_o::CO
    z_o::Vector{SO}
    w0::Vector{SO}
    cfg_i::CI
    z_i::Vector{WI}
    J_i::Matrix{SO}
    v_i::Vector{SO}
    J_o::Matrix{Float64}
end

function _LRNestedWS(n_in::Int, m_resp::Int, ny::Int, W::Int)
    ε0 = zeros(Float64, W)
    cfg_o = W == 1 ? ForwardDiff.JacobianConfig(nothing, ε0, ForwardDiff.Chunk{1}(), _LRTagOuter()) :
                     ForwardDiff.JacobianConfig(nothing, ε0, ForwardDiff.Chunk{_LR_HESS_CHUNK}(), _LRTagOuter())
    SO = eltype(cfg_o.duals)
    z_o = Vector{SO}(undef, n_in)
    w0  = Vector{SO}(undef, m_resp)
    cfg_i = ForwardDiff.JacobianConfig(nothing, w0, ForwardDiff.Chunk(w0), _LRTagInner())
    WI = eltype(cfg_i.duals)
    z_i = Vector{WI}(undef, n_in)
    ny_eff = max(ny, m_resp)
    J_i = Matrix{SO}(undef, ny_eff, m_resp)
    v_i = vec(J_i)
    J_o = Matrix{Float64}(undef, ny_eff * m_resp, W)
    return _LRNestedWS{SO,WI,typeof(cfg_o),typeof(cfg_i)}(ε0, cfg_o, z_o, w0, cfg_i, z_i, J_i, v_i, J_o)
end

const _SLOT_LR_WS = [Dict{Tuple{Int,Int,Int,Int},Any}() for _ in 1:TITAN_MAX_SLOTS]

@inline function _lr_ws_concrete_type(::Val{M}, ::Val{W}) where {M,W}
    SO = Dual{_LRTagOuter,Float64,W}
    WI = Dual{_LRTagInner,SO,M}
    CO = ForwardDiff.JacobianConfig{_LRTagOuter,Float64,W,Vector{SO}}
    CI = ForwardDiff.JacobianConfig{_LRTagInner,SO,M,Vector{WI}}
    return _LRNestedWS{SO,WI,CO,CI}
end

@inline function _get_lr_ws(n_in::Int, m_resp::Int, ny::Int, W::Int)
    s = titan_slot()
    d = s > 0 ? (@inbounds _SLOT_LR_WS[s]) :
        get!(() -> Dict{Tuple{Int,Int,Int,Int},Any}(), task_local_storage(), :titan_lr_ws)::Dict{Tuple{Int,Int,Int,Int},Any}
    key = (n_in, m_resp, ny, W)
    ws = get(d, key, nothing)
    if ws === nothing
        ws = _LRNestedWS(n_in, m_resp, ny, W)
        d[key] = ws
    end
    return ws
end

@inline function _get_lr_ws_typed(::Val{M}, ::Val{W}, n_in::Int, ny::Int) where {M,W}
    return _get_lr_ws(n_in, M, ny, W)::_lr_ws_concrete_type(Val(M), Val(W))
end

"""
Callable `ε ↦ vec(∂f/∂w (v + Dir ε))`: the response Jacobian of `f_local` w.r.t. its first `m` inputs along up to
`_LR_HESS_CHUNK` directions starting at column `c0` of `Dir`.  The inner `ForwardDiff.jacobian` is taken over the
outer-Dual element type, so its partials-of-partials are the exact mixed second derivatives `Σ_l ∂²f/∂w∂z_l Dir[l, c]`
(nested ForwardDiff, declared tag order `_LRTagOuter ≺ _LRTagInner`).
"""
struct _LRNestedChunk{F,WS}
    f::F
    v::Vector{Float64}
    Dir::Matrix{Float64}
    c0::Int
    nc::Int
    j0::Int
    m::Int
    ny::Int
    ws::WS
end

struct _LRNestedInner{F,S,WI}
    f::F
    z_ext::Vector{S}
    j0::Int
    m::Int
    z_buf::Vector{WI}
end
@inline function (s::_LRNestedInner{F,S,WI})(w::AbstractVector{W}) where {F,S,WI,W}
    j0 = s.j0; m = s.m; m_sub = m - j0 + 1; n = length(s.z_ext)
    z = (W === WI && length(s.z_buf) == n) ? s.z_buf : Vector{W}(undef, n)
    @inbounds for i in 1:(j0 - 1)
        z[i] = convert(W, s.z_ext[i])
    end
    @inbounds for i in 1:m_sub
        z[j0 + i - 1] = w[i]
    end
    @inbounds for i in (m + 1):n
        z[i] = convert(W, s.z_ext[i])
    end
    return s.f(z)
end

function (g::_LRNestedChunk{F,WS})(ε::AbstractVector{S}) where {F,WS,S}
    n = length(g.v); j0 = g.j0; m = g.m; m_sub = m - j0 + 1; c0 = g.c0; nc = g.nc; ws = g.ws
    if S === eltype(ws.z_o) && length(ws.w0) == m_sub
        z = ws.z_o
        w0 = ws.w0
        @inbounds for l in 1:n
            acc = convert(S, g.v[l])
            for k in 1:nc
                d = g.Dir[l, c0 + k - 1]
                d == 0.0 && continue
                acc += d * ε[k]
            end
            z[l] = acc
        end
        @inbounds for i in 1:m_sub
            w0[i] = z[j0 + i - 1]
        end
        sf = _LRNestedInner{F,S,eltype(ws.z_i)}(g.f, z, j0, m, ws.z_i)
        if g.ny > 0 && size(ws.J_i, 1) == g.ny && size(ws.J_i, 2) == m_sub
            ForwardDiff.jacobian!(ws.J_i, sf, w0, ws.cfg_i, Val{false}())
            return ws.v_i
        end
        return vec(ForwardDiff.jacobian(sf, w0, ws.cfg_i, Val{false}()))
    end
    z_gen = Vector{S}(undef, n)
    @inbounds for l in 1:n
        acc = convert(S, g.v[l])
        for k in 1:nc
            d = g.Dir[l, c0 + k - 1]
            d == 0.0 && continue
            acc += d * ε[k]
        end
        z_gen[l] = acc
    end
    w_gen = z_gen[j0:m]
    sf_gen = _LRNestedInner{F,S,S}(g.f, z_gen, j0, m, Vector{S}(undef, n))
    cfg = ForwardDiff.JacobianConfig(sf_gen, w_gen, ForwardDiff.Chunk(w_gen), _LRTagInner())
    return vec(ForwardDiff.jacobian(sf_gen, w_gen, cfg, Val{false}()))
end

"""
    lresp_dJ(f_local, v, m_resp, Dir; ny = 0) -> dJ::Array{Float64,3}

Exact `dJ[i, j, c] = Σ_l (∂J_ij/∂z_l) Dir[l, c]` (`J = ∂f_i/∂z_j`, `j ≤ m_resp` the response Jacobian) at the Float64 point
`v`, by nested ForwardDiff (`_LRNestedChunk`).  With `Dir` = identity this is the Hessian `H[i, j, l] = ∂J_ij/∂z_l` of the
response, from which the lift along ANY outer Dual is the exact chain-rule contraction `Σ_l H[i, j, l] ∂z_l`.
"""
function _lresp_dJ_ws!(ws::_LRNestedWS, f_local::F, v::Vector{Float64}, m_resp::Int, Dir::Matrix{Float64}, ny::Int, W::Int) where {F}
    K = size(Dir, 2)
    dJ = ny > 0 ? Array{Float64,3}(undef, ny, m_resp, K) : nothing
    for c0 in 1:W:K
        nc = min(W, K - c0 + 1)
        g = _LRNestedChunk{F,typeof(ws)}(f_local, v, Dir, c0, nc, 1, m_resp, ny, ws)
        if ny > 0 && size(ws.J_o, 1) == ny * m_resp
            ForwardDiff.jacobian!(ws.J_o, g, ws.ε0, ws.cfg_o, Val{false}())
            J2 = ws.J_o
            out = dJ::Array{Float64,3}
            @inbounds for k in 1:nc, j in 1:m_resp, i in 1:ny
                out[i, j, c0 + k - 1] = J2[(j - 1) * ny + i, k]
            end
        else
            J2 = ForwardDiff.jacobian(g, ws.ε0, ws.cfg_o, Val{false}())
            ny_act = size(J2, 1) ÷ m_resp
            if dJ === nothing
                dJ = Array{Float64,3}(undef, ny_act, m_resp, K)
            end
            out = dJ::Array{Float64,3}
            @inbounds for k in 1:nc, j in 1:m_resp, i in 1:ny_act
                out[i, j, c0 + k - 1] = J2[(j - 1) * ny_act + i, k]
            end
        end
    end
    return dJ === nothing ? Array{Float64,3}(undef, max(ny, m_resp), m_resp, 0) : dJ
end

function lresp_dJ(f_local::F, v::Vector{Float64}, m_resp::Int, Dir::Matrix{Float64}; ny::Int = 0) where {F}
    W    = size(Dir, 2) == 1 ? 1 : _LR_HESS_CHUNK
    n_in = length(v)
    if W == 1
        m_resp == 8 && return _lresp_dJ_ws!(_get_lr_ws_typed(Val(8), Val(1), n_in, ny), f_local, v, m_resp, Dir, ny, 1)
        m_resp == 6 && return _lresp_dJ_ws!(_get_lr_ws_typed(Val(6), Val(1), n_in, ny), f_local, v, m_resp, Dir, ny, 1)
        m_resp == 4 && return _lresp_dJ_ws!(_get_lr_ws_typed(Val(4), Val(1), n_in, ny), f_local, v, m_resp, Dir, ny, 1)
    elseif W == _LR_HESS_CHUNK
        m_resp == 8 && return _lresp_dJ_ws!(_get_lr_ws_typed(Val(8), Val(_LR_HESS_CHUNK), n_in, ny), f_local, v, m_resp, Dir, ny, W)
        m_resp == 6 && return _lresp_dJ_ws!(_get_lr_ws_typed(Val(6), Val(_LR_HESS_CHUNK), n_in, ny), f_local, v, m_resp, Dir, ny, W)
        m_resp == 4 && return _lresp_dJ_ws!(_get_lr_ws_typed(Val(4), Val(_LR_HESS_CHUNK), n_in, ny), f_local, v, m_resp, Dir, ny, W)
    end
    ws = _get_lr_ws(n_in, m_resp, ny, W)
    return _lresp_dJ_ws!(ws, f_local, v, m_resp, Dir, ny, W)::Array{Float64,3}
end
lresp_hessian(f_local, v::Vector{Float64}, m_resp::Int) =
    lresp_dJ(f_local, v, m_resp, Matrix{Float64}(I, length(v), length(v)))

"""
Per-zone exact cache of the Float64 response base `(y, J_resp, aux)` of `lresp_eval_lifted`.
An entry (value `y`, response Jacobian `J`, and lazily the Hessian `H` of the response) is reused only when the Float64 inputs `v`, the frozen extra inputs `ex` and the owner
object (`cfg`) are all bit-equal to those it was computed from, so a hit returns exactly what a
recomputation would (no approximation; pure memoization).
"""
mutable struct LRespEntry
    v::Vector{Float64}
    ex::Vector{Float64}
    owner::Any
    y::Vector{Float64}
    J::Matrix{Float64}
    aux::Any
    H::Union{Nothing,Array{Float64,3}}   # ∂J/∂z at the base point (nested AD), built on the second Dual lift of a base
    Hp::Union{Nothing,Array{Float64,3}}  # columns of H computed so far (`Hmask`); `H === Hp` once the column pool is complete
    Hmask::Vector{Bool}                  # which columns l of `Hp` hold ∂J/∂z_l
    nlift::Int                           # Dual lifts served from this base so far
    miss_probed::Bool                    # true once a 1-lane query already took one missing-subspace directional pass
    valid::Bool
    nkey::Vector{Float64}                # bit-equality key of the zone's n-state EOS inputs (residuals at θ ≠ 1), with `nowner`
    nowner::Any
    npe::NTuple{2,Float64}               # n-state EOS value (p, e) of exactly those inputs
    # Optional per-zone Float64 memos for constant-partial color passes of `assemble_band!`
    chem_key::Vector{Float64}
    chem_owner::Any
    chem_val::Any
    nuc_key::Vector{Float64}
    nuc_owner::Any
    nuc_val::Any
    conv_key::Vector{Float64}
    conv_owner::Any
    conv_val::NTuple{5,Float64}
    Hdyn::Union{Nothing,Array{Float64,3}}
    Hdyn_mask::Vector{Bool}
end
LRespEntry() = LRespEntry(Float64[], Float64[], nothing, Float64[], zeros(0, 0), nothing, nothing, nothing, Bool[], 0, false, false,
                          Float64[], nothing, (0.0, 0.0),
                          Float64[], nothing, nothing,
                          Float64[], nothing, nothing,
                          Float64[], nothing, (0.0, 0.0, 0.0, 0.0, 0.0),
                          nothing, Bool[])

mutable struct LRespCache
    entries::Vector{LRespEntry}
    vef_key::Any
    vef_val::Any
    f_pos::Vector{Bool}
    f_pos_valid::Bool
end
LRespCache(nz::Int) = LRespCache([LRespEntry() for _ in 1:nz], nothing, nothing, Vector{Bool}(falses(nz + 1)), false)

"""Hook: extra Float64 data captured by `f_local` during its last evaluation (default: none)."""
lresp_aux(::Any) = nothing

@inline _entry_hit(e::LRespEntry, v, ex, owner) =
    e.valid && e.owner === owner && e.v == v && e.ex == ex

"""Entry holding the Float64 base pass of exactly these inputs, else `nothing`."""
lresp_lookup(entry::LRespEntry, v, ex, owner) = _entry_hit(entry, v, ex, owner) ? entry : nothing

"""Memoized n-state EOS value `(p, e)` of exactly the inputs `key` (same bit-equality rule as the base), else `nothing`."""
lresp_nlookup(entry::LRespEntry, key, owner) =
    (entry.nowner === owner && entry.nkey == key) ? entry.npe : nothing

"""Memoize the n-state EOS value `(p, e)` of the Float64 inputs `key`."""
function lresp_nstore!(entry::LRespEntry, key::Vector{Float64}, p::Float64, e::Float64, owner)
    entry.nkey = key; entry.nowner = owner; entry.npe = (p, e)
    return nothing
end

"""
    lresp_base!(entry, f_local, v, m_resp, ex, owner) -> (y, J, aux)

Float64 value `y = f_local(v)`, response Jacobian `J` (exact 1st-order AD) and `lresp_aux(f_local)`,
from ONE Dual pass; memoized in `entry` when it is not `nothing`.
"""
function lresp_base!(entry::Union{Nothing,LRespEntry}, f_local::F, v::Vector{Float64}, m_resp::Int,
                     ex::Vector{Float64}, owner) where {F}
    if entry !== nothing && _entry_hit(entry, v, ex, owner)
        return entry.y, entry.J, entry.aux
    end
    y, J = _lr_val_jac(f_local, v, m_resp)
    aux  = lresp_aux(f_local)
    if entry !== nothing
        entry.v = copy(v); entry.ex = copy(ex); entry.owner = owner
        entry.y = y; entry.J = J; entry.aux = aux; entry.H = nothing; entry.Hp = nothing; entry.Hmask = Bool[]
        entry.Hdyn = nothing; entry.Hdyn_mask = Bool[]
        entry.nlift = 0; entry.miss_probed = false; entry.valid = true
    end
    return y, J, aux
end

# Columns ∂J/∂z_l of the response Hessian of an entry are computed in groups of `_LR_HESS_CHUNK` unit directions and stored in
# `entry.Hp` (mask `entry.Hmask`); a column is never computed twice, so the outer chunks spent per zone are exactly
# `cld(#columns, _LR_HESS_CHUNK)` however the lifts of an assembly interleave.
function _hess_store!(entry::LRespEntry, cols::Vector{Int}, dJc::Array{Float64,3}, m_resp::Int, n_in::Int)
    if entry.Hp === nothing
        entry.Hp = zeros(Float64, m_resp, m_resp, n_in)
        entry.Hmask = fill(false, n_in)
    end
    @inbounds for (k, l) in enumerate(cols)
        entry.Hp[:, :, l] .= view(dJc, :, :, k)
        entry.Hmask[l] = true
    end
    return nothing
end
_missing_cols(entry::LRespEntry, pool::Vector{Int}) =
    isempty(entry.Hmask) ? copy(pool) : [l for l in pool if !entry.Hmask[l]]
@noinline function _compute_cols_ws!(ws::_LRNestedWS, Hp::Array{Float64,3}, Hm::Vector{Bool},
                                     f_local::F, v::Vector{Float64}, Dir_c::Matrix{Float64},
                                     cols::Vector{Int}, c0::Int, nc::Int, j0::Int, m_sub::Int, m_resp::Int) where {F}
    g = _LRNestedChunk{F,typeof(ws)}(f_local, v, Dir_c, 1, nc, j0, m_resp, m_resp, ws)
    ForwardDiff.jacobian!(ws.J_o, g, ws.ε0, ws.cfg_o, Val{false}())
    J2 = ws.J_o
    @inbounds for k in 1:nc
        l = cols[c0 + k - 1]
        for r in 1:m_sub, i in 1:m_resp
            Hp[i, j0 + r - 1, l] = J2[(r - 1) * m_resp + i, k]
        end
        for j in 1:(j0 - 1), i in 1:m_resp
            Hp[i, j, l] = Hp[i, l, j]
        end
        Hm[l] = true
    end
    return nothing
end

function _compute_cols!(entry::LRespEntry, f_local::F, v::Vector{Float64}, m_resp::Int, cols::Vector{Int}) where {F}
    cols = [l for l in cols if isempty(entry.Hmask) || !entry.Hmask[l]]
    isempty(cols) && return nothing
    sort!(cols)
    n_in = length(v)
    if entry.Hp === nothing
        entry.Hp = zeros(Float64, m_resp, m_resp, n_in)
        entry.Hmask = fill(false, n_in)
    end
    Hp = entry.Hp::Array{Float64,3}
    Hm = entry.Hmask
    Dir_c = zeros(Float64, n_in, _LR_HESS_CHUNK)
    K = length(cols)
    for c0 in 1:_LR_HESS_CHUNK:K
        c1 = min(c0 + _LR_HESS_CHUNK - 1, K)
        nc = c1 - c0 + 1
        W  = nc == 1 ? 1 : _LR_HESS_CHUNK
        # When all columns in this chunk belong to the response subspace `1:m_resp` and a prefix `1:(j0-1)` of
        # Hessian columns is already stored in `Hp`, Schwarz's theorem `∂²f_i/(∂z_l ∂z_j) = ∂²f_i/(∂z_j ∂z_l)` gives
        # rows `1:(j0-1)` directly from `Hp[:, l, j]`, shrinking the inner ForwardDiff chunk to `z[j0:m_resp]`.
        j0 = 1
        if @inbounds(cols[c1]) <= m_resp
            l_min = @inbounds cols[c0]
            while j0 < l_min && @inbounds(Hm[j0])
                j0 += 1
            end
        end
        m_sub = m_resp - j0 + 1
        fill!(Dir_c, 0.0)
        @inbounds for k in 1:nc
            Dir_c[cols[c0 + k - 1], k] = 1.0
        end
        if W == 1
            if m_sub == 8
                _compute_cols_ws!(_get_lr_ws_typed(Val(8), Val(1), n_in, m_resp), Hp, Hm, f_local, v, Dir_c, cols, c0, nc, j0, m_sub, m_resp)
            elseif m_sub == 7
                _compute_cols_ws!(_get_lr_ws_typed(Val(7), Val(1), n_in, m_resp), Hp, Hm, f_local, v, Dir_c, cols, c0, nc, j0, m_sub, m_resp)
            elseif m_sub == 6
                _compute_cols_ws!(_get_lr_ws_typed(Val(6), Val(1), n_in, m_resp), Hp, Hm, f_local, v, Dir_c, cols, c0, nc, j0, m_sub, m_resp)
            elseif m_sub == 5
                _compute_cols_ws!(_get_lr_ws_typed(Val(5), Val(1), n_in, m_resp), Hp, Hm, f_local, v, Dir_c, cols, c0, nc, j0, m_sub, m_resp)
            elseif m_sub == 4
                _compute_cols_ws!(_get_lr_ws_typed(Val(4), Val(1), n_in, m_resp), Hp, Hm, f_local, v, Dir_c, cols, c0, nc, j0, m_sub, m_resp)
            elseif m_sub == 3
                _compute_cols_ws!(_get_lr_ws_typed(Val(3), Val(1), n_in, m_resp), Hp, Hm, f_local, v, Dir_c, cols, c0, nc, j0, m_sub, m_resp)
            elseif m_sub == 2
                _compute_cols_ws!(_get_lr_ws_typed(Val(2), Val(1), n_in, m_resp), Hp, Hm, f_local, v, Dir_c, cols, c0, nc, j0, m_sub, m_resp)
            elseif m_sub == 1
                _compute_cols_ws!(_get_lr_ws_typed(Val(1), Val(1), n_in, m_resp), Hp, Hm, f_local, v, Dir_c, cols, c0, nc, j0, m_sub, m_resp)
            else
                _compute_cols_ws!(_get_lr_ws(n_in, m_sub, m_resp, W), Hp, Hm, f_local, v, Dir_c, cols, c0, nc, j0, m_sub, m_resp)
            end
        else
            if m_sub == 8
                _compute_cols_ws!(_get_lr_ws_typed(Val(8), Val(_LR_HESS_CHUNK), n_in, m_resp), Hp, Hm, f_local, v, Dir_c, cols, c0, nc, j0, m_sub, m_resp)
            elseif m_sub == 7
                _compute_cols_ws!(_get_lr_ws_typed(Val(7), Val(_LR_HESS_CHUNK), n_in, m_resp), Hp, Hm, f_local, v, Dir_c, cols, c0, nc, j0, m_sub, m_resp)
            elseif m_sub == 6
                _compute_cols_ws!(_get_lr_ws_typed(Val(6), Val(_LR_HESS_CHUNK), n_in, m_resp), Hp, Hm, f_local, v, Dir_c, cols, c0, nc, j0, m_sub, m_resp)
            elseif m_sub == 5
                _compute_cols_ws!(_get_lr_ws_typed(Val(5), Val(_LR_HESS_CHUNK), n_in, m_resp), Hp, Hm, f_local, v, Dir_c, cols, c0, nc, j0, m_sub, m_resp)
            elseif m_sub == 4
                _compute_cols_ws!(_get_lr_ws_typed(Val(4), Val(_LR_HESS_CHUNK), n_in, m_resp), Hp, Hm, f_local, v, Dir_c, cols, c0, nc, j0, m_sub, m_resp)
            elseif m_sub == 3
                _compute_cols_ws!(_get_lr_ws_typed(Val(3), Val(_LR_HESS_CHUNK), n_in, m_resp), Hp, Hm, f_local, v, Dir_c, cols, c0, nc, j0, m_sub, m_resp)
            elseif m_sub == 2
                _compute_cols_ws!(_get_lr_ws_typed(Val(2), Val(_LR_HESS_CHUNK), n_in, m_resp), Hp, Hm, f_local, v, Dir_c, cols, c0, nc, j0, m_sub, m_resp)
            elseif m_sub == 1
                _compute_cols_ws!(_get_lr_ws_typed(Val(1), Val(_LR_HESS_CHUNK), n_in, m_resp), Hp, Hm, f_local, v, Dir_c, cols, c0, nc, j0, m_sub, m_resp)
            else
                _compute_cols_ws!(_get_lr_ws(n_in, m_sub, m_resp, W), Hp, Hm, f_local, v, Dir_c, cols, c0, nc, j0, m_sub, m_resp)
            end
        end
    end
    return nothing
end
# `dJ` along the directions `Dir`, promoting any single-input direction `s * e_{l0}` directly to its unit Hessian column `e_{l0}`
# (stored in `entry.Hp`) and spending idle `_LR_HESS_CHUNK` padding lanes on missing columns from `pool`.
function _lresp_dJ_with_cols!(entry::LRespEntry, f_local, v::Vector{Float64}, m_resp::Int,
                              Dir::Matrix{Float64}, pool::Vector{Int})
    n_in = length(v); K = size(Dir, 2)
    ucol   = zeros(Int, K)
    uscale = zeros(Float64, K)
    mcols  = Int[]
    ucols  = Int[]
    @inbounds for k in 1:K
        nz_cnt = 0; l0 = 0; s0 = 0.0
        for l in 1:n_in
            d = Dir[l, k]
            if d != 0.0
                nz_cnt += 1
                l0 = l; s0 = d
                nz_cnt > 1 && break
            end
        end
        if nz_cnt == 1
            ucol[k] = l0; uscale[k] = s0
            has_l0 = !isempty(entry.Hmask) && entry.Hmask[l0]
            (!has_l0 && !(l0 in ucols)) && push!(ucols, l0)
        elseif nz_cnt > 1
            push!(mcols, k)
        end
    end
    nm = length(mcols); nu = length(ucols)
    n_eval = nm + nu
    dJa = zeros(Float64, m_resp, m_resp, K)
    if n_eval > 0
        # A single multi-input `jv_ad!` direction (`nm == 1 && nu == 0 && K == 1`) runs in a tight 1-lane outer chunk
        # (`Chunk{1}`, bit-identical to `entry === nothing`); coordinate/multi-lane lifts pad to `_LR_HESS_CHUNK` with `pool`.
        # When `ucols` are external inputs (`> m_resp`, e.g. neighbor `dr`), pad from the tail of `mc` (also external inputs)
        # so the entire chunk keeps `(ρ, T, x)` outer-constant (`S1` fast path) and leaves `1:m_resp` aligned for `_compute_cols!`.
        nfill = (nm == 1 && nu == 0 && K == 1) ? 0 : (_LR_HESS_CHUNK * cld(n_eval, _LR_HESS_CHUNK) - n_eval)
        mc = nfill > 0 ? [l for l in _missing_cols(entry, pool) if !(l in ucols)] : Int[]
        nf = min(nfill, length(mc))
        extra = (nf > 0 && nm == 0 && all(>(m_resp), ucols)) ? mc[(end - nf + 1):end] : mc[1:nf]
        all_u = isempty(extra) ? ucols : vcat(ucols, extra)
        Dx = zeros(Float64, n_in, nm + length(all_u))
        @inbounds for (idx, k) in enumerate(mcols), l in 1:n_in
            Dx[l, idx] = Dir[l, k]
        end
        @inbounds for (idx, l) in enumerate(all_u)
            Dx[l, nm + idx] = 1.0
        end
        dJx = lresp_dJ(f_local, v, m_resp, Dx; ny = m_resp)
        !isempty(all_u) && _hess_store!(entry, all_u, dJx[:, :, (nm + 1):end], m_resp, n_in)
        @inbounds for (idx, k) in enumerate(mcols), j in 1:m_resp, i in 1:m_resp
            dJa[i, j, k] = dJx[i, j, idx]
        end
    end
    @inbounds for k in 1:K
        l0 = ucol[k]
        l0 == 0 && continue
        s0 = uscale[k]
        Hp = entry.Hp::Array{Float64,3}
        for j in 1:m_resp, i in 1:m_resp
            dJa[i, j, k] = Hp[i, j, l0] * s0
        end
    end
    return dJa
end


"""
    lresp_eval_lifted(f_local, ins::AbstractVector{D}, ns::Int) -> NamedTuple

Evaluate the local thermodynamic + kinetic map `f_local(z) -> [p, u, S_1, ..., S_ns]`
and its exact 1st-order derivatives w.r.t. the first `m_resp = 2 + ns` variables `(ρ, T, x_1..x_ns)`
in pure `Float64`, and lift `(y, J)` to the outer number type `D` (`Float64` or `ForwardDiff.Dual`)
via the exact directional derivatives of the 1st-order AD Jacobian along the outer chunk lanes
(nested ForwardDiff Hessian `lresp_hessian`, memoized with the base pass; exact chain rule).
"""
const _SLOT_LR_VBUF = [Float64[] for _ in 1:TITAN_MAX_SLOTS]
@inline function _get_lr_vbuf(n::Int)
    s = titan_slot()
    buf = s > 0 ? (@inbounds _SLOT_LR_VBUF[s]) :
          get!(() -> Float64[], task_local_storage(), :titan_lr_vbuf)::Vector{Float64}
    length(buf) != n && resize!(buf, n)
    return buf
end

# A unit Hessian column can overflow even when the requested scaled
# direction is representable. Differentiate along those directions
# directly. Preserve any remaining nonfinite derivative for the caller.
function _direct_lift!(dJ, f::F, ins, act) where F
    m = size(dJ,1)
    v = Float64[pval(x) for x in ins]
    dir = Matrix{Float64}(undef,length(ins),length(act))
    @inbounds for (k,c) in enumerate(act), l in eachindex(ins)
        dir[l,k] = partials(ins[l],c)
    end
    result = lresp_dJ(f,v,m,dir;ny=m)
    @inbounds for (k,c) in enumerate(act), j in 1:m, i in 1:m
        dJ[i,j,c] = result[i,j,k]
    end
    dJ
end

function lresp_eval_lifted(f_local::F, ins::AbstractVector{D}, ns::Int;
                           entry::Union{Nothing,LRespEntry} = nothing,
                           ex::Vector{Float64} = Float64[], owner = nothing,
                           hess_inputs::Union{Nothing,Vector{Int}} = nothing,
                           first_order_only::Bool = false,
                           directional_only::Bool = false) where {F,D<:Real}
    n_in   = length(ins)
    # Inputs whose Hessian columns the full Hessian holds; the caller excludes the inputs that are constants of the outer Duals by
    # construction.  A column outside it that a lift does need (nonzero partial) is still computed on demand, so the lift is exact.
    pool   = hess_inputs === nothing ? collect(1:n_in) : hess_inputs
    m_resp = 2 + ns
    v      = _get_lr_vbuf(n_in)
    @inbounds for l in 1:n_in
        v[l] = pval(ins[l])
    end

    # 1. Pure-Float64 value and exact 1st-order AD response Jacobian J_resp[m_resp × m_resp]
    # (value and Jacobian from the same Dual pass; optionally memoized per zone in `entry`)
    y_val, J_resp, _ = lresp_base!(entry, f_local, v, m_resp, ex, owner)

    if !(D <: ForwardDiff.Dual)
        dp = [J_resp[1, j] for j in 1:m_resp]
        du = [J_resp[2, j] for j in 1:m_resp]
        dS = J_resp[3:m_resp, 1:m_resp]
        return (; ρ = ins[1], T = ins[2], p = y_val[1], u = y_val[2], dp, du, dS)
    end

    # 2. Lift p, u exactly via J_resp (p and u depend only on z[1:m_resp] = (ρ, T, x_1..x_ns))
    C = ForwardDiff.npartials(D)
    zero_p = zero(partials(ins[1]))

    @inline function lift_pu(i::Int)
        acc = zero_p
        @inbounds for l in 1:m_resp
            acc = acc + J_resp[i, l] * partials(ins[l])
        end
        return D(y_val[i], acc)
    end
    p_D = lift_pu(1)
    u_D = lift_pu(2)

    if first_order_only
        dp_D1 = D[D(J_resp[1, j], zero_p) for j in 1:m_resp]
        du_D1 = D[D(J_resp[2, j], zero_p) for j in 1:m_resp]
        dS_D1 = Matrix{D}(undef, ns, m_resp)
        @inbounds for a in 1:ns, j in 1:m_resp
            dS_D1[a, j] = D(J_resp[2 + a, j], zero_p)
        end
        return (; ρ = ins[1], T = ins[2], p = p_D, u = u_D, dp = dp_D1, du = du_D1, dS = dS_D1)
    end

    # 3. Exact first-order lift of J_resp: dJ_ij = Σ_l (∂J_ij/∂z_l) ∂z_l, by nested ForwardDiff.
    act = Int[]
    @inbounds for c in 1:C
        for l in 1:n_in
            if partials(ins[l], c) != 0.0
                push!(act, c)
                break
            end
        end
    end
    if isempty(act)
        dp_D0 = D[D(J_resp[1, j], zero_p) for j in 1:m_resp]
        du_D0 = D[D(J_resp[2, j], zero_p) for j in 1:m_resp]
        dS_D0 = Matrix{D}(undef, ns, m_resp)
        @inbounds for a in 1:ns, j in 1:m_resp
            dS_D0[a, j] = D(J_resp[2 + a, j], zero_p)
        end
        return (; ρ = ins[1], T = ins[2], p = p_D, u = u_D, dp = dp_D0, du = du_D0, dS = dS_D0)
    end
    dJ = zeros(Float64, m_resp, m_resp, C)
    if (directional_only && (entry === nothing || (entry.H === nothing && entry.nlift < 5))) ||
       entry === nothing || (entry.H === nothing && entry.nlift == 0 && length(act) <= n_in ÷ 4)
        # directional pass.  In `directional_only` (`jv_ad!`), run the tight 1-lane `lresp_dJ` directly without
        # allocating/building `entry.H` (`22×43×43` Hessian) or `W=4` nested-Dual workspaces.
        Dir = Matrix{Float64}(undef, n_in, length(act))
        @inbounds for (k, c) in enumerate(act), l in 1:n_in
            Dir[l, k] = partials(ins[l], c)
        end
        dJa = (directional_only || entry === nothing) ? lresp_dJ(f_local, v, m_resp, Dir; ny = m_resp) :
                                                        _lresp_dJ_with_cols!(entry, f_local, v, m_resp, Dir, pool)
        @inbounds for (k, c) in enumerate(act), j in 1:m_resp, i in 1:m_resp
            dJ[i, j, c] = dJa[i, j, k]
        end
    else
        need = [l for l in 1:n_in if any(c -> partials(ins[l], c) != 0.0, act)]
        if entry.H === nothing
            _compute_cols!(entry, f_local, v, m_resp, union(_missing_cols(entry, pool), need))
            entry.H = entry.Hp
            H = entry.H::Array{Float64,3}
            @inbounds for c in act, l in 1:n_in
                pl = partials(ins[l], c)
                pl == 0.0 && continue
                for j in 1:m_resp, i in 1:m_resp
                    dJ[i, j, c] += H[i, j, l] * pl
                end
            end
        elseif length(act) == 1 && !entry.miss_probed && count(l -> !entry.Hmask[l], need) >= 2
            entry.miss_probed = true
            c1 = act[1]
            H = entry.H::Array{Float64,3}
            Dir_m = zeros(Float64, n_in, 1)
            @inbounds for l in need
                pl = partials(ins[l], c1)
                if entry.Hmask[l]
                    for j in 1:m_resp, i in 1:m_resp
                        dJ[i, j, c1] += H[i, j, l] * pl
                    end
                else
                    Dir_m[l, 1] = pl
                end
            end
            dJm = lresp_dJ(f_local, v, m_resp, Dir_m; ny = m_resp)
            @inbounds for j in 1:m_resp, i in 1:m_resp
                dJ[i, j, c1] += dJm[i, j, 1]
            end
        else
            _compute_cols!(entry, f_local, v, m_resp, need)   # columns outside the pool that this lift happens to need
            H = entry.H::Array{Float64,3}
            @inbounds for c in act, l in 1:n_in
                pl = partials(ins[l], c)
                pl == 0.0 && continue
                for j in 1:m_resp, i in 1:m_resp
                    dJ[i, j, c] += H[i, j, l] * pl
                end
            end
        end
    end
    if entry !== nothing
        entry.nlift += 1
        all(isfinite,dJ) || _direct_lift!(dJ,f_local,ins,act)
    end

    @inline function lift_der(i::Int, j::Int)
        tup = ntuple(c -> @inbounds(dJ[i, j, c]), Val(C))
        return D(J_resp[i, j], ForwardDiff.Partials(tup))
    end

    dp_D = [lift_der(1, j) for j in 1:m_resp]
    du_D = [lift_der(2, j) for j in 1:m_resp]
    dS_D = Matrix{D}(undef, ns, m_resp)
    @inbounds for a in 1:ns, j in 1:m_resp
        dS_D[a, j] = lift_der(2 + a, j)
    end
    return (; ρ = ins[1], T = ins[2], p = p_D, u = u_D, dp = dp_D, du = du_D, dS = dS_D)
end

"""
    fe_conv_thermo(up_fn, ρ, T; include_rad = true) -> (; gam1, del, cp, nad, alpha, P, cs)

Direct equilibrium thermodynamic derivatives `(Γ₁, δ, c_P, ∇_ad, α, P, c_s)` from
`FreeEnergyEOS` (gas + radiation when `include_rad = true`), fully nested-ForwardDiff safe.
"""
function fe_conv_thermo(up_fn, ρ, T; include_rad::Bool = true)
    th = thermo_from_up(up_fn, ρ, T; radiation = include_rad)
    return (; gam1 = th.Γ1, del = th.δ, cp = th.cP, nad = th.∇ad, alpha = th.α, P = th.P, cs = th.cs)
end

export LRespEntry, LRespCache, lresp_base!, lresp_lookup, lresp_nlookup, lresp_nstore!, lresp_aux, CC, lresp, lresp_frozen, lresp_derivs, lresp_tau, lresp_eval_lifted, lresp_dJ, lresp_hessian, fe_conv_thermo

end # module LinearResponse
