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

using ForwardDiff
using ForwardDiff: Dual, value, partials
using ..Constants: A_RAD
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
    n = b.re * b.re + b.im * b.im
    return CC((a.re * b.re + a.im * b.im) / n, (a.im * b.re - a.re * b.im) / n)
end
Base.:/(a::CC, b::Real) = CC(a.re / b, a.im / b)
Base.:/(a::Real, b::CC) = CC(a) / b

# Small ns × ns complex linear solver (ns = 2..6) with partial pivoting over CC{R} (AD-safe!)
function _solve_cc_2rhs(A_in::Matrix{CC{R}}, b1_in::Vector{CC{R}}, b2_in::Vector{CC{R}}) where {R<:Real}
    n  = size(A_in, 1)
    A  = copy(A_in)
    b1 = copy(b1_in)
    b2 = copy(b2_in)
    @inbounds for k in 1:n
        # Partial pivot on primal squared modulus |A[i, k]|²
        piv = k
        best = pval(A[k, k].re)^2 + pval(A[k, k].im)^2
        for i in (k + 1):n
            v = pval(A[i, k].re)^2 + pval(A[i, k].im)^2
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
    x1 = Vector{CC{R}}(undef, n)
    x2 = Vector{CC{R}}(undef, n)
    @inbounds for i in n:-1:1
        s1 = b1[i]; s2 = b2[i]
        for j in (i + 1):n
            s1 -= A[i, j] * x1[j]
            s2 -= A[i, j] * x2[j]
        end
        x1[i] = s1 / A[i, i]
        x2[i] = s2 / A[i, i]
    end
    return x1, x2
end

"""
    lresp_derivs(d, ω; include_rad = true) -> (Pρ, PT, eρ, eT)

Dynamic complex derivatives of gas (+ radiation when `include_rad == true`) `(P, e)` at
angular frequency `ω` (`ω = nothing` returns the frozen-composition limit).
Supports both:
- Legacy 2-species NamedTuple `(ρ, T, p, u, dp, du, dS1, dS2)`
- General `ns`-species NamedTuple `(ρ, T, p, u, dp, du, dS)` where `dS` is `ns × (2 + ns)`.
"""
function lresp_derivs(d, ω; include_rad::Bool = true)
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
            M  = Matrix{CC{R}}(undef, ns, ns)
            bρ = Vector{CC{R}}(undef, ns)
            bT = Vector{CC{R}}(undef, ns)
            @inbounds for a in 1:ns
                bρ[a] = CC(convert(R, dS[a, 1]), zero(R))
                bT[a] = CC(convert(R, dS[a, 2]), zero(R))
                for b in 1:ns
                    M[a, b] = CC(convert(R, -dS[a, 2 + b]), a == b ? convert(R, ω) : zero(R))
                end
            end
            Xρ, XT = _solve_cc_2rhs(M, bρ, bT)
            Pρ_c = CC(convert(R, Pρ_g), zero(R))
            PT_c = CC(convert(R, PT_g), zero(R))
            eρ_c = CC(convert(R, eρ_g), zero(R))
            eT_c = CC(convert(R, eT_g), zero(R))
            @inbounds for a in 1:ns
                Pρ_c += d.dp[2 + a] * Xρ[a]
                PT_c += d.dp[2 + a] * XT[a]
                eρ_c += d.du[2 + a] * Xρ[a]
                eT_c += d.du[2 + a] * XT[a]
            end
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
    a4 = include_rad ? A_RAD * T^4 : zero(T)
    PT = PT_c + (include_rad ? (4.0 / 3.0) * A_RAD * T^3 : zero(T))
    eρ = eρ_c - a4 / (ρ * ρ)
    eT = eT_c + (include_rad ? 4.0 * A_RAD * T^3 / ρ : zero(T))
    return Pρ_c, PT, eρ, eT
end

function _thermo(d, ω; include_rad::Bool = true)
    # Compute gas-only dynamic derivatives first so radiation terms cancel ANALYTICALLY
    # (e_rad,ρ - P_rad/ρ² + T P_rad,T/ρ² === (-1 - 1/3 + 4/3) a T⁴/ρ² === 0 identically!)
    # preserving full 16-digit precision even when P_rad / P_gas > 10¹⁰!
    Pρ, PT_g, eρ_g, eT_g = lresp_derivs(d, ω; include_rad = false)
    ρ, T  = d.ρ, d.T
    P_rad = include_rad ? A_RAD * T^4 / 3.0 : zero(T)
    P     = d.p + P_rad
    PT    = PT_g + (include_rad ? (4.0 / 3.0) * A_RAD * T^3 : zero(T))
    eT    = eT_g + (include_rad ? 4.0 * A_RAD * T^3 / ρ : zero(T))

    inv_r2 = one(ρ) / (ρ * ρ)
    PT_Pρ  = PT / Pρ
    Δ_gas  = eρ_g - d.p * inv_r2 + T * PT_g * inv_r2  # identically 0 in LTE; O(cV_gas) out of equilibrium!
    cV_eff = eT - Δ_gas * PT_Pρ
    cP     = cV_eff + (T * inv_r2) * PT * PT_Pρ
    δ      = (T / ρ) * PT_Pρ
    α      = P / (ρ * Pρ)
    nad    = P * δ / (T * ρ * cP)
    Γ      = (ρ * Pρ / P) * (cP / cV_eff)
    return (; gam1 = Γ.re, del = δ.re, cp = cP.re, nad = nad.re, alpha = α.re, P = P)
end

lresp(d, ω; include_rad::Bool = true)     = _thermo(d, ω; include_rad)
lresp_frozen(d; include_rad::Bool = true) = _thermo(d, nothing; include_rad)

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

# Independent ForwardDiff tag for pure-Float64 1st-order local Jacobian (ZERO nested Duals!)
struct _LRJacTag end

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

@inline function _lr_jac_resp(f_local::F, z_full::Vector{Float64}, m_resp::Int) where {F}
    w0  = z_full[1:m_resp]
    ext = z_full[(m_resp + 1):end]
    sf  = _LRSubF{F}(f_local, ext)
    cfg = ForwardDiff.JacobianConfig(sf, w0, ForwardDiff.Chunk(min(m_resp, 12)))
    return ForwardDiff.jacobian(sf, w0, cfg)
end

# Same seeding, tag and chunk (= m_resp ≤ 12) as `_lr_jac_resp`, but keeps the value parts of the Dual
# outputs: one pass yields BOTH `y = f(z)` and `J = ∂f/∂z[1:m]`. Value parts of Dual arithmetic are
# the Float64 arithmetic of the same expressions, so `y` is bit-identical to `f_local(z)`.
function _lr_val_jac(f_local::F, z_full::Vector{Float64}, m_resp::Int) where {F}
    w0  = z_full[1:m_resp]
    ext = z_full[(m_resp + 1):end]
    sf  = _LRSubF{F}(f_local, ext)
    return _lr_val_jac_n(sf, w0, Val(m_resp))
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

"""
Per-zone exact cache of the Float64 response base `(y, J_resp, aux)` of `lresp_eval_lifted`.
An entry is reused only when the Float64 inputs `v`, the frozen extra inputs `ex` and the owner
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
    valid::Bool
end
LRespEntry() = LRespEntry(Float64[], Float64[], nothing, Float64[], zeros(0, 0), nothing, false)

struct LRespCache
    entries::Vector{LRespEntry}
end
LRespCache(nz::Int) = LRespCache([LRespEntry() for _ in 1:nz])

"""Hook: extra Float64 data captured by `f_local` during its last evaluation (default: none)."""
lresp_aux(::Any) = nothing

@inline _entry_hit(e::LRespEntry, v, ex, owner) =
    e.valid && e.owner === owner && e.v == v && e.ex == ex

"""Entry holding the Float64 base pass of exactly these inputs, else `nothing`."""
lresp_lookup(entry::LRespEntry, v, ex, owner) = _entry_hit(entry, v, ex, owner) ? entry : nothing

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
        entry.y = y; entry.J = J; entry.aux = aux; entry.valid = true
    end
    return y, J, aux
end

"""
    lresp_eval_lifted(f_local, ins::AbstractVector{D}, ns::Int) -> NamedTuple

Evaluate the local thermodynamic + kinetic map `f_local(z) -> [p, u, S_1, ..., S_ns]`
and its exact 1st-order derivatives w.r.t. the first `m_resp = 2 + ns` variables `(ρ, T, x_1..x_ns)`
in pure `Float64`, and lift `(y, J)` to the outer number type `D` (`Float64` or `ForwardDiff.Dual`)
via scale-invariant central finite differences of the exact 1st-order AD Jacobian along each active
outer chunk lane.

Guarantees strictly 1-level ForwardDiff (zero nested `Dual{Dual}` compilation blowup, zero tag
collisions, zero work on inactive 5-color lanes) and `~1e-10` `nkcheck` Jacobian consistency
for coupled non-LTE linear response in TDC!
"""
function lresp_eval_lifted(f_local::F, ins::AbstractVector{D}, ns::Int;
                           entry::Union{Nothing,LRespEntry} = nothing,
                           ex::Vector{Float64} = Float64[], owner = nothing) where {F,D<:Real}
    n_in   = length(ins)
    m_resp = 2 + ns
    v      = Vector{Float64}(undef, n_in)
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
    Ps = [partials(ins[l]) for l in 1:n_in]
    zero_p = zero(Ps[1])

    @inline function lift_pu(i::Int)
        acc = zero_p
        @inbounds for l in 1:m_resp
            acc = acc + J_resp[i, l] * Ps[l]
        end
        return D(y_val[i], acc)
    end
    p_D = lift_pu(1)
    u_D = lift_pu(2)

    # 3. Directional derivatives of exact 1st-order AD J_resp along active outer chunk lanes only
    dJ = zeros(Float64, m_resp, m_resp, C)
    vp = Vector{Float64}(undef, n_in)
    vm = Vector{Float64}(undef, n_in)
    @inbounds for c in 1:C
        rel_norm = 0.0
        for l in 1:n_in
            pl = Ps[l][c]
            pl == 0.0 && continue
            sc = abs(v[l]) > 0.0 ? abs(v[l]) : 1.0
            rn = abs(pl) / sc
            if rn > rel_norm
                rel_norm = rn
            end
        end
        rel_norm == 0.0 && continue
        # Relative step of the central difference of J_resp.  Error = O(h²) truncation + O(ε_mach κ / h) round-off;
        # measured on the convective-protostar state (nkcheck row w, node nz; 5-point FD reference): the AD J·v
        # error is 1.5e-6 at h = 1e-6 (round-off), 8e-9 at 1e-5, 1.5e-7 at 1e-4 (truncation) -> optimum ~ ε_mach^(1/3).
        h = 1.0e-5 / rel_norm
        can_central = true
        for l in 1:n_in
            pl = Ps[l][c]
            vp[l] = v[l] + h * pl
            vm[l] = v[l] - h * pl
            if v[l] >= 0.0 && vm[l] < 0.0
                can_central = false
            end
        end
        if can_central
            Jp = _lr_jac_resp(f_local, vp, m_resp)
            Jm = _lr_jac_resp(f_local, vm, m_resp)
            inv2h = 0.5 / h
            for j in 1:m_resp, i in 1:m_resp
                dJ[i, j, c] = (Jp[i, j] - Jm[i, j]) * inv2h
            end
        else
            # One-sided step when a zero-valued boundary input has nonzero partial
            for l in 1:n_in
                vp[l] = v[l] + h * abs(Ps[l][c])
            end
            Jp = _lr_jac_resp(f_local, vp, m_resp)
            invh = 1.0 / h
            for j in 1:m_resp, i in 1:m_resp
                dJ[i, j, c] = (Jp[i, j] - J_resp[i, j]) * invh
            end
        end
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

export LRespEntry, LRespCache, lresp_base!, lresp_lookup, lresp_aux, CC, lresp, lresp_frozen, lresp_derivs, lresp_tau, lresp_eval_lifted, fe_conv_thermo

end # module LinearResponse
