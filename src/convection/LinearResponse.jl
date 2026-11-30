"""
Chemical linear-response thermodynamics (`LResp`) wired directly to `FreeEnergyEOS`.

Computes frequency-dependent convective parcel thermodynamics `(Γ₁(ω), δ(ω), c_P(ω), ∇_ad(ω), α(ω))`
bridging smoothly between equilibrium latent-heat response (`ω → 0`) and frozen-composition
response (`ω → ∞`), with zero `3×10⁵ K` discontinuity because both regimes derive from
`FreeEnergyEOS`.
"""
module LinearResponse

using ForwardDiff
using ..Constants: A_RAD
using ..FreeEnergyEOS: thermo_from_up

"""Lightweight complex number generic over any real or nested `ForwardDiff.Dual`."""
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

"""
    lresp_derivs(d, ω) -> (Pρ, PT, eρ, eT)

Dynamic complex derivatives of gas + radiation `(P, e)` for a 2-species coupled chemical
response at angular frequency `ω` (`ω = nothing` returns the frozen-composition limit).
"""
function lresp_derivs(d, ω)
    ρ, T = d.ρ, d.T
    a4 = A_RAD * T^4
    Pρ = d.dp[1]
    PT = d.dp[2] + (4.0 / 3.0) * A_RAD * T^3
    eρ = d.du[1] - a4 / (ρ * ρ)
    eT = d.du[2] + 4.0 * A_RAD * T^3 / ρ
    if ω === nothing
        return CC(Pρ), CC(PT), CC(eρ), CC(eT)
    end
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
    Pρ_ = Pρ + d.dp[3] * X1ρ + d.dp[4] * X2ρ
    PT_ = PT + d.dp[3] * X1T + d.dp[4] * X2T
    eρ_ = eρ + d.du[3] * X1ρ + d.du[4] * X2ρ
    eT_ = eT + d.du[3] * X1T + d.du[4] * X2T
    return Pρ_, PT_, eρ_, eT_
end

function _thermo(d, dv)
    Pρ, PT, eρ, eT = dv
    ρ, T = d.ρ, d.T
    P   = d.p + A_RAD * T^4 / 3.0
    δ   = (T / ρ) * PT / Pρ
    cP  = eT - (eρ - P / (ρ * ρ)) * PT / Pρ
    α   = P / (ρ * Pρ)
    nad = P * δ / (T * ρ * cP)
    Γ   = 1.0 / (α - δ * nad)
    return (; gam1 = Γ.re, del = δ.re, cp = cP.re, nad = nad.re, alpha = α.re)
end

lresp(d, ω)     = _thermo(d, lresp_derivs(d, ω))
lresp_frozen(d) = _thermo(d, lresp_derivs(d, nothing))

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

"""
    fe_conv_thermo(up_fn, ρ, T; include_rad = true) -> (; gam1, del, cp, nad, alpha, P, cs)

Direct equilibrium thermodynamic derivatives `(Γ₁, δ, c_P, ∇_ad, α, P, c_s)` from
`FreeEnergyEOS` (gas + radiation when `include_rad = true`), fully nested-ForwardDiff safe.
"""
function fe_conv_thermo(up_fn, ρ, T; include_rad::Bool = true)
    th = thermo_from_up(up_fn, ρ, T; radiation = include_rad)
    return (; gam1 = th.Γ1, del = th.δ, cp = th.cP, nad = th.∇ad, alpha = th.α, P = th.P, cs = th.cs)
end

export CC, lresp, lresp_frozen, lresp_derivs, lresp_tau, fe_conv_thermo

end # module LinearResponse
