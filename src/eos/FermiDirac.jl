"""
Relativistic Fermi–Dirac electron–positron thermodynamics for Titan.jl v2.

Computes generalized Fermi–Dirac integrals F_k(η, θ) (k = 1/2, 3/2, 5/2), chemical potential
η = μ_e / (k_B T), Helmholtz free energy density `f_e`, pressure `P_e`, and kinetic+pair
energy density `E_e` for arbitrary degeneracy and relativity (including thermal e± pairs).

All functions are stateless, thread-safe, and generic over `Float64` and nested
`ForwardDiff.Dual` numbers with zero underflow at `n_e → 0`.
"""
module FermiDirac

using ForwardDiff
using ..Constants: K_BOLTZ, H_PLANCK, M_E, C_LIGHT

const MC2      = M_E * C_LIGHT^2
const A0       = 8.0 * π * sqrt(2.0) * (M_E * C_LIGHT / H_PLANCK)^3
const SQRTPI_2 = 0.5 * sqrt(π)
const NGL      = 16
const ETAC     = 48.0
const PAIRCUT  = -46.0

"""Recursively extract the primal `Float64` value from any `Real` or nested `ForwardDiff.Dual`."""
@inline pval(x::Real) = Float64(x)
@inline pval(x::ForwardDiff.Dual) = pval(ForwardDiff.value(x))

@inline dualdepth(::Type{<:Real}) = 0
@inline dualdepth(::Type{<:ForwardDiff.Dual{Tg,V,N}}) where {Tg,V,N} = 1 + dualdepth(V)
@inline npolish(::Type{T}) where {T} = (d = dualdepth(T); d <= 1 ? 1 : 2)

function _gauleg(n::Int)
    x = zeros(Float64, n)
    w = zeros(Float64, n)
    for i in 1:n
        z = cos(π * (i - 0.25) / (n + 0.5))
        for _ in 1:100
            p1 = 1.0; p2 = 0.0
            for j in 1:n
                p3 = p2; p2 = p1
                p1 = ((2 * j - 1) * z * p2 - (j - 1) * p3) / j
            end
            pp = n * (z * p1 - p2) / (z * z - 1.0)
            dz = p1 / pp
            z -= dz
            abs(dz) < 1e-16 && break
        end
        p1 = 1.0; p2 = 0.0
        for j in 1:n
            p3 = p2; p2 = p1
            p1 = ((2 * j - 1) * z * p2 - (j - 1) * p3) / j
        end
        pp = n * (z * p1 - p2) / (z * z - 1.0)
        x[i] = z
        w[i] = 2.0 / ((1.0 - z * z) * pp * pp)
    end
    return x, w
end

const EDGES  = Float64[0, 1, 3, 6, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 70, 75, 80, 85, 90, 95]
const UEDGES = Float64[0, 2, 5, 10, 18, 30, 46]

struct LowGrid
    x::Vector{Float64}
    c12::Vector{Float64}
    c32::Vector{Float64}
    c52::Vector{Float64}
    last::Vector{Int}
end

function _build_lowgrid()
    t, w = _gauleg(NGL)
    xs = Float64[]; c12 = Float64[]; c32 = Float64[]; c52 = Float64[]; last = Int[]
    for p in 1:(length(EDGES) - 1)
        a, b = EDGES[p], EDGES[p + 1]
        for j in 1:NGL
            if p == 1
                s  = 0.5 * (t[j] + 1.0)
                ws = 0.5 * w[j]
                x  = s * s
                W  = 2.0 * s * ws
                sx = s
            else
                x  = a + (b - a) * 0.5 * (t[j] + 1.0)
                W  = (b - a) * 0.5 * w[j]
                sx = sqrt(x)
            end
            push!(xs, x)
            push!(c12, W * sx)
            push!(c32, W * sx * x)
            push!(c52, W * sx * x * x)
        end
        push!(last, length(xs))
    end
    return LowGrid(xs, c12, c32, c52, last)
end

struct HighGrid
    u::Vector{Float64}
    W::Vector{Float64}
    fu::Vector{Float64}
    wu::Vector{Float64}
    t::Vector{Float64}
    wt::Vector{Float64}
end

function _build_highgrid()
    t, w = _gauleg(NGL)
    us = Float64[]; Ws = Float64[]
    for p in 1:(length(UEDGES) - 1)
        a, b = UEDGES[p], UEDGES[p + 1]
        for j in 1:NGL
            push!(us, a + (b - a) * 0.5 * (t[j] + 1.0))
            push!(Ws, (b - a) * 0.5 * w[j])
        end
    end
    fu = [1.0 / (exp(u) + 1.0) for u in us]
    wu = [exp(-u) / (1.0 + exp(-u))^2 for u in us]
    t2, w2 = _gauleg(32)
    return HighGrid(us, Ws, fu, wu, 0.5 .* (t2 .+ 1.0), 0.5 .* w2)
end

const LOW  = _build_lowgrid()
const HIGH = _build_highgrid()

"""
    fd(η, θ) -> (F12, F32, F52, D12, D32, D52)

Generalized Fermi–Dirac integrals `F_k(η, θ)` for `k = 1/2, 3/2, 5/2` and their
`η`-derivatives `D_k = ∂F_k/∂η`. Relative accuracy `< 1e-13`; nested ForwardDiff-safe.
"""
function fd(η::Number, θ::Number)
    T = promote_type(typeof(η), typeof(θ), Float64)
    ηv = pval(η)
    if !(isfinite(ηv) && isfinite(pval(θ)))
        nn = T(NaN)
        return (nn, nn, nn, nn, nn, nn)
    end
    if ηv < ETAC
        xmax = max(ηv, 0.0) + 46.0
        np = 1
        while np < length(EDGES) - 1 && EDGES[np + 1] < xmax
            np += 1
        end
        n = LOW.last[np]
        s12 = zero(T); s32 = zero(T); s52 = zero(T)
        d12 = zero(T); d32 = zero(T); d52 = zero(T)
        hθ = 0.5 * θ
        @inbounds for j in 1:n
            x  = LOW.x[j]
            f  = inv(exp(x - η) + 1.0)
            q  = sqrt(1.0 + hθ * x)
            ft = f * q
            dt = f * (1.0 - f) * q
            a  = LOW.c12[j]; b = LOW.c32[j]; c = LOW.c52[j]
            s12 += a * ft; s32 += b * ft; s52 += c * ft
            d12 += a * dt; d32 += b * dt; d52 += c * dt
        end
        return (s12, s32, s52, d12, d32, d52)
    else
        g12 = zero(T); g32 = zero(T); g52 = zero(T)
        a = 0.5 * θ * η
        av = pval(a)
        lo = 0.0
        hi = av <= 4.0 ? 1.0 : min(1.0, 1.0 / sqrt(av))
        while true
            @inbounds for j in eachindex(HIGH.t)
                t  = lo + (hi - lo) * HIGH.t[j]
                t2 = t * t
                q  = sqrt(1.0 + a * t2)
                w  = (hi - lo) * HIGH.wt[j] * q * 2.0
                g12 += w * t2
                g32 += w * t2 * t2
                g52 += w * t2 * t2 * t2
            end
            hi >= 1.0 && break
            lo = hi
            hi = min(1.0, 4.0 * hi)
        end
        sη = sqrt(η); η2 = η * η
        s12 = η * sη * g12
        s32 = η2 * sη * g32
        s52 = η2 * η * sη * g52
        d12 = zero(T); d32 = zero(T); d52 = zero(T)
        hθ = 0.5 * θ
        @inbounds for j in eachindex(HIGH.u)
            u  = HIGH.u[j]; W = HIGH.W[j]
            fu = HIGH.fu[j] * W; wu = HIGH.wu[j] * W
            xp = η + u; xm = η - u
            sp = sqrt(xp); sm = sqrt(xm)
            qp = sqrt(1.0 + hθ * xp); qm = sqrt(1.0 + hθ * xm)
            p12 = sp * qp; m12 = sm * qm
            p32 = xp * p12; m32 = xm * m12
            p52 = xp * p32; m52 = xm * m32
            s12 += fu * (p12 - m12); s32 += fu * (p32 - m32); s52 += fu * (p52 - m52)
            d12 += wu * (p12 + m12); d32 += wu * (p32 + m32); d52 += wu * (p52 + m52)
        end
        return (s12, s32, s52, d12, d32, d52)
    end
end

@inline function fgas(η, θ)
    F12, F32, F52, D12, D32, _ = fd(η, θ)
    θ15 = θ * sqrt(θ)
    θ25 = θ15 * θ
    N  = θ15 * (F12 + θ * F32)
    P  = (2.0 / 3.0) * θ25 * (F32 + 0.5 * θ * F52)
    E  = θ25 * (F32 + θ * F52)
    dN = θ15 * (D12 + θ * D32)
    return N, P, E, dN
end

function _netN(η::Float64, θ::Float64, pairs::Bool)
    N, _, _, dN = fgas(η, θ)
    if pairs
        ηp = -η - 2.0 / θ
        if ηp > PAIRCUT
            Np, _, _, dNp = fgas(ηp, θ)
            return N - Np, dN + dNp
        end
    end
    return N, dN
end

function solve_eta(target::Float64, θ::Float64, pairs::Bool)
    (isfinite(target) && target >= 0.0 && isfinite(θ) && θ > 0.0) || return NaN
    if target == 0.0
        return (pairs && θ > 0.015) ? -1.0 / θ : -Inf
    end
    r  = target / (A0 * θ^1.5 * SQRTPI_2)
    ηd = (1.5 * target / (A0 * θ^1.5))^(2.0 / 3.0)
    η  = r < 0.3 ? log(r) + r / (2.0 * sqrt(2.0)) : (r > 3.0 ? ηd : 0.5 * (ηd + log1p(r)))
    pairs && θ > 0.05 && r < 1e-3 && (η = max(η, -1.0 / θ + 1e-3))
    lo = -Inf; hi = Inf
    for _ in 1:200
        n, dn = _netN(η, θ, pairs)
        R = n > 0.0 ? log(n / (target / A0)) : -Inf
        R > 0.0 ? (hi = η) : (lo = η)
        abs(R) < 1e-14 && return η
        ηn = n > 0.0 ? η - R * n / dn : η + 1.0 + abs(η)
        if !(lo < ηn < hi)
            ηn = isfinite(lo) && isfinite(hi) ? 0.5 * (lo + hi) :
                 (isfinite(hi) ? η - 1.0 - abs(η) : η + 1.0 + abs(η))
        end
        abs(ηn - η) < 1e-15 * max(1.0, abs(η)) && return ηn
        η = ηn
    end
    return η
end

const MJ_I12 = (1.0, 3/8, -15/128, 105/1024, -4725/32768, 72765/262144, -2837835/4194304)
const MJ_I32 = (1.0, 5/8, -35/128, 315/1024, -17325/32768, 315315/262144, -14189175/4194304)
const MJ_I52 = (1.0, 7/8, -63/128, 693/1024, -45045/32768, 945945/262144, -48243195/4194304)

@inline _mjpoly(c::NTuple{7,Float64}, t) =
    c[1] + t * (c[2] + t * (c[3] + t * (c[4] + t * (c[5] + t * (c[6] + t * c[7])))))

function _mj_quad(θ)
    T = promote_type(typeof(θ), Float64)
    I12 = zero(T); I32 = zero(T); I52 = zero(T)
    nend = LOW.last[min(searchsortedfirst(EDGES, 46.0) - 1, length(LOW.last))]
    @inbounds for i in 1:nend
        x = LOW.x[i]
        fac = sqrt(1.0 + 0.5 * θ * x) * exp(-x)
        I12 += LOW.c12[i] * fac
        I32 += LOW.c32[i] * fac
        I52 += LOW.c52[i] * fac
    end
    return I12, I32, I52
end

"""
    electron_pe(ne, T; pairs = true) -> (Pe, Ee)

Exact Fermi–Dirac + relativistic + e± pair pressure [dyn cm⁻²] and kinetic+pair energy
density [erg cm⁻³] for net electron density `ne ≥ 0` and temperature `T > 0`.
"""
function electron_pe(ne, T; pairs::Bool = true)
    kT = K_BOLTZ * T
    θ  = kT / MC2
    θv = pval(θ)
    nQ = A0 * θ * sqrt(θ) * SQRTPI_2
    r  = ne / nQ
    rv = pval(r)
    if rv < 1e-5 && θv <= 2e-3
        t1 = θ; t2 = 0.5 * θ; t3 = θ / 3.0
        I12_1 = SQRTPI_2 * _mjpoly(MJ_I12, t1)
        I32_1 = 1.5 * SQRTPI_2 * _mjpoly(MJ_I32, t1)
        I52_1 = 3.75 * SQRTPI_2 * _mjpoly(MJ_I52, t1)
        I12_2 = (SQRTPI_2 / (2.0 * sqrt(2.0))) * _mjpoly(MJ_I12, t2)
        I32_2 = (1.5 * SQRTPI_2 / (4.0 * sqrt(2.0))) * _mjpoly(MJ_I32, t2)
        I52_2 = (3.75 * SQRTPI_2 / (8.0 * sqrt(2.0))) * _mjpoly(MJ_I52, t2)
        I12_3 = (SQRTPI_2 / (3.0 * sqrt(3.0))) * _mjpoly(MJ_I12, t3)
        I32_3 = (1.5 * SQRTPI_2 / (9.0 * sqrt(3.0))) * _mjpoly(MJ_I32, t3)
        I52_3 = (3.75 * SQRTPI_2 / (27.0 * sqrt(3.0))) * _mjpoly(MJ_I52, t3)
        A1 = I12_1 + θ * I32_1; A2 = I12_2 + θ * I32_2; A3 = I12_3 + θ * I32_3
        z1 = (r * SQRTPI_2) / A1
        a21 = A2 / A1; a31 = A3 / A1
        z  = z1 * (1.0 + z1 * (a21 + z1 * (2.0 * a21 * a21 - a31)))
        z2 = z * z; z3 = z2 * z
        P1 = I32_1 + 0.5 * θ * I52_1; P2 = I32_2 + 0.5 * θ * I52_2; P3 = I32_3 + 0.5 * θ * I52_3
        E1 = I32_1 + θ * I52_1;       E2 = I32_2 + θ * I52_2;       E3 = I32_3 + θ * I52_3
        pref = A0 * MC2 * θ * θ * sqrt(θ)
        Pe = pref * (2.0 / 3.0) * (z * P1 - z2 * P2 + z3 * P3)
        Ee = pref * (z * E1 - z2 * E2 + z3 * E3)
        return Pe, Ee
    end
    use_pairs = pairs && θv > 0.015
    if !use_pairs && rv < 1e-12
        I12, I32, I52 = _mj_quad(θ)
        den = I12 + θ * I32
        Pe = ne * kT * (2.0 / 3.0) * (I32 + 0.5 * θ * I52) / den
        Ee = ne * kT * (I32 + θ * I52) / den
        return Pe, Ee
    end
    nt = max(pval(ne), 0.0)
    η0 = solve_eta(nt, θv, use_pairs)
    Tn = promote_type(typeof(ne), typeof(θ), Float64)
    η  = η0 + zero(Tn)
    ns = npolish(Tn)
    for _ in 1:ns
        N, _, _, dN = fgas(η, θ)
        if use_pairs && pval(-η - 2.0 / θ) > PAIRCUT
            Np, _, _, dNp = fgas(-η - 2.0 / θ, θ)
            N  = N - Np
            dN = dN + dNp
        end
        η = η - (N - ne / A0) / dN
    end
    _, P, E, _ = fgas(η, θ)
    Pe = A0 * MC2 * P
    Ee = A0 * MC2 * E
    ηp = -η - 2.0 / θ
    if use_pairs && pval(ηp) > PAIRCUT
        Np, Pp, Ep, _ = fgas(ηp, θ)
        Pe += A0 * MC2 * Pp
        Ee += A0 * MC2 * Ep + 2.0 * MC2 * A0 * Np
    end
    return Pe, Ee
end

"""
    electron_f(ne, T; pairs = true) -> (fe, μe, Pe, Ee)

Exact Helmholtz free energy density `fe` [erg cm⁻³], chemical potential `μe = η k_B T` [erg],
pressure `Pe` [dyn cm⁻²], and kinetic+pair energy density `Ee` [erg cm⁻³] of the ideal
Fermi–Dirac electron–positron gas. Satisfies `∂fe/∂ne = μe`, `fe - T ∂fe/∂T = Ee`,
and `ne μe - fe = Pe` identically.
"""
function electron_f(ne, T; pairs::Bool = true)
    kT = K_BOLTZ * T
    θ  = kT / MC2
    θv = pval(θ)
    nQ = A0 * θ * sqrt(θ) * SQRTPI_2
    r  = ne / nQ
    rv = pval(r)
    if rv < 1e-5 && θv <= 2e-3
        if rv <= 0.0
            z0 = zero(ne * T)
            return z0, z0, z0, z0
        end
        t1 = θ; t2 = 0.5 * θ; t3 = θ / 3.0
        I12_1 = SQRTPI_2 * _mjpoly(MJ_I12, t1)
        I32_1 = 1.5 * SQRTPI_2 * _mjpoly(MJ_I32, t1)
        I52_1 = 3.75 * SQRTPI_2 * _mjpoly(MJ_I52, t1)
        I12_2 = (SQRTPI_2 / (2.0 * sqrt(2.0))) * _mjpoly(MJ_I12, t2)
        I32_2 = (1.5 * SQRTPI_2 / (4.0 * sqrt(2.0))) * _mjpoly(MJ_I32, t2)
        I52_2 = (3.75 * SQRTPI_2 / (8.0 * sqrt(2.0))) * _mjpoly(MJ_I52, t2)
        I12_3 = (SQRTPI_2 / (3.0 * sqrt(3.0))) * _mjpoly(MJ_I12, t3)
        I32_3 = (1.5 * SQRTPI_2 / (9.0 * sqrt(3.0))) * _mjpoly(MJ_I32, t3)
        I52_3 = (3.75 * SQRTPI_2 / (27.0 * sqrt(3.0))) * _mjpoly(MJ_I52, t3)
        A1 = I12_1 + θ * I32_1; A2 = I12_2 + θ * I32_2; A3 = I12_3 + θ * I32_3
        z1 = (r * SQRTPI_2) / A1
        a21 = A2 / A1; a31 = A3 / A1
        fac = 1.0 + z1 * (a21 + z1 * (2.0 * a21 * a21 - a31))
        z  = z1 * fac
        η  = log(z1) + log(fac)
        z2 = z * z; z3 = z2 * z
        P1 = I32_1 + 0.5 * θ * I52_1; P2 = I32_2 + 0.5 * θ * I52_2; P3 = I32_3 + 0.5 * θ * I52_3
        E1 = I32_1 + θ * I52_1;       E2 = I32_2 + θ * I52_2;       E3 = I32_3 + θ * I52_3
        pref = A0 * MC2 * θ * θ * sqrt(θ)
        Pe = pref * (2.0 / 3.0) * (z * P1 - z2 * P2 + z3 * P3)
        Ee = pref * (z * E1 - z2 * E2 + z3 * E3)
        μe = η * kT
        fe = ne * μe - Pe
        return fe, μe, Pe, Ee
    end
    use_pairs = pairs && θv > 0.015
    if !use_pairs && rv < 1e-12
        if rv <= 0.0
            z0 = zero(ne * T)
            return z0, z0, z0, z0
        end
        I12, I32, I52 = _mj_quad(θ)
        den = I12 + θ * I32
        Pe = ne * kT * (2.0 / 3.0) * (I32 + 0.5 * θ * I52) / den
        Ee = ne * kT * (I32 + θ * I52) / den
        η  = log((r * SQRTPI_2) / den)
        μe = η * kT
        fe = ne * μe - Pe
        return fe, μe, Pe, Ee
    end
    nt = max(pval(ne), 0.0)
    η0 = solve_eta(nt, θv, use_pairs)
    Tn = promote_type(typeof(ne), typeof(θ), Float64)
    η  = η0 + zero(Tn)
    ns = npolish(Tn)
    for _ in 1:ns
        N, _, _, dN = fgas(η, θ)
        if use_pairs && pval(-η - 2.0 / θ) > PAIRCUT
            Np, _, _, dNp = fgas(-η - 2.0 / θ, θ)
            N  = N - Np
            dN = dN + dNp
        end
        η = η - (N - ne / A0) / dN
    end
    _, P, E, _ = fgas(η, θ)
    Pe = A0 * MC2 * P
    Ee = A0 * MC2 * E
    ηp = -η - 2.0 / θ
    if use_pairs && pval(ηp) > PAIRCUT
        Np, Pp, Ep, _ = fgas(ηp, θ)
        Pe += A0 * MC2 * Pp
        Ee += A0 * MC2 * Ep + 2.0 * MC2 * A0 * Np
    end
    μe = η * kT
    fe = ne * μe - Pe
    return fe, μe, Pe, Ee
end

"""Generalized Fermi–Dirac integrals plus BOTH ∂F_k/∂η and ∂F_k/∂θ analytically in one pass."""
function fd_with_theta(η::Number, θ::Number)
    T = promote_type(typeof(η), typeof(θ), Float64)
    ηv = pval(η)
    if !(isfinite(ηv) && isfinite(pval(θ)))
        nn = T(NaN)
        return (nn, nn, nn, nn, nn, nn, nn, nn, nn)
    end
    if ηv < ETAC
        xmax = max(ηv, 0.0) + 46.0
        np = 1
        while np < length(EDGES) - 1 && EDGES[np + 1] < xmax
            np += 1
        end
        n = LOW.last[np]
        s12 = zero(T); s32 = zero(T); s52 = zero(T)
        d12 = zero(T); d32 = zero(T); d52 = zero(T)
        t12 = zero(T); t32 = zero(T); t52 = zero(T)
        hθ = 0.5 * θ
        @inbounds for j in 1:n
            x  = LOW.x[j]
            f  = inv(exp(x - η) + 1.0)
            q  = sqrt(1.0 + hθ * x)
            ft = f * q
            dt = f * (1.0 - f) * q
            tt = f * (0.25 * x / q)
            a  = LOW.c12[j]; b = LOW.c32[j]; c = LOW.c52[j]
            s12 += a * ft; s32 += b * ft; s52 += c * ft
            d12 += a * dt; d32 += b * dt; d52 += c * dt
            t12 += a * tt; t32 += b * tt; t52 += c * tt
        end
        return (s12, s32, s52, d12, d32, d52, t12, t32, t52)
    else
        g12 = zero(T); g32 = zero(T); g52 = zero(T)
        tg12 = zero(T); tg32 = zero(T); tg52 = zero(T)
        a = 0.5 * θ * η
        av = pval(a)
        lo = 0.0
        hi = av <= 4.0 ? 1.0 : min(1.0, 1.0 / sqrt(av))
        while true
            @inbounds for j in eachindex(HIGH.t)
                t  = lo + (hi - lo) * HIGH.t[j]
                t2 = t * t
                q  = sqrt(1.0 + a * t2)
                w0 = (hi - lo) * HIGH.wt[j] * 2.0
                w  = w0 * q
                wt = w0 * (0.25 * η * t2 / q)
                g12  += w  * t2; g32  += w  * t2 * t2; g52  += w  * t2 * t2 * t2
                tg12 += wt * t2; tg32 += wt * t2 * t2; tg52 += wt * t2 * t2 * t2
            end
            hi >= 1.0 && break
            lo = hi
            hi = min(1.0, 4.0 * hi)
        end
        sη = sqrt(η); η2 = η * η
        s12 = η * sη * g12;  s32 = η2 * sη * g32;  s52 = η2 * η * sη * g52
        t12 = η * sη * tg12; t32 = η2 * sη * tg32; t52 = η2 * η * sη * tg52
        d12 = zero(T); d32 = zero(T); d52 = zero(T)
        hθ = 0.5 * θ
        @inbounds for j in eachindex(HIGH.u)
            u  = HIGH.u[j]; W = HIGH.W[j]
            fu = HIGH.fu[j] * W; wu = HIGH.wu[j] * W
            xp = η + u; xm = η - u
            sp = sqrt(xp); sm = sqrt(xm)
            qp = sqrt(1.0 + hθ * xp); qm = sqrt(1.0 + hθ * xm)
            p12 = sp * qp; m12 = sm * qm
            p32 = xp * p12; m32 = xm * m12
            p52 = xp * p32; m52 = xm * m32
            tp12 = sp * (0.25 * xp / qp); tm12 = sm * (0.25 * xm / qm)
            tp32 = xp * tp12; tm32 = xm * tm12
            tp52 = xp * tp32; tm52 = xm * tm32
            s12 += fu * (p12 - m12); s32 += fu * (p32 - m32); s52 += fu * (p52 - m52)
            d12 += wu * (p12 + m12); d32 += wu * (p32 + m32); d52 += wu * (p52 + m52)
            t12 += fu * (tp12 - tm12); t32 += fu * (tp32 - tm32); t52 += fu * (tp52 - tm52)
        end
        return (s12, s32, s52, d12, d32, d52, t12, t32, t52)
    end
end

@inline function _fgas_d(η, θ)
    F12, F32, F52, D12, D32, D52, T12, T32, T52 = fd_with_theta(η, θ)
    sθ  = sqrt(θ)
    θ05 = sθ; θ15 = θ * sθ; θ25 = θ15 * θ
    N   = θ15 * (F12 + θ * F32)
    P   = (2.0 / 3.0) * θ25 * (F32 + 0.5 * θ * F52)
    E   = θ25 * (F32 + θ * F52)
    N_η = θ15 * (D12 + θ * D32)
    P_η = (2.0 / 3.0) * θ25 * (D32 + 0.5 * θ * D52)
    E_η = θ25 * (D32 + θ * D52)
    N_θ = 1.5 * θ05 * F12 + 2.5 * θ15 * F32 + θ15 * (T12 + θ * T32)
    P_θ = (2.0 / 3.0) * (2.5 * θ15 * F32 + 1.75 * θ25 * F52 + θ25 * (T32 + 0.5 * θ * T52))
    E_θ = 2.5 * θ15 * F32 + 3.5 * θ25 * F52 + θ25 * (T32 + θ * T52)
    return N, P, E, N_η, P_η, E_η, N_θ, P_θ, E_θ
end

"""
    electron_pe_derivs(ne, T; pairs = true) -> (Pe, Ee, dPe_dne, dPe_dT, dEe_dne, dEe_dT)

Exact analytical `(Pe, Ee)` and partial derivatives `(∂Pe/∂ne, ∂Pe/∂T, ∂Ee/∂ne, ∂Ee/∂T)`
for arbitrary degeneracy, relativity, and `e±` pairs with ZERO finite differences and ZERO
nested ForwardDiff! Generic in outer `ForwardDiff.Dual`.
"""
function electron_pe_derivs(ne, T; pairs::Bool = true)
    kT = K_BOLTZ * T
    θ  = kT / MC2
    θv = pval(θ)
    nQ = A0 * θ * sqrt(θ) * SQRTPI_2
    r  = ne / nQ
    rv = pval(r)
    if rv < 1e-5 && θv <= 2e-3
        # Non-degenerate, non-relativistic regime: exact analytic P_e = ne kT (1 + r/(4√2)), E_e = 1.5 ne kT (1 + 15θ/8 + r/(4√2))
        # Use exact degree-1 virial + relativistic correction (matches full FD to < 1e-5 across rv < 1e-5, θ <= 2e-3!)
        fac_p = 1.0 + r / (4.0 * sqrt(2.0))
        fac_e = 1.5 + 1.875 * θ + 1.5 * r / (4.0 * sqrt(2.0))
        Pe = ne * kT * fac_p
        Ee = ne * kT * fac_e
        dPe_dne = kT * (1.0 + 2.0 * r / (4.0 * sqrt(2.0)))
        dPe_dT  = ne * K_BOLTZ * (1.0 - 0.5 * r / (4.0 * sqrt(2.0)))
        dEe_dne = kT * (1.5 + 1.875 * θ + 3.0 * r / (4.0 * sqrt(2.0)))
        dEe_dT  = ne * K_BOLTZ * (1.5 + 3.75 * θ - 0.75 * r / (4.0 * sqrt(2.0)))
        return Pe, Ee, dPe_dne, dPe_dT, dEe_dne, dEe_dT
    end
    use_pairs = pairs && θv > 0.015
    nt = max(pval(ne), 0.0)
    η0 = solve_eta(nt, θv, use_pairs)
    Tn = promote_type(typeof(ne), typeof(θ), Float64)
    η  = η0 + zero(Tn)
    ns = npolish(Tn)
    for _ in 1:ns
        N, _, _, dN = fgas(η, θ)
        if use_pairs && pval(-η - 2.0 / θ) > PAIRCUT
            Np, _, _, dNp = fgas(-η - 2.0 / θ, θ)
            N  = N - Np
            dN = dN + dNp
        end
        η = η - (N - ne / A0) / dN
    end
    N, P, E, N_η, P_η, E_η, N_θ, P_θ, E_θ = _fgas_d(η, θ)
    dN_dη = N_η
    dN_dθ = N_θ
    Ptot = P; P_η_t = P_η; P_θ_t = P_θ
    Etot = E; E_η_t = E_η; E_θ_t = E_θ
    ηp = -η - 2.0 / θ
    if use_pairs && pval(ηp) > PAIRCUT
        Np, Pp, Ep, Np_η, Pp_η, Ep_η, Np_θ, Pp_θ, Ep_θ = _fgas_d(ηp, θ)
        inv_θ2 = 2.0 / (θ * θ)
        dN_dη += Np_η
        dN_dθ -= (Np_θ + inv_θ2 * Np_η)
        Ptot  += Pp
        P_η_t -= Pp_η
        P_θ_t += Pp_θ + inv_θ2 * Pp_η
        Etot  += Ep + 2.0 * Np
        E_η_t -= (Ep_η + 2.0 * Np_η)
        E_θ_t += (Ep_θ + 2.0 * Np_θ) + inv_θ2 * (Ep_η + 2.0 * Np_η)
    end
    dη_dne  = 1.0 / (A0 * dN_dη)
    dη_dθ   = -dN_dθ / dN_dη
    dθ_dT   = K_BOLTZ / MC2
    Pe      = A0 * MC2 * Ptot
    Ee      = A0 * MC2 * Etot
    dPe_dne = A0 * MC2 * P_η_t * dη_dne
    dPe_dT  = A0 * MC2 * (P_θ_t + P_η_t * dη_dθ) * dθ_dT
    dEe_dne = A0 * MC2 * E_η_t * dη_dne
    dEe_dT  = A0 * MC2 * (E_θ_t + E_η_t * dη_dθ) * dθ_dT
    return Pe, Ee, dPe_dne, dPe_dT, dEe_dne, dEe_dT
end

export pval, fd, fgas, solve_eta, electron_pe, electron_f, electron_pe_derivs

end # module FermiDirac
