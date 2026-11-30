"""
High-temperature analytic radiative + conductive opacities and Z = 0 OPAL table reader
for Titan.jl v2.

Features:
- Analytic high-T opacity for arbitrary composition `(Ye, z2y)` (H, He, C, O, Si, …, ⁵⁶Ni):
  Klein–Nishina thermal-reduced & degeneracy-suppressed electron scattering +
  ion free-free (`∝ Σ Z_i² Y_i`) + Cassisi et al. (2007) electron conduction.
- Metal-free `Z = 0` OPAL + low-T continuum table (`data/kaptable_stellar.bin.gz`) for
  Phase 2 ZAMS/SMS benchmarks (`opacity = :stellar_z0`).
- Zero ENV switches, fully thread-safe, and ForwardDiff-compatible (`Dual` pass-through).
"""
module HighTOpacity

using ..Constants: SIGMA_SB, SIGMA_T, M_AMU
using ..FermiDirac: pval

const XNODES = Float64[0.0, 0.1, 0.2, 0.35, 0.5, 0.7, 0.8, 0.9, 0.95, 1.0]
const LT0 = 1.5;   const DLT = 0.025; const NT = 321
const LR0 = -15.0; const DLR = 0.25;  const NR = 81
const CRHO0 = -6.0; const CT0 = 3.0;  const CD = 0.25
const TABLE_PATH = normpath(joinpath(@__DIR__, "..", "..", "data", "kaptable_stellar.bin.gz"))

@inline _smoothstep(x) = (x = clamp(x, zero(x), one(x)); x * x * (3.0 - 2.0 * x))

# ==============================================================================
# 1. Analytic High-T Radiative Opacity (Arbitrary Composition: H/He/C/O/Si/Ni)
# ==============================================================================
"""Buchler & Yueh (1976) / Paczyński (1983) Klein–Nishina thermal scattering reduction."""
@inline thermal_factor(T) = 1.0 / (1.0 + (T / 4.5e8)^0.95)

"""Paczyński (1983) / Iben (1975) electron degeneracy suppression of scattering."""
@inline degen_factor(ρ, T) = 1.0 / (1.0 + 2.7e11 * ρ / (T * T))

"""
    kappa_es_comp(ρ, T, Ye) -> κ_es [cm² g⁻¹]

Electron scattering opacity for arbitrary electron fraction `Ye = Σ Z_i Y_i`
(`Ye = (1 + X)/2` for H/He gives `0.2003 (1 + X)`; `Ye = 0.5` for C/O/Si/Ni gives `0.2003`).
"""
@inline function kappa_es_comp(ρ, T, Ye)
    κ_T = (SIGMA_T / M_AMU) * Ye # 0.40062 * Ye [cm² g⁻¹]
    return κ_T * thermal_factor(T) * degen_factor(ρ, T)
end

const FF_G0 = 1.904472940665797
const FF_G1 = 0.28529763042300693
const FF_G2 = -0.17981939175863548
const FF_B  = 22.23520786829821
const FF_P  = 0.36585663768350685

"""
    kappa_ff_comp(ρ, T, Ye, z2y) -> κ_ff [cm² g⁻¹]

Free–free opacity for arbitrary ion composition (`Ye = Σ Z_i Y_i`, `z2y = Σ Z_i² Y_i`),
reducing to the OPAL-fitted Kramers form for H/He (`z2y = 1`, `2 Ye = 1 + X`) and scaling
physically as `∝ Ye * Σ Z_i² Y_i` for heavy-element C/O/Si/Ni cores.
"""
@inline function kappa_ff_comp(ρ, T, Ye, z2y)
    lT = clamp(log10(T), 5.0, 9.5)
    g  = FF_G0 + FF_G1 * (lT - 7.5) + FF_G2 * (lT - 7.5)^2
    return g * 3.68e22 * (2.0 * Ye) * z2y * ρ * T^(-3.5) / (1.0 + FF_B * 2.7e11 * ρ / (T * T))^FF_P
end

"""Pure analytic high-T radiative `(κ_R, κ_P, κ_es)` [cm² g⁻¹] (no conduction)."""
@inline function kappa_high_rad(ρ, T, Ye, z2y)
    kes = kappa_es_comp(ρ, T, Ye)
    kff = kappa_ff_comp(ρ, T, Ye, z2y)
    return (kes + kff, kff, kes)
end

# ==============================================================================
# 2. Cassisi (2007) Electron Conduction & Z = 0 OPAL Table Reader
# ==============================================================================
struct StellarTable
    lkR::Array{Float64,3}
    lkP::Array{Float64,3}
    flag::Array{UInt8,3}
    lKH::Matrix{Float64}
    lKHe::Matrix{Float64}
end

const _TAB_LOCK = ReentrantLock()
const _TAB_CACHE = Dict{String,StellarTable}()

function load_stellar_table(path::String = TABLE_PATH)
    lock(_TAB_LOCK) do
        t = get(_TAB_CACHE, path, nothing)
        t === nothing || return t
        isfile(path) || error("HighTOpacity: opacity table not found at $path")
        io = IOBuffer(read(`gzip -dc $path`))
        nT, nR, nX = read(io, Int64), read(io, Int64), read(io, Int64)
        (nT == NT && nR == NR && nX == length(XNODES)) ||
            error("HighTOpacity: table shape $nT×$nR×$nX mismatch")
        rd(n) = collect(reinterpret(Float64, read(io, 8 * n)))
        lkR  = reshape(rd(nT * nR * nX), nT, nR, nX)
        lkP  = reshape(rd(nT * nR * nX), nT, nR, nX)
        flag = reshape(read(io, nT * nR * nX), nT, nR, nX)
        lKH  = reshape(rd(71 * 29), 71, 29)
        lKHe = reshape(rd(71 * 29), 71, 29)
        tab  = StellarTable(lkR, lkP, flag, lKH, lKHe)
        _TAB_CACHE[path] = tab
        return tab
    end
end

@inline _cr(p0, p1, p2, p3, t) =
    p1 + 0.5 * t * (p2 - p0 + t * (2.0 * p0 - 5.0 * p1 + 4.0 * p2 - p3 + t * (3.0 * (p1 - p2) + p3 - p0)))

@inline function _bicubic(A::Array{Float64,3}, k::Int, x, y)
    n, m = size(A, 1), size(A, 2)
    i = clamp(floor(Int, pval(x)), 1, n - 1)
    j = clamp(floor(Int, pval(y)), 1, m - 1)
    tx = x - i; ty = y - j
    i0 = max(i - 1, 1); i3 = min(i + 2, n)
    @inbounds col(jj) = (jc = clamp(jj, 1, m); _cr(A[i0, jc, k], A[i, jc, k], A[i + 1, jc, k], A[i3, jc, k], tx))
    return _cr(col(j - 1), col(j), col(j + 1), col(j + 2), ty)
end

@inline function _pchip_slope(m::Int, y)
    N = length(XNODES)
    if m == 1
        h1 = XNODES[2] - XNODES[1]; h2 = XNODES[3] - XNODES[2]
        d1 = (y(2) - y(1)) / h1; d2 = (y(3) - y(2)) / h2
        s = ((2.0 * h1 + h2) * d1 - h1 * d2) / (h1 + h2)
        return pval(s) * pval(d1) <= 0.0 ? zero(s) :
               (pval(d1) * pval(d2) <= 0.0 && abs(pval(s)) > 3.0 * abs(pval(d1)) ? 3.0 * d1 : s)
    elseif m == N
        h1 = XNODES[N] - XNODES[N - 1]; h2 = XNODES[N - 1] - XNODES[N - 2]
        d1 = (y(N) - y(N - 1)) / h1; d2 = (y(N - 1) - y(N - 2)) / h2
        s = ((2.0 * h1 + h2) * d1 - h1 * d2) / (h1 + h2)
        return pval(s) * pval(d1) <= 0.0 ? zero(s) :
               (pval(d1) * pval(d2) <= 0.0 && abs(pval(s)) > 3.0 * abs(pval(d1)) ? 3.0 * d1 : s)
    else
        hl = XNODES[m] - XNODES[m - 1]; hr = XNODES[m + 1] - XNODES[m]
        dl = (y(m) - y(m - 1)) / hl; dr = (y(m + 1) - y(m)) / hr
        pval(dl) * pval(dr) <= 0.0 && return zero(dl)
        w1 = 2.0 * hr + hl; w2 = hr + 2.0 * hl
        return (w1 + w2) / (w1 / dl + w2 / dr)
    end
end

@inline function _xinterp(y, X)
    N  = length(XNODES)
    Xv = clamp(pval(X), 0.0, 1.0)
    k  = clamp(searchsortedlast(XNODES, Xv), 1, N - 1)
    h  = XNODES[k + 1] - XNODES[k]
    Xc = pval(X) < 0.0 ? zero(X) : (pval(X) > 1.0 ? one(X) : X)
    t  = (Xc - XNODES[k]) / h
    y0 = y(k); y1 = y(k + 1)
    d0 = _pchip_slope(k, y); d1 = _pchip_slope(k + 1, y)
    t2 = t * t; t3 = t2 * t
    return (2.0 * t3 - 3.0 * t2 + 1.0) * y0 + (t3 - 2.0 * t2 + t) * h * d0 +
           (-2.0 * t3 + 3.0 * t2) * y1 + (t3 - t2) * h * d1
end

@inline function _cr_cond(M::Matrix{Float64}, x, y)
    n, m = size(M)
    j = clamp(floor(Int, pval(x)), 1, m - 1)
    i = clamp(floor(Int, pval(y)), 1, n - 1)
    tx = x - j; ty = y - i
    @inbounds row(ii) = (ic = clamp(ii, 1, n);
        _cr(M[ic, clamp(j - 1, 1, m)], M[ic, j], M[ic, j + 1], M[ic, clamp(j + 2, 1, m)], tx))
    return _cr(row(i - 1), row(i), row(i + 1), row(i + 2), ty)
end

function _log_K(M::Matrix{Float64}, lρ, lT)
    n, m = size(M)
    x = clamp((lT - CT0) / CD + 1.0, 1.0, m - 1e-9)
    y = (lρ - CRHO0) / CD + 1.0
    top = n - 1e-9
    if pval(y) > top
        return _cr_cond(M, x, top) + (_cr_cond(M, x, top) - _cr_cond(M, x, top - 1.0)) * (y - top)
    end
    return _cr_cond(M, x, max(y, one(y)))
end

@inline _wcond(lρ, lT) = _smoothstep(lρ + 6.0) * _smoothstep(lT - 4.0)

"""
    kappa_cond_comp(ρ, T, X, Y_he, z2y) -> κ_cond [cm² g⁻¹]

Electron conduction opacity from Cassisi et al. (2007) tables for H/He, extended to
heavy-ion cores (`Z > 2`) via Hubbard–Lampe `K_Z ≈ K_He * (2 / Z_eff)` resistivity scaling.
"""
function kappa_cond_comp(ρ, T, X, Y_he, z2y; tab::StellarTable = load_stellar_table())
    lT = log10(T); lρ = log10(ρ)
    iKH  = 10.0^(-_log_K(tab.lKH,  lρ, lT))
    iKHe = 10.0^(-_log_K(tab.lKHe, lρ, lT))
    # For heavy metals (Z > 2), electron-ion scattering rate scales with Σ Z_i² Y_i = z2y
    z_rem = max(z2y - X - Y_he, zero(z2y))
    iK = X * iKH + (Y_he + 0.5 * z_rem) * iKHe
    return 16.0 * SIGMA_SB * T^3 * max(iK, 1e-30) / (3.0 * ρ)
end

"""
    high_t_kappas(ρ, T, X, Y_he, Ye, z2y) -> (κ_R, κ_P, κ_E) [cm² g⁻¹]

Complete analytic high-T opacity (Klein–Nishina + ion free-free + Cassisi conduction)
for arbitrary composition `(X, Y_he, Ye, z2y)`.
"""
function high_t_kappas(ρ, T, X, Y_he, Ye, z2y; tab::StellarTable = load_stellar_table())
    κ_rad, κ_ff, _ = kappa_high_rad(ρ, T, Ye, z2y)
    lT = log10(T); lρ = log10(ρ)
    wc = _wcond(lρ, lT)
    κ_R = pval(wc) == 0.0 ? κ_rad : 1.0 / (1.0 / κ_rad + wc / kappa_cond_comp(ρ, T, X, Y_he, z2y; tab))
    return (κ_R, κ_ff, κ_ff)
end

"""
    stellar_z0_kappas(ρ, T, X) -> (κ_R, κ_P, κ_E) [cm² g⁻¹]

Metal-free `Z = 0` OPAL + Cassisi conduction + low-T continuum opacities from
`data/kaptable_stellar.bin.gz`.
"""
function stellar_z0_kappas(ρ, T, X; tab::StellarTable = load_stellar_table())
    lT = log10(T)
    lρ = log10(ρ)
    lR = lρ - 3.0 * (lT - 6.0)
    x  = clamp((lT - LT0) / DLT, 0.0, NT - 1.0 - 1e-9) + 1.0
    y  = clamp((lR - LR0) / DLR, 0.0, NR - 1.0 - 1e-9) + 1.0
    κ_rad = 10.0^_xinterp(m -> _bicubic(tab.lkR, m, x, y), X)
    κ_P   = 10.0^_xinterp(m -> _bicubic(tab.lkP, m, x, y), X)
    wc    = _wcond(lρ, lT)
    κ_R   = if pval(wc) == 0.0
        κ_rad
    else
        κ_c = kappa_cond_comp(ρ, T, X, 1.0 - X, 1.0; tab)
        1.0 / (1.0 / κ_rad + wc / κ_c)
    end
    return (κ_R, κ_P, κ_P)
end

export StellarTable, load_stellar_table,
       thermal_factor, degen_factor, kappa_es_comp, kappa_ff_comp,
       kappa_high_rad, kappa_cond_comp, high_t_kappas, stellar_z0_kappas

end # module HighTOpacity
