"""
High-temperature analytic radiative + conductive opacities and Z = 0 OPAL table reader
for Titan.jl v2 (zero ENV, thread-safe, AD-safe).

Audited physical sources and validity ranges:
- Klein–Nishina thermal scattering reduction `thermal_factor(T)`: Buchler & Yueh (1976,
  ApJ 210, 440) / Paczyński (1983, ApJ 267, 315), valid `T ≤ 10¹⁰ K`.
- Electron degeneracy suppression of Thomson scattering `degen_factor(ρ, T)`:
  Paczyński (1983, ApJ 267, 315) / Iben (1975, ApJ 196, 525), valid `ρ/T² ≲ 10⁻⁹`.
- High-T Rosseland & Planck free–free opacity `kappa_ff_comp` / `kappa_ff_planck_comp`:
  Kramers free–free Gaunt-calibrated to Z = 0 OPAL (Iglesias & Rogers 1996, ApJ 464, 943),
  valid `10⁵ K ≤ T ≤ 10⁹·⁵ K`, with exact analytical Kramers Planck/Rosseland ratio
  `KRAMERS_P_OVER_R = (15/π⁴) * (15/(4π⁴)) * 2520 * (ζ(6) + ζ(7)) = 30.26200`
  (Kippenhahn, Weigert & Weiss 2012).
- Electron conduction `kappa_cond_comp`: Cassisi et al. (2007, ApJ 661, 1094) tables for
  H and He (`log10 ρ ∈ [-6, +11.5]`, `log10 T ∈ [3.0, 10.0]`), extended to heavy-ion
  cores (`Z > 2`) via Hubbard–Lampe `∝ Σ Z_i² Y_i` resistivity scaling.
- Metal-free `Z = 0` OPAL + low-T continuum table (`data/kaptable_stellar.bin.gz`):
  `log10 T ∈ [1.5, 9.5]`, `log10 R ∈ [-15.0, +5.0]`, `X ∈ [0, 1]`.
"""
module HighTOpacity

using ..Constants: SIGMA_SB, SIGMA_T, M_AMU
using ..FermiDirac: pval
using ..FreeEnergyEOS: EOSConvergenceError

const XNODES = Float64[0.0, 0.1, 0.2, 0.35, 0.5, 0.7, 0.8, 0.9, 0.95, 1.0]
const LT0 = 1.5;    const DLT = 0.025; const NT = 321
const LR0 = -15.0;  const DLR = 0.25;  const NR = 81
const CRHO0 = -6.0; const CT0 = 3.0;   const CD = 0.25
const TABLE_PATH = normpath(joinpath(@__DIR__, "..", "..", "data", "kaptable_stellar.bin.gz"))

# Exact Kramers Planck-to-Rosseland free–free ratio:
# κ_ff,P / κ_ff,R = (15 / π⁴) * [ (15 / 4π⁴) * (7!/2) * (ζ(6) + ζ(7)) ] = 30.262003...
const KRAMERS_P_OVER_R = 30.262003

@inline _smoothstep(x) = (x = clamp(x, zero(x), one(x)); x * x * (3.0 - 2.0 * x))

# ==============================================================================
# 1. Analytic High-T Radiative Opacity (Arbitrary Composition: H/He/C/O/Si/Ni)
# ==============================================================================
"""
    thermal_factor(T)

Klein–Nishina thermal reduction factor for electron scattering
(Buchler & Yueh 1976, ApJ 210, 440; Paczyński 1983, ApJ 267, 315).
- Validity range: `T > 0` up to `10¹⁰ K` (`→ 1` for `T ≪ 4.5×10⁸ K`).
"""
@inline thermal_factor(T) = 1.0 / (1.0 + (T / 4.5e8)^0.95)

"""
    degen_factor(ρ, T)

Electron degeneracy suppression factor for electron scattering
(Paczyński 1983, ApJ 267, 315; Iben 1975, ApJ 196, 525).
- Validity range: `ρ > 0, T > 0` (`→ 1` in non-degenerate gas `ρ/T² ≪ 3.7×10⁻¹²`).
"""
@inline degen_factor(ρ, T) = 1.0 / (1.0 + 2.7e11 * ρ / (T * T))

"""
    kappa_es_comp(ρ, T, Ye) -> κ_es [cm² g⁻¹]

Klein–Nishina and degeneracy-corrected electron scattering opacity for arbitrary
electron fraction `Ye = Σ Z_i Y_i` (`Ye = (1 + X)/2` for fully ionized H/He gives
`0.2003 (1 + X)` in the Thomson limit).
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
    kappa_ff_comp(ρ, T, Ye, z2y) -> κ_ff,R [cm² g⁻¹]

Rosseland mean free–free opacity for arbitrary ion composition (`Ye = Σ Z_i Y_i`,
`z2y = Σ Z_i² Y_i`), calibrated to Z = 0 OPAL (Iglesias & Rogers 1996, ApJ 464, 943).
- Validity range: `10⁵ K ≤ T ≤ 10⁹·⁵ K` (Gaunt polynomial clamped outside `[5.0, 9.5]`).
"""
@inline function kappa_ff_comp(ρ, T, Ye, z2y)
    lT = clamp(log10(T), 5.0, 9.5)
    g  = FF_G0 + FF_G1 * (lT - 7.5) + FF_G2 * (lT - 7.5)^2
    return g * 3.68e22 * (2.0 * Ye) * z2y * ρ * T^(-3.5) / (1.0 + FF_B * 2.7e11 * ρ / (T * T))^FF_P
end

"""
    kappa_ff_planck_comp(ρ, T, Ye, z2y) -> κ_ff,P [cm² g⁻¹]

Planck mean free–free opacity (`KRAMERS_P_OVER_R * κ_ff,R`, where
`KRAMERS_P_OVER_R = 30.262003` is the exact Kramers Planck/Rosseland ratio).
"""
@inline kappa_ff_planck_comp(ρ, T, Ye, z2y) = KRAMERS_P_OVER_R * kappa_ff_comp(ρ, T, Ye, z2y)

"""
    kappa_high_rad(ρ, T, Ye, z2y) -> (κ_R, κ_P, κ_es) [cm² g⁻¹]

Pure analytic high-T radiative opacities (no conduction): Rosseland `κ_es + κ_ff,R`,
Planck `κ_ff,P = 30.262 * κ_ff,R`, and electron scattering `κ_es`.
"""
@inline function kappa_high_rad(ρ, T, Ye, z2y)
    kes   = kappa_es_comp(ρ, T, Ye)
    kff_R = kappa_ff_comp(ρ, T, Ye, z2y)
    kff_P = KRAMERS_P_OVER_R * kff_R
    return (kes + kff_R, kff_P, kes)
end

# ==============================================================================
# 2. Cassisi et al. (2007) Electron Conduction & Z = 0 OPAL Table Reader
# ==============================================================================
struct StellarTable
    lkR::Array{Float64,3}
    lkP::Array{Float64,3}
    flag::Array{UInt8,3}
    lKH::Matrix{Float64}
    lKHe::Matrix{Float64}
end

const _TAB_LOCK  = ReentrantLock()
const _TAB_CACHE = Dict{String,StellarTable}()
const _DEFAULT_STELLAR_TAB = Ref{Union{Nothing,StellarTable}}(nothing)

function load_stellar_table(path::String = TABLE_PATH)
    if path === TABLE_PATH || path == TABLE_PATH
        t0 = _DEFAULT_STELLAR_TAB[]
        t0 === nothing || return t0
    end
    lock(_TAB_LOCK) do
        t = get(_TAB_CACHE, path, nothing)
        if t !== nothing
            (path === TABLE_PATH || path == TABLE_PATH) && (_DEFAULT_STELLAR_TAB[] = t)
            return t
        end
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
        (path === TABLE_PATH || path == TABLE_PATH) && (_DEFAULT_STELLAR_TAB[] = tab)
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

# Cassisi et al. (2007) conduction table edges (71 × 29 grid, step CD in log10): log ρ ∈ [CRHO0, CRHO_TOP], log T ∈ [CT0, CT_TOP].
const CRHO_TOP = CRHO0 + 70 * CD      # = 11.5
const CT_TOP   = CT0 + 28 * CD        # = 10.0

# Bicubic interpolation strictly inside the table (callers guarantee log ρ ∈ [CRHO0, CRHO_TOP], log T ∈ [CT0, CT_TOP]).
function _log_K(M::Matrix{Float64}, lρ, lT)
    n, m = size(M)
    x = clamp((lT - CT0) / CD + 1.0, 1.0, m - 1e-9)    # closed upper edge only: the cell index of log T = CT_TOP
    y = (lρ - CRHO0) / CD + 1.0
    return _cr_cond(M, x, y)
end

"""
    kappa_cond_comp(ρ, T, X, Y_he, z2y) -> κ_cond [cm² g⁻¹]

Electron conduction opacity (`K = 16σT³/(3ρκ_cond)`) from the Cassisi et al. (2007, ApJ 661, 1094) tables for H/He,
extended to heavy-ion cores (`Z > 2`) via Hubbard–Lampe `∝ Σ Z_i² Y_i` resistivity scaling.

Table edges are explicit, there is no clamping:
- Inside the table, `log10 ρ ∈ [-6, 11.5]` and `log10 T ∈ [3, 10]`: bicubic interpolation of the tabulated values.
- Below it (`log10 ρ < -6` or `log10 T < 3`): the conductivity is exactly zero, i.e. `κ_cond = Inf` (typed, Dual partials zero;
  `electron_conduction_flux` and the TDC opacity treat it as zero flux with no 0/0).  Where this applies the conductive flux is
  <= 1e-7 of the radiative flux (measurement `/zpool/nvme/data/tabel_scratch/titan_popiii/v2prod/vef/edge_ratio.md`).
- Above it (`log10 T > 10` or `log10 ρ > 11.5`): the typed trial-failure `EOSConvergenceError` is thrown (a rejected trial);
  this takes precedence over the below-edge rule if one coordinate is above and the other below.

Physical caveat: the table assumes full ionization.  Inside the table, in partially ionized gas, it overestimates the electron
conductivity (by a factor up to 6 at ρ = 1e-2 g cm⁻³, T = 2-3e4 K, against Kumar et al. 2021, PRE 103, 063203,
bibcode 2021PhRvE.103f3203K; measurement `/zpool/nvme/data/tabel_scratch/titan_popiii/v2prod/vef/cond_lit/measure/RESULT.md`).
`conduction_table_diagnostic` (Residuals) lists such zones.
"""
function kappa_cond_comp(ρ, T, X, Y_he, z2y; tab::StellarTable = load_stellar_table())
    lT = log10(T); lρ = log10(ρ)
    if pval(lT) > CT_TOP || pval(lρ) > CRHO_TOP
        throw(EOSConvergenceError(Float64(pval(ρ)), Float64(pval(T)),
                                  Float64(max(pval(lT) - CT_TOP, pval(lρ) - CRHO_TOP)),
                                  "kappa_cond_comp: above the Cassisi table (log T > 10 or log rho > 11.5)"))
    end
    if pval(lρ) < CRHO0 || pval(lT) < CT0
        return Inf + zero(ρ * T * X * Y_he * z2y)        # zero conductivity (typed, zero partials)
    end
    iKH  = 10.0^(-_log_K(tab.lKH,  lρ, lT))
    iKHe = 10.0^(-_log_K(tab.lKHe, lρ, lT))
    z_rem = max(z2y - X - Y_he, zero(z2y))
    iK = X * iKH + (Y_he + 0.5 * z_rem) * iKHe
    return 16.0 * SIGMA_SB * T^3 * iK / (3.0 * ρ)
end

"""
    high_t_kappas(ρ, T, X, Y_he, Ye, z2y) -> (κ_R, κ_P, κ_E) [cm² g⁻¹]

Complete analytic high-T RADIATIVE opacity (Klein–Nishina + Kramers/OPAL ion free-free) for arbitrary
composition `(X, Y_he, Ye, z2y)`.  Electron conduction (`kappa_cond_comp`) is a gas-energy heat flux (Residuals), not part of the photon opacity.
"""
function high_t_kappas(ρ, T, X, Y_he, Ye, z2y; tab::StellarTable = load_stellar_table())
    κ_rad, κ_P, _ = kappa_high_rad(ρ, T, Ye, z2y)
    return (κ_rad, κ_P, κ_P)
end

"""
    stellar_z0_kappas(ρ, T, X) -> (κ_R, κ_P, κ_E) [cm² g⁻¹]

Metal-free `Z = 0` OPAL (Iglesias & Rogers 1996) RADIATIVE + low-T continuum opacities from `data/kaptable_stellar.bin.gz`.
- Validity range: `log10 T ∈ [1.5, 9.5]`, `log10 R ∈ [-15.0, +5.0]`, `X ∈ [0, 1]`.
"""
function stellar_z0_kappas(ρ, T, X; tab::StellarTable = load_stellar_table())
    lT = log10(T)
    lρ = log10(ρ)
    lR = lρ - 3.0 * (lT - 6.0)
    x  = clamp((lT - LT0) / DLT, 0.0, NT - 1.0 - 1e-9) + 1.0
    y  = clamp((lR - LR0) / DLR, 0.0, NR - 1.0 - 1e-9) + 1.0
    κ_rad = 10.0^_xinterp(m -> _bicubic(tab.lkR, m, x, y), X)
    κ_P   = 10.0^_xinterp(m -> _bicubic(tab.lkP, m, x, y), X)
    return (κ_rad, κ_P, κ_P)
end

export StellarTable, load_stellar_table, KRAMERS_P_OVER_R,
       thermal_factor, degen_factor, kappa_es_comp, kappa_ff_comp, kappa_ff_planck_comp,
       kappa_high_rad, kappa_cond_comp, CRHO0, CRHO_TOP, CT0, CT_TOP, high_t_kappas, stellar_z0_kappas

end # module HighTOpacity
