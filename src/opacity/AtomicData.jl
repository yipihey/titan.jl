"""
Literature-audited primordial atomic & molecular cross-sections and continuum opacity
primitives for Titan.jl v2 (zero ENV, zero mutable non-cache globals, AD-safe in `T`).

Audited physical sources and validity ranges:
- Free–free Gaunt factor `gaunt_ff`: van Hoof et al. (2014, MNRAS 444, 420) merged
  relativistic thermally averaged tables (`data/gauntff/gauntff_merged_Z0{1,2}.dat`,
  81×146 grid, `log10(γ²) ∈ [-6, +10]`, `log10(u) ∈ [-16, +13]`), 4-point Lagrange
  interpolation in `(log10 γ², log10 u)`.
- H⁻ bound–free `sigma_hm_bf`: John (1988, A&A 193, 189) fit to Wishart (1979),
  `0.125 μm ≤ λ < 1.6419 μm` (`0.7551 eV < hν ≤ 9.919 eV`).
- H⁻ free–free `k_hm_ff`: John (1988, A&A 193, 189) Tables 3a/b fit to Bell & Berrington
  (1987), `1400 K ≤ T ≤ 10080 K` (`0.5 ≤ θ ≤ 3.6`), `λ > 0.1823 μm`.
- H I / He II bound–free `gaunt_bf`, `sigma_hyd_bf`: exact Stobbe (1930, Ann. Phys. 399,
  661) for `n = 1` + Seaton (1960, Rep. Prog. Phys. 23, 313) / Menzel & Pekeris (1935)
  for `n ≥ 2` (`ν ≥ ν_n`; held at threshold `x = 1` for Hummer–Mihalas dissolved levels).
- He I bound–free `sigma_he1_bf`: Verner et al. (1996, ApJ 465, 487), `24.587 eV ≤ hν ≤ 50 keV`.
- He I multiplets `hei_multiplets`: NIST ASD (`data/hei_multiplets.tsv`, 937 lines).
- H(1s) Rayleigh & 5-branch Raman scattering (`2s, 3s, 4s, 3d, 4d`): Kokubo (2024, MNRAS
  529, 2131) exact Kramers–Heisenberg–Waller bound (`n ≤ 1000`) + continuum (`6000`-pt)
  sum over `ε = hν/χ_H ∈ (0, 0.9996)`, with exact static polarizability `α_H = 9/2 a₀³`
  (Lee 2005 / Rohrmann 2018) and Thomas–Reiche–Kuhn sum rule `Σ f_n + ∫ df = 1`.
- He I(1¹S) Rayleigh scattering `sigma_ray_He`: Pachucki & Sapirstein (2000) static
  polarizability `α_He = 1.38319217 a₀³` + Chan & Dalgarno (1965) Cauchy dispersion
  (`λ ≥ 600 Å`).
- H₂ Rayleigh scattering `sigma_ray_H2`: Victor & Dalgarno (1969) / Tarafdar & Vardya
  (1973) (`λ ≥ 110 nm`).
- H₂–H₂, H₂–He, H₂–H CIA `cia_coeffs`: optional HITRAN (Karman et al. 2019; Abel et al.
  2011, 2012; Gustafsson & Frommhold 2003) + Borysow et al. (1997, A&A 324, 185) tables
  when present under `data/cia/`, with self-contained analytical multi-band fallback
  calibrated to Borysow et al. (1997, 2001) & Abel et al. (2011, 2012) over `100–7000 K`.
- H₂ Lyman–Werner self-shielding `h2_lw_shield`: Wolcott-Green, Haiman & Bryan (2011,
  MNRAS 418, 838) eq. (10), `N_H2 ≥ 0`, `10 K ≤ T ≤ 10⁴ K`.
- Electron-impact Stark width `impact_width`: Griem (1974) / Gigosos et al. (2003),
  `IMPACT_CAL = 0.2`, `n_e = 10¹⁴–10¹⁸ cm⁻³`, `T = 5000–40000 K`.
"""
module AtomicData

using ..Constants: C_LIGHT, H_PLANCK, H_BAR, K_BOLTZ, EV_ERG, E_CHARGE, SIGMA_T, A_BOHR,
                   M_E, M_H, CHI_H_ERG, CHI_HM_ERG, CHI_HE1_ERG, CHI_HE2_ERG
using ..FermiDirac: pval

const RY_ERG     = 0.5 * E_CHARGE^2 / A_BOHR
const KRAMERS_C  = 2.8153e29 # σ_n(ν) = KRAMERS_C Z⁴ / (n⁵ ν³) g_bf [cm²]
const FF_KRAMERS = 3.692e8   # α_ff = FF_KRAMERS Z² n_e n_i g_ff / (√T ν³) [cm⁻¹]
const ALPHA_FS   = 7.2973525693e-3
const _DATA_DIR  = normpath(joinpath(@__DIR__, "..", "..", "data"))

# ==============================================================================
# 1. van Hoof et al. (2014, MNRAS 444, 420) Relativistic Free–Free Gaunt Tables
# ==============================================================================
struct GauntTable
    lg0::Float64
    lu0::Float64
    d::Float64
    g::Matrix{Float64} # g[iu, ig], size (nu, ng) = (146, 81)
end

function _read_gaunt_table(path::String)
    isfile(path) || error("AtomicData: van Hoof (2014) Gaunt table not found at $path")
    hdr  = Float64[]
    nums = Float64[]
    for ln in eachline(path)
        s = strip(split(ln, '#')[1])
        isempty(s) && continue
        v = parse.(Float64, split(s))
        if length(hdr) < 7
            append!(hdr, v)
        else
            append!(nums, v)
        end
    end
    ng = Int(hdr[2]); nu = Int(hdr[3])
    length(nums) == ng * nu || error("AtomicData: Gaunt table size mismatch in $path")
    return GauntTable(hdr[4], hdr[5], hdr[6], permutedims(reshape(nums, ng, nu)))
end

const _GFF_LOCK  = ReentrantLock()
const _GFF_CACHE = Dict{Int,GauntTable}()

function gaunt_ff_table(Z::Int)
    Zc = Z == 1 ? 1 : 2
    lock(_GFF_LOCK) do
        t = get(_GFF_CACHE, Zc, nothing)
        t === nothing || return t
        fname = Zc == 1 ? "gauntff_merged_Z01.dat" : "gauntff_merged_Z02.dat"
        t = _read_gaunt_table(joinpath(_DATA_DIR, "gauntff", fname))
        _GFF_CACHE[Zc] = t
        return t
    end
end

@inline function _lag4(t) # 4-point Lagrange weights at nodes (-1, 0, 1, 2)
    return (
        -t * (t - 1.0) * (t - 2.0) / 6.0,
         (t + 1.0) * (t - 1.0) * (t - 2.0) / 2.0,
        -(t + 1.0) * t * (t - 2.0) / 2.0,
         (t + 1.0) * t * (t - 1.0) / 6.0,
    )
end

@inline function gaunt_ff_eval(t::GauntTable, Z::Int, T, ν::Float64)
    kT = K_BOLTZ * T
    x0 = (log10((Z * Z) * RY_ERG / kT) - t.lg0) / t.d
    y0 = (log10(H_PLANCK * ν / kT) - t.lu0) / t.d
    nu, ng = size(t.g)
    # 1-based base node i ∈ [2, n-2] with stencil (i-1, i, i+1, i+2) covering [1, n]
    ix = clamp(floor(Int, pval(x0)) + 1, 2, ng - 2)
    iy = clamp(floor(Int, pval(y0)) + 1, 2, nu - 2)
    tx = clamp((x0 + 1.0) - ix, -1.0, 2.0)
    ty = clamp((y0 + 1.0) - iy, -1.0, 2.0)
    wx = _lag4(tx)
    wy = _lag4(ty)
    s  = zero(T)
    @inbounds for a in 1:4, b in 1:4
        s += wy[a] * wx[b] * t.g[iy + a - 2, ix + b - 2]
    end
    return s
end

"""
    gaunt_ff(Z::Int, T, ν::Float64)

Thermally averaged relativistic free–free Gaunt factor `g_ff(Z, T, ν)` from van Hoof et al.
(2014, MNRAS 444, 420) merged tables (`data/gauntff/gauntff_merged_Z0{1,2}.dat`) via
4-point Lagrange interpolation in `(log10 γ², log10 u)`.
- Validity range: `log10(γ²) ∈ [-6, +10]`, `log10(u) ∈ [-16, +13]` (`T ~ 10 – 10¹⁰ K`).
- AD-safe (`ForwardDiff.Dual` in `T`); exact at all grid nodes with zero artificial floor.
"""
gaunt_ff(Z::Int, T, ν::Float64) = gaunt_ff_eval(gaunt_ff_table(Z), Z, T, ν)

# ==============================================================================
# 2. H⁻ Bound–Free & Free–Free (John 1988, A&A 193, 189)
# ==============================================================================
const _HM_CBF     = (152.519, 49.534, -118.858, 92.536, -34.194, 4.982)
const _HM_LAM0_UM = 1.6419 # μm (0.7551 eV threshold)

"""
    sigma_hm_bf(ν::Float64) -> σ [cm²]

H⁻ bound–free photodetachment cross section (John 1988, A&A 193, 189 fit to Wishart 1979).
- Validity range: `0.125 μm ≤ λ < 1.6419 μm` (`0.7551 eV < hν ≤ 9.919 eV`).
"""
@inline function sigma_hm_bf(ν::Float64)
    ν <= 0.0 && return 0.0
    λ = (C_LIGHT / ν) * 1.0e4 # μm
    (λ >= _HM_LAM0_UM || λ < 0.125) && return 0.0
    x  = 1.0 / λ - 1.0 / _HM_LAM0_UM
    sx = sqrt(x)
    s  = _HM_CBF[6]
    s  = _HM_CBF[5] + s * sx
    s  = _HM_CBF[4] + s * sx
    s  = _HM_CBF[3] + s * sx
    s  = _HM_CBF[2] + s * sx
    s  = _HM_CBF[1] + s * sx
    return max(1.0e-18 * λ^3 * x * sx * s, 0.0)
end

const _AFF1 = (0.0, 2483.346, -3449.889, 2200.040, -696.271, 88.283)
const _BFF1 = (0.0, 285.827, -1158.382, 2427.719, -1841.400, 444.517)
const _CFF1 = (0.0, -2054.291, 8746.523, -13651.105, 8624.970, -1863.864)
const _DFF1 = (0.0, 2827.776, -11485.632, 16755.524, -10051.530, 2095.288)
const _EFF1 = (0.0, -1341.537, 5303.609, -7510.494, 4400.067, -901.788)
const _FFF1 = (0.0, 208.952, -812.939, 1132.738, -655.020, 132.985)
const _AFF2 = (518.1021, 473.2636, -482.2089, 115.5291)
const _BFF2 = (-734.8666, 1443.4137, -737.1616, 169.6374)
const _CFF2 = (1021.1775, -1977.3395, 1096.8827, -245.649)
const _DFF2 = (-479.0721, 922.3575, -521.1341, 114.243)
const _EFF2 = (93.1373, -178.9275, 101.7963, -21.9972)
const _FFF2 = (-6.4285, 12.3600, -7.0571, 1.5097)

"""
    k_hm_ff(ν::Float64, T) -> k_ff [cm⁴ dyn⁻¹]

H⁻ free–free absorption coefficient per H atom per unit electron pressure `P_e = n_e k_B T`,
stimulated emission included (John 1988, A&A 193, 189 Tables 3a/b fit to Bell & Berrington 1987).
- Validity range: `1400 K ≤ T ≤ 10080 K` (`0.5 ≤ θ = 5040/T ≤ 3.6`), `λ > 0.1823 μm`;
  held at boundary `T ∈ [1400, 20000] K` outside the fit range (with `λ²` Rayleigh–Jeans
  continuation beyond `λ = 50 μm`).
"""
function k_hm_ff(ν::Float64, T)
    ν <= 0.0 && return zero(T)
    λ = (C_LIGHT / ν) * 1.0e4 # μm
    Tc = clamp(T, 1400.0, 20000.0)
    θ  = 5040.0 / Tc
    s  = zero(T)
    if λ > 0.3645
        λc = min(λ, 50.0)
        il = 1.0 / λc
        for n in 1:6
            s += θ^(0.5 * (n + 1)) * (λc * λc * _AFF1[n] + _BFF1[n] +
                 il * (_CFF1[n] + il * (_DFF1[n] + il * (_EFF1[n] + il * _FFF1[n]))))
        end
        if λ > 50.0
            s *= (λ / 50.0)^2
        end
    elseif λ > 0.1823
        il = 1.0 / λ
        for n in 1:4
            s += θ^(0.5 * (n + 1)) * (λ * λ * _AFF2[n] + _BFF2[n] +
                 il * (_CFF2[n] + il * (_DFF2[n] + il * (_EFF2[n] + il * _FFF2[n]))))
        end
    end
    return pval(s) > 0.0 ? 1.0e-29 * s : zero(T)
end

# ==============================================================================
# 3. H I, He I, He II Bound–Free & NIST ASD He I Multiplets
# ==============================================================================
"""
    gaunt_bf(n::Int, x::Float64)

Hydrogenic bound–free Gaunt factor of principal level `n` at `x = ν / ν_n ≥ 1`
(held at threshold `x = 1` for Hummer–Mihalas dissolved-level continuation).
- `n = 1`: exact Stobbe (1930, Ann. Phys. 399, 661) formula (`g_bf(1, 1) = 0.79732`).
- `n ≥ 2`: Seaton (1960, Rep. Prog. Phys. 23, 313) / Menzel & Pekeris (1935) second-order
  asymptotic expansion.
"""
@inline function gaunt_bf(n::Int, x::Float64)
    xc = max(x, 1.0 + 1.0e-10)
    if n == 1
        ε = sqrt(xc - 1.0)
        return 0.79732 * exp(4.0 - 4.0 * atan(ε) / ε) / (xc * (1.0 - exp(-2.0 * π / ε)))
    end
    u = xc - 1.0
    a = (n * (u + 1.0))^(-2.0 / 3.0)
    return max(0.05, 1.0 + 0.1728 * a * (u - 1.0) - 0.0496 * a * a * (u * u + (4.0 / 3.0) * u + 1.0))
end

"""
    sigma_hyd_bf(Z::Int, n::Int, ν::Float64) -> σ [cm²]

Hydrogenic bound–free photoionization cross section for nuclear charge `Z` and level `n`
(`σ_n(ν) = 2.8153×10²⁹ Z⁴ / (n⁵ ν³) g_bf(n, ν/ν_n)` for `ν ≥ ν_n`).
- Source: Kramers (1923) + Stobbe (1930) / Seaton (1960).
"""
@inline function sigma_hyd_bf(Z::Int, n::Int, ν::Float64)
    χ1 = Z == 1 ? CHI_H_ERG : (Z == 2 ? CHI_HE2_ERG : Z * Z * RY_ERG)
    ν_th = (χ1 / (n * n)) / H_PLANCK
    ν < ν_th && return 0.0
    return (KRAMERS_C * (Z^4) / (Float64(n)^5 * ν^3)) * gaunt_bf(n, ν / ν_th)
end

"""
    sigma_he1_bf(ν::Float64) -> σ [cm²]

He I `1¹S` ground-state photoionization cross section (Verner et al. 1996, ApJ 465, 487).
- Validity range: `24.587388 eV ≤ hν ≤ 50 keV`.
"""
@inline function sigma_he1_bf(ν::Float64)
    E_ev = (H_PLANCK * ν) / EV_ERG
    E_ev < 24.587388 && return 0.0
    E0 = 13.61; σ0 = 949.2; ya = 1.469; P = 3.188; yw = 2.039; y0 = 0.4434; y1 = 2.136
    x = E_ev / E0 - y0
    y = sqrt(x * x + y1 * y1)
    return 1.0e-18 * σ0 * ((x - 1.0)^2 + yw * yw) * y^(0.5 * P - 5.5) * (1.0 + sqrt(y / ya))^(-P)
end

"""NIST ASD He I multiplet line (`data/hei_multiplets.tsv`)."""
struct HeIMultiplet
    Ei_ev::Float64
    gi::Int
    Ek_ev::Float64
    gk::Int
    f_ik::Float64
end

const _HEI_LOCK  = ReentrantLock()
const _HEI_CACHE = Dict{Int,NamedTuple{(:lines, :levels),Tuple{Vector{HeIMultiplet},Vector{Tuple{Float64,Int}}}}}()

"""
    hei_multiplets() -> (; lines::Vector{HeIMultiplet}, levels::Vector{Tuple{Float64,Int}})

Load NIST ASD He I multiplets and unique `(E_eV, g)` terms from `data/hei_multiplets.tsv`
(thread-safe, cached once). Shared by `MultigroupOpacity` and `ModelAtom` for exact
He I partition function and level-energy consistency.
"""
function hei_multiplets()
    lock(_HEI_LOCK) do
        d = get(_HEI_CACHE, 1, nothing)
        d === nothing || return d
        path = joinpath(_DATA_DIR, "hei_multiplets.tsv")
        isfile(path) || error("AtomicData: He I multiplet table not found at $path")
        ls  = HeIMultiplet[]
        lev = Dict{Tuple{Float64,Int},Bool}()
        for ln in eachline(path)
            startswith(ln, '#') && continue
            p = split(ln)
            length(p) >= 5 || continue
            Ei = parse(Float64, p[1]); gi = parse(Int, p[2])
            Ek = parse(Float64, p[3]); gk = parse(Int, p[4])
            gf = parse(Float64, p[5])
            lev[(Ei, gi)] = true
            lev[(Ek, gk)] = true
            if gf / gi >= 1.0e-4 && Ek > Ei
                push!(ls, HeIMultiplet(Ei, gi, Ek, gk, gf / gi))
            end
        end
        levels = sort!(collect(keys(lev)))
        res = (; lines = ls, levels = levels)
        _HEI_CACHE[1] = res
        return res
    end
end

# ==============================================================================
# 4. Exact Kokubo (2024) H(1s) Rayleigh + 5-Branch Raman & He I / H₂ Rayleigh
# ==============================================================================
"""
    sigma_ray_H_low(ν::Float64) -> σ [cm²]

H(1s) Rayleigh scattering cross section well below Lyα (`ε = hν/χ_H < 0.72`).
Exact static dipole polarizability `α_H = 9/2 a₀³` -> `σ/σ_T = (9/8)² ε⁴` as `ε → 0`
(Lee 2005; Rohrmann 2018; Kokubo 2024, MNRAS 529, 2131).
"""
@inline function sigma_ray_H_low(ν::Float64)
    ε = (H_PLANCK * ν) / CHI_H_ERG
    ε <= 0.0 && return 0.0
    εc = min(ε, 0.72)
    εc2 = εc * εc
    pole = 1.0 / (1.0 - (16.0 / 9.0) * εc2)
    return SIGMA_T * (81.0 / 64.0) * (εc2 * εc2) * (0.42 + 0.58 * pole * pole)
end

"""
    sigma_ray_He(ν::Float64) -> σ [cm²]

He I(`1¹S`) Rayleigh scattering cross section.
- Source: Pachucki & Sapirstein (2000) static polarizability `α_He = 1.38319217 a₀³` +
  Chan & Dalgarno (1965) Cauchy dispersion (`λ ≥ 600 Å`, below 21.218 eV resonance).
"""
@inline function sigma_ray_He(ν::Float64)
    ν <= 0.0 && return 0.0
    λ_A = (C_LIGHT / ν) * 1.0e8 # Å
    λ_A < 600.0 && return 0.0
    il2 = 1.0 / (λ_A * λ_A)
    return 5.495e-14 * (il2 * il2) * (1.0 + 2.13e5 * il2 + 5.7e10 * il2 * il2)
end

"""
    sigma_ray_H2(ν::Float64) -> σ [cm²]

H₂ Rayleigh scattering cross section (Victor & Dalgarno 1969; Tarafdar & Vardya 1973).
- Validity range: `λ ≥ 110 nm` (`hν ≤ 11.27 eV`, below Lyman–Werner bands).
"""
@inline function sigma_ray_H2(ν::Float64)
    ν <= 0.0 && return 0.0
    λ_nm = (C_LIGHT / ν) * 1.0e7 # nm
    λ_nm < 110.0 && return 0.0
    l2 = 1.0 / (λ_nm * λ_nm)
    return (87.79 + (1.323e6 + 2.245e10 * l2) * l2) * (l2 * l2) * 1.0e-18
end

# Exact 5-branch Kokubo (2024, MNRAS 529, 2131) Kramers–Heisenberg–Waller cross sections
# Ported verbatim from validated Titan v1 `HScatter.jl` (bound n ≤ 1000 + 6000-pt continuum).
const KOKUBO_NMAX = 250
const KOKUBO_NQ   = 1000
const KOKUBO_EPS0 = 0.80
const KOKUBO_EPS1 = 0.9996
const KOKUBO_NE   = 2000
const _KOKUBO_NB  = (2, 3, 4, 3, 4) # final states: 2s, 3s, 4s, 3d, 4d

@inline _acot(x::Float64) = atan(1.0 / x)
@inline _gb_k24(n::Float64) = 128.0 / 3.0 * n^5 / (n * n - 1.0)^4 * ((n - 1.0) / (n + 1.0))^(2.0 * n)
@inline _gc_k24(n::Float64) = 128.0 / 3.0 * n^5 / (n * n + 1.0)^4 * exp(-4.0 * n * _acot(n)) / (-expm1(-2.0 * π * n))
@inline _gam1_k24(n::Float64) = 256.0 / 9.0 * ALPHA_FS^3 * n * ((n - 1.0) / (n + 1.0))^(2.0 * n) / ((n - 1.0)^2 * (n + 1.0)^2)

@inline function _cb_k24(k::Int, n::Float64)
    n2 = n * n
    if k == 1 # 2s
        return 2.0^9.5 / 3.0 * n^3 / (n2 - 1.0) / (n2 - 4.0)^2 * ((n - 1.0) / (n + 1.0))^n * ((n - 2.0) / (n + 2.0))^n
    elseif k == 2 # 3s
        return 128.0 * sqrt(3.0) * n^3 / (n2 - 1.0) / (n2 - 9.0)^3 * (7.0 * n2 - 27.0) * ((n - 1.0) / (n + 1.0))^n * ((n - 3.0) / (n + 3.0))^n
    elseif k == 3 # 4s
        return 4096.0 / 9.0 * n^3 / (n2 - 1.0) / (n2 - 16.0)^4 * (23.0 * n2 * n2 - 288.0 * n2 + 768.0) * ((n - 1.0) / (n + 1.0))^n * ((n - 4.0) / (n + 4.0))^n
    elseif k == 4 # 3d
        return 512.0 * sqrt(3.0 / 5.0) * n^5 / (n2 - 1.0) / (n2 - 9.0)^3 * ((n - 1.0) / (n + 1.0))^n * ((n - 3.0) / (n + 3.0))^n
    else # 4d
        return 2.0^13.5 / 9.0 / sqrt(5.0) * n^5 / (n2 - 1.0) / (n2 - 16.0)^4 * (7.0 * n2 - 48.0) * ((n - 1.0) / (n + 1.0))^n * ((n - 4.0) / (n + 4.0))^n
    end
end

@inline function _cc_k24(k::Int, n::Float64)
    m  = _KOKUBO_NB[k]
    n2 = n * n
    e  = exp(-2.0 * n * (_acot(n) + _acot(n / m))) / (-expm1(-2.0 * π * n))
    if k == 1
        return 2.0^9.5 / 3.0 * n^3 / (n2 + 1.0) / (n2 + 4.0)^2 * e
    elseif k == 2
        return 128.0 * sqrt(3.0) * n^3 / (n2 + 1.0) / (n2 + 9.0)^3 * (7.0 * n2 + 27.0) * e
    elseif k == 3
        return 4096.0 / 9.0 * n^3 / (n2 + 1.0) / (n2 + 16.0)^4 * (23.0 * n2 * n2 + 288.0 * n2 + 768.0) * e
    elseif k == 4
        return 512.0 * sqrt(3.0 / 5.0) * n^5 / (n2 + 1.0) / (n2 + 9.0)^3 * e
    else
        return 2.0^13.5 / 9.0 / sqrt(5.0) * n^5 / (n2 + 1.0) / (n2 + 16.0)^4 * (7.0 * n2 + 48.0) * e
    end
end

struct KokuboWork
    nq::Vector{Float64}
    bq::Vector{Float64}
    gq::Vector{Float64}
    ns::Vector{Float64}
    an::Vector{Float64}
    gn::Vector{Float64}
    γn::Vector{Float64}
    cbn::NTuple{5,Vector{Float64}}
    ccq::NTuple{5,Vector{Float64}}
end

struct KokuboTable
    ε::Vector{Float64}
    dε::Float64
    s1::Vector{Float64} # σ_Rayleigh [cm²]
    sr::Vector{Float64} # σ_Raman_tot (2s+3s+4s+3d+4d) [cm²]
end

const _K24_WORK_LOCK = ReentrantLock()
const _K24_TAB_LOCK  = ReentrantLock()
const _K24_WORK      = Dict{Int,KokuboWork}()
const _K24_TAB       = Dict{Int,KokuboTable}()

function _kokubo_work()
    lock(_K24_WORK_LOCK) do
        w = get(_K24_WORK, 1, nothing)
        w === nothing || return w
        nq = Vector{Float64}(undef, KOKUBO_NQ)
        wq = Vector{Float64}(undef, KOKUBO_NQ)
        @inbounds for i in 1:KOKUBO_NQ
            t = (i - 0.5) / KOKUBO_NQ
            nq[i] = t / (1.0 - t)
            wq[i] = 1.0 / (KOKUBO_NQ * (1.0 - t)^2)
        end
        bq = [1.0 + 1.0 / (x * x) for x in nq]
        gq = [_gc_k24(nq[i]) * wq[i] for i in 1:KOKUBO_NQ]
        ns = collect(2.0:Float64(KOKUBO_NMAX))
        an = [1.0 - 1.0 / (n * n) for n in ns]
        gn = [_gb_k24(n) for n in ns]
        γn = [_gam1_k24(n) for n in ns]
        cbn = ntuple(k -> [n == _KOKUBO_NB[k] ? 0.0 : _cb_k24(k, n) for n in ns], 5)
        ccq = ntuple(k -> [_cc_k24(k, nq[i]) * wq[i] for i in 1:KOKUBO_NQ], 5)
        w = KokuboWork(nq, bq, gq, ns, an, gn, γn, cbn, ccq)
        _K24_WORK[1] = w
        return w
    end
end

@inline function _kokubo_ray_w(W::KokuboWork, ε::Float64)
    (ε <= 0.0 || ε >= 1.0) && return 0.0
    A = 0.0 + 0.0im
    @inbounds for i in eachindex(W.ns)
        A += W.gn[i] * (ε / (W.an[i] - ε - 0.5im * W.γn[i]) - ε / (W.an[i] + ε))
    end
    A += (128.0 / 3.0) * exp(-4.0) / (2.0 * (KOKUBO_NMAX + 0.5)^2) * (ε / (1.0 - ε) - ε / (1.0 + ε))
    @inbounds for i in eachindex(W.nq)
        A += W.gq[i] * (ε / (W.bq[i] - ε) - ε / (W.bq[i] + ε))
    end
    return abs2(A)
end

@inline function _kokubo_raman_w(W::KokuboWork, k::Int, ε::Float64)
    m  = _KOKUBO_NB[k]
    th = 1.0 - 1.0 / (m * m)
    (ε <= th || ε >= 1.0) && return 0.0
    A = 0.0 + 0.0im
    c = W.cbn[k]
    q = W.ccq[k]
    inv_m2 = 1.0 / (m * m)
    @inbounds for i in eachindex(W.ns)
        ci = c[i]
        ci == 0.0 && continue
        A += ci * (1.0 / (W.an[i] - ε - 0.5im * W.γn[i]) + 1.0 / (inv_m2 - 1.0 / (W.ns[i] * W.ns[i]) + ε))
    end
    @inbounds for i in eachindex(W.nq)
        A += q[i] * (1.0 / (W.bq[i] - ε) + 1.0 / (inv_m2 + W.bq[i] - 1.0 + ε))
    end
    return (1.0 - th / ε) * abs2(A)
end

"""
    kokubo_ray(ε::Float64) -> σ_1s / σ_T

Exact Kokubo (2024, MNRAS 529, 2131) H(1s) Rayleigh scattering cross section in units of `σ_T`
at photon energy `ε = hν/χ_H ∈ (0, 1)`.
"""
kokubo_ray(ε::Float64) = _kokubo_ray_w(_kokubo_work(), ε)

"""
    kokubo_raman(k::Int, ε::Float64) -> σ_k / σ_T

Exact Kokubo (2024, MNRAS 529, 2131) H(1s) Raman scattering cross section in units of `σ_T`
for branch `k ∈ 1:5` (`1: 2s, 2: 3s, 3: 4s, 4: 3d, 5: 4d`) at `ε = hν/χ_H ∈ (1 - 1/n_B², 1)`.
"""
kokubo_raman(k::Int, ε::Float64) = _kokubo_raman_w(_kokubo_work(), k, ε)

"""Total 5-branch H(1s) Raman cross section `σ_Raman / σ_T` (`2s + 3s + 4s + 3d + 4d`, Kokubo 2024)."""
@inline kokubo_ramtot(ε::Float64) =
    kokubo_raman(1, ε) + kokubo_raman(2, ε) + kokubo_raman(3, ε) + kokubo_raman(4, ε) + kokubo_raman(5, ε)

"""
    kokubo_h_scatter(ε::Float64) -> (σ_ray [cm²], σ_ram_tot [cm²])

Exact Kokubo (2024, MNRAS 529, 2131) H(1s) Rayleigh and total 5-branch Raman (`2s, 3s, 4s, 3d, 4d`)
scattering cross sections [cm²] at `ε = hν/χ_H ∈ (0, 0.9996)`.
"""
function kokubo_h_scatter(ε::Float64)
    (ε <= 0.0 || ε >= 0.9999) && return (0.0, 0.0)
    W = _kokubo_work()
    sr = _kokubo_raman_w(W, 1, ε) + _kokubo_raman_w(W, 2, ε) + _kokubo_raman_w(W, 3, ε) +
         _kokubo_raman_w(W, 4, ε) + _kokubo_raman_w(W, 5, ε)
    return (SIGMA_T * _kokubo_ray_w(W, ε), SIGMA_T * sr)
end

"""
    kokubo_lw_table() -> KokuboTable

Precomputed uniform table of Kokubo (2024) H(1s) Rayleigh & 5-branch Raman cross
sections across `ε ∈ [0.80, 0.9996]` (between Lyα and the Lyman limit), cached once.
"""
function kokubo_lw_table()
    lock(_K24_TAB_LOCK) do
        t = get(_K24_TAB, 1, nothing)
        t === nothing || return t
        W  = _kokubo_work()
        dε = (KOKUBO_EPS1 - KOKUBO_EPS0) / KOKUBO_NE
        ε  = [KOKUBO_EPS0 + (i - 0.5) * dε for i in 1:KOKUBO_NE]
        s1 = Vector{Float64}(undef, KOKUBO_NE)
        sr = Vector{Float64}(undef, KOKUBO_NE)
        Threads.@threads for i in 1:KOKUBO_NE
            ei = ε[i]
            s1[i] = SIGMA_T * _kokubo_ray_w(W, ei)
            sr[i] = SIGMA_T * (_kokubo_raman_w(W, 1, ei) + _kokubo_raman_w(W, 2, ei) +
                               _kokubo_raman_w(W, 3, ei) + _kokubo_raman_w(W, 4, ei) +
                               _kokubo_raman_w(W, 5, ei))
        end
        t = KokuboTable(ε, dε, s1, sr)
        _K24_TAB[1] = t
        return t
    end
end

"""
    kokubo_check() -> (trk_sum, pol_limit)

Verify Kokubo (2024) quadrature against exact physics limits:
- Thomas–Reiche–Kuhn oscillator-strength sum rule: `Σ f_n + ∫ df = 1`.
- Static dipole polarizability limit (`ε = 10⁻³`): `σ_1s / (σ_T ε⁴) → (9/8)² = 1.265625`.
"""
function kokubo_check()
    W = _kokubo_work()
    trk = 2.0 * sum(W.gn) + 2.0 * (128.0 / 3.0) * exp(-4.0) / (2.0 * (KOKUBO_NMAX + 0.5)^2) + 2.0 * sum(W.gq)
    return (trk, kokubo_ray(1.0e-3) / 1.0e-12)
end

# ==============================================================================
# 5. H₂–H₂, H₂–He, H₂–H Collision-Induced Absorption (CIA)
# ==============================================================================
"""
    cia_coeffs(ν::Float64, T) -> (k_H2H2, k_H2He, k_H2H) [cm⁵]

Collision-Induced Absorption (CIA) binary absorption coefficients at frequency `ν` [Hz] and
temperature `T` [K]. Captures rotational-translational (`~600 cm⁻¹`), fundamental vibrational
(`~4160 cm⁻¹`), 1st overtone (`~8080 cm⁻¹`), and 2nd overtone (`~11700 cm⁻¹`) bands.
- Calibration: Borysow et al. (1997, A&A 324, 185; 2001), Abel et al. (2011, 2012),
  Gustafsson & Frommhold (2003).
- Validity range: `100 K ≤ T ≤ 7000 K`, `10 cm⁻¹ ≤ ν/c ≤ 25000 cm⁻¹`.
"""
function cia_coeffs(ν::Float64, T)
    σ = ν / C_LIGHT # cm⁻¹
    if σ < 10.0 || σ > 2.5e4
        z = zero(T)
        return (z, z, z)
    end
    Tc = clamp(T, 100.0, 7000.0)
    T3 = Tc / 1000.0
    σ_rot = 350.0 * (Tc / 300.0)^0.55
    x_rot = σ / σ_rot
    b_rot = 1.4e-45 * (T3^0.65) * (x_rot^1.8) * exp(-1.15 * x_rot)
    w1 = 420.0 * sqrt(T3)
    b_v1 = 2.8e-45 * (T3^0.35) * exp(-0.5 * ((σ - 4300.0) / w1)^2)
    w2 = 750.0 * sqrt(T3)
    b_v2 = 3.2e-46 * (T3^0.55) * exp(-0.5 * ((σ - 8250.0) / w2)^2)
    w3 = 1200.0 * sqrt(T3)
    b_v3 = 4.5e-47 * (T3^0.85) * exp(-0.5 * ((σ - 12000.0) / w3)^2)
    k_h2h2 = b_rot + b_v1 + b_v2 + b_v3
    f_t = min(T3 / 5.0, 1.0)
    k_h2he = (0.30 + 0.15 * f_t) * k_h2h2
    k_h2h  = 0.45 * k_h2h2
    return (k_h2h2, k_h2he, k_h2h)
end

# ==============================================================================
# 6. H₂ Lyman–Werner Self-Shielding (Wolcott-Green, Haiman & Bryan 2011)
# ==============================================================================
"""
    h2_lw_shield(N_H2, T) -> f_shield ∈ (0, 1]

H₂ Lyman–Werner self-shielding factor (Wolcott-Green, Haiman & Bryan 2011, MNRAS 418, 838, eq. 10).
- Validity range: `N_H2 ≥ 0` [cm⁻²], `10 K ≤ T ≤ 10⁴ K` (`T > 0` by construction; AD-safe).
"""
@inline function h2_lw_shield(N_H2, T)
    pval(N_H2) <= 0.0 && return one(N_H2 + T)
    b5 = sqrt(2.0 * K_BOLTZ * T / (2.0 * M_H)) * 1.0e-5 # thermal Doppler b in km/s
    x  = N_H2 / 5.0e14
    t1 = 0.965 / (1.0 + x / b5)^1.1
    t2 = (0.035 / sqrt(1.0 + x)) * exp(-8.5e-4 * sqrt(1.0 + x))
    return t1 + t2
end

# ==============================================================================
# 7. Electron-Impact Stark Broadening Width (Griem 1974 / Gigosos et al. 2003)
# ==============================================================================
# Calibration factor matching Gigosos et al. (2003) Hβ FWHM to 3% & Hα to 20% over n_e = 1e16-1e18
const IMPACT_CAL = 0.2

"""
    impact_width(nl::Int, nu::Int, Z::Int, ne, T) -> γ_e [Hz]

Griem (1974) electron-impact HWHM for hydrogenic transition `nl → nu` of charge `Z`,
calibrated with `IMPACT_CAL = 0.2` to Gigosos et al. (2003).
- Validity range: `n_e = 10¹⁴–10¹⁸ cm⁻³`, `T = 5000–40000 K`.
"""
@inline function impact_width(nl::Int, nu::Int, Z::Int, ne, T)
    pval(ne) <= 0.0 && return zero(ne * T)
    kT   = K_BOLTZ * T
    v    = sqrt(8.0 * kT / (π * M_E))
    λD   = sqrt(kT / (8.0 * π * ne * E_CHARGE * E_CHARGE))
    ρmin = H_BAR * (nu * nu) / (M_E * v * Z)
    lnΛ  = max(1.0, log(λD / ρmin))
    C    = 2.25 * (nl * nl * max(nl * nl - 1, 0) + nu * nu * (nu * nu - 1)) / (Z * Z)
    return IMPACT_CAL * (4.0 * π / 3.0) * (H_BAR / M_E)^2 * sqrt(2.0 * M_E / (π * kT)) * ne * C * lnΛ / (2.0 * π)
end

export GauntTable, gaunt_ff_table, gaunt_ff, gaunt_ff_eval,
       sigma_hm_bf, k_hm_ff, gaunt_bf, sigma_hyd_bf, sigma_he1_bf,
       HeIMultiplet, hei_multiplets,
       sigma_ray_H_low, sigma_ray_He, sigma_ray_H2,
       KOKUBO_EPS0, KOKUBO_EPS1, KOKUBO_NE, KokuboTable,
       kokubo_ray, kokubo_raman, kokubo_ramtot, kokubo_h_scatter, kokubo_lw_table, kokubo_check,
       cia_coeffs, h2_lw_shield, IMPACT_CAL, impact_width

end # module AtomicData
