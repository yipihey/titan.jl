"""
Validated non-LTE atomic models (H I, He I, He II) for Titan.jl v2: ports Titan v1's
CHIANTI v10.1 + exact `l`-resolved hydrogenic + 99-term He I `ModelAtom.jl` and unifies
them with `FreeEnergyEOS` Potekhin (1996) unbounding and exact detailed balance.

Audited physical sources and validity ranges:
- Exact hydrogenic radial dipole integrals & oscillator strengths `hyd_f`, `hyd_f_nl`,
  `hyd_A_nl`: Gordon (1929) / Bethe & Salpeter (1957) exact Laguerre polynomial sums
  (`n ≤ 12, np ≤ 40`) + Menzel & Pekeris (1935) Kramers–Gaunt expansion (`np > 40`).
- Exact `l`-resolved hydrogenic bound–free cross sections `hyd_sigma_nl`: Gordon/Pfaff
  finite-polynomial dipole matrix elements normalized to Stobbe (1930) / Seaton (1960).
- Two-photon `2s → 1s` decay: `A_2γ = 8.2291 Z⁶ s⁻¹` (Nussbaumer & Schmutz 1984).
- Proton `l`-mixing (`Δn = 0, Δl = ±1`): Pengelly & Seaton (1964, MNRAS 127, 165) eq. (43).
- Electron-impact collisional excitation/ionization:
  - CHIANTI v10.1 (`data/chianti/{h_1,he_1,he_2}.{elvlc,scups,wgfa}`): Anderson et al.
    (2002) H I, Ballance He II, Sawey & Berrington (1993) / Bray et al. (2000) He I,
    interpolated via Burgess & Tully (1992) scaled natural cubic splines.
  - Johnson (1972, ApJ 174, 227) eqs. (36, 39) for all `n ≥ 2` and ionization.
  - Voronov (1997, ADNDT 65, 1) for He I `1¹S` collisional ionization.
  - Verner et al. (1996, ApJ 465, 487) for He I `1¹S` photoionization.
- Pressure ionization / unbounding: `FreeEnergyEOS` Potekhin (1996) volumes `v_ub`,
  entering bound–bound and bound–free transitions via `exp(-nc * (v_u - v_l))` so LTE
  populations match `FreeEnergyEOS` to machine precision with zero underflow.
- Runtime cooling `atomic_line_cooling`: exact 2-level balance for H I Lyα (10.20 eV,
  `g_opt`), He I `1¹S → 2¹P` (21.22 eV, `g_hi`), and He II Lyα (40.81 eV, `g_he1`) with
  exact linear LTE thermalization `(1 - E_g / E_eq,g)` (zero rational distortion).
"""
module ModelAtom

using LinearAlgebra
using ForwardDiff
using ..Constants: C_LIGHT, H_PLANCK, K_BOLTZ, EV_ERG, E_CHARGE, M_E, M_H, M_P, M_HE, A_BOHR, A_RAD,
                   CHI_H_ERG, CHI_HE1_ERG, CHI_HE2_ERG, DEFAULT_MG6_EDGES_EV
using ..FermiDirac: pval
using ..MultigroupRad: planck_frac_scaled
using ..FreeEnergyEOS: HI_DATA, HEI_DATA, HEII_DATA, potekhin_ln_w_ratio, lnZ_atom, _lnZ_ideal
using ..AtomicData: KRAMERS_C, gaunt_bf, sigma_hyd_bf, sigma_he1_bf

const ACOEF    = 8.0 * π^2 * E_CHARGE^2 / (M_E * C_LIGHT^3) # 7.422e-22 [s⁻¹ Hz⁻²]
const BCOEF    = π * E_CHARGE^2 / (M_E * C_LIGHT)           # 0.02654 [cm² Hz]
const RY_ERG   = 0.5 * E_CHARGE^2 / A_BOHR
const _CHIANTI_DIR = normpath(joinpath(@__DIR__, "..", "..", "data", "chianti"))

struct Level
    E::Float64     # excitation energy above ground state [erg]
    g::Float64     # statistical weight
    χ::Float64     # ionization energy from this level [erg]
    v_ub::Float64  # Potekhin unbounding volume [cm³] (consistent with FreeEnergyEOS)
    label::String
end

struct AtomModel
    name::String
    Z::Int                              # 1: H I, 2: He II, 0: He I
    levels::Vector{Level}
    gplus::Float64                      # statistical weight of next ion's ground state
    f::Matrix{Float64}                  # absorption oscillator strengths f[l, u] (l < u)
    A::Matrix{Float64}                  # spontaneous rates A[u, l] [s⁻¹]
    A2::Vector{Tuple{Int,Int,Float64}}  # two-photon decays (u, l, A_2γ)
    σ::Vector{Function}                 # bound–free σ_i(ν) [cm²]
    qexc::Function                      # (l, u, T) or (l, u, T, ne) for :lres -> [cm³ s⁻¹]
    qion::Function                      # (i, T) -> [cm³ s⁻¹]
    coll::Symbol                        # :chianti, :johnson, :lres, :approx
end

@inline nlev(a::AtomModel) = length(a.levels)
@inline νline(a::AtomModel, l::Int, u::Int) = (a.levels[u].E - a.levels[l].E) / H_PLANCK
@inline _lam_e3(T) = (H_PLANCK * H_PLANCK / (2.0 * π * M_E * K_BOLTZ * T))^1.5

# ==============================================================================
# 1. Exact Hydrogenic Radial Dipoles, Oscillator Strengths & l-Resolved σ_{nl}
# ==============================================================================
"""Abramowitz & Stegun (5.1.53 / 5.1.56) exponential integral `e^y E₁(y)` (AD-safe)."""
@inline function expE1(y)
    yv = pval(y)
    if yv <= 1.0
        E1 = -log(y) - 0.57721566 + 0.99999193 * y - 0.24991055 * y^2 +
             0.05519968 * y^3 - 0.00976004 * y^4 + 0.00107857 * y^5
        return exp(y) * E1
    end
    return (y * y + 2.334733 * y + 0.250621) / ((y * y + 3.330657 * y + 1.681534) * y)
end

const _FACT = Float64[1.0; cumprod(Float64.(1:60))]
@inline _fact(m::Int) = _FACT[m + 1]
@inline _binom(n::Int, k::Int) = _fact(n) / (_fact(k) * _fact(n - k))

"""
Exact hydrogenic radial dipole integral `∫₀^∞ r³ R_{n1,l1}(r) R_{n2,l2}(r) dr` [units of `a₀ / Z`]
via exact closed-form Laguerre coefficient sum in BigFloat (Gordon 1929 / Bethe & Salpeter 1957).
"""
function _hyd_radial_dipole(n1::Int, l1::Int, n2::Int, l2::Int)
    setprecision(BigFloat, 256) do
        a  = big(1) / n1 + big(1) / n2
        k1 = n1 - l1 - 1; α1 = 2 * l1 + 1
        k2 = n2 - l2 - 1; α2 = 2 * l2 + 1
        N1 = sqrt((big(2) / n1)^3 * factorial(big(k1)) / (2 * n1 * factorial(big(n1 + l1))))
        N2 = sqrt((big(2) / n2)^3 * factorial(big(k2)) / (2 * n2 * factorial(big(n2 + l2))))
        acc = big(0.0)
        for j1 in 0:k1
            c1 = ((-1)^j1 * binomial(big(k1 + α1), big(k1 - j1)) / factorial(big(j1))) * (big(2) / n1)^(l1 + j1)
            for j2 in 0:k2
                c2 = ((-1)^j2 * binomial(big(k2 + α2), big(k2 - j2)) / factorial(big(j2))) * (big(2) / n2)^(l2 + j2)
                p = 3 + l1 + j1 + l2 + j2
                acc += c1 * c2 * factorial(big(p)) / (a^(p + 1))
            end
        end
        return Float64(N1 * N2 * acc)
    end
end

"""Exact hydrogenic `l`-resolved oscillator strength `f(nl, ll → nu, lu)` (independent of Z)."""
function hyd_f_nl(nl::Int, ll::Int, nu::Int, lu::Int)
    (nu > nl && abs(lu - ll) == 1) || return 0.0
    R = _hyd_radial_dipole(nl, ll, nu, lu)
    return (1.0 / 3.0) * (1.0 / (nl * nl) - 1.0 / (nu * nu)) * (max(lu, ll) / (2 * ll + 1)) * R * R
end

"""Exact hydrogenic `l`-resolved Einstein A-coefficient [s⁻¹] for `(nu, lu) → (nl, ll)`."""
function hyd_A_nl(Z::Int, nu::Int, lu::Int, nl::Int, ll::Int;
                  χ1::Float64 = Z == 1 ? CHI_H_ERG : CHI_HE2_ERG)
    (nu > nl && abs(lu - ll) == 1) || return 0.0
    fl = hyd_f_nl(nl, ll, nu, lu)
    ν  = χ1 * (1.0 / (nl * nl) - 1.0 / (nu * nu)) / H_PLANCK
    return ACOEF * ν * ν * ((2 * ll + 1) / (2 * lu + 1)) * fl
end

const _FTAB_LOCK  = ReentrantLock()
const _FTAB_CACHE = Dict{Tuple{Int,Int},Float64}()

"""
    hyd_f(n::Int, np::Int) -> f(n → np)

Exact shell-averaged hydrogenic absorption oscillator strength `n → np > n` (Gordon 1929
for `n ≤ 12, np ≤ 20`; Menzel & Pekeris 1935 Kramers–Gaunt expansion above).
"""
function hyd_f(n::Int, np::Int)
    np > n || return 0.0
    if n <= 12 && np <= 20
        return lock(_FTAB_LOCK) do
            get!(_FTAB_CACHE, (n, np)) do
                s = 0.0
                for l in 0:(n - 1), lp in (l - 1, l + 1)
                    (0 <= lp < np) || continue
                    s += ((2 * l + 1) / (n * n)) * hyd_f_nl(n, l, np, lp)
                end
                s
            end
        end
    end
    r = (n / np)^2
    g = 1.0 - 0.1728 * (1.0 + r) / (1.0 - r)^(2.0 / 3.0) * n^(-2.0 / 3.0)
    return (32.0 / (3.0 * sqrt(3.0) * π)) / (Float64(n)^5 * Float64(np)^3) *
           (1.0 / (n * n) - 1.0 / (np * np))^(-3) * max(g, 0.1)
end

# Legacy alias kept for compatibility
const hyd_f_approx = hyd_f

"""
Exact finite-polynomial Gordon/Pfaff hydrogenic bound–free dipole matrix element squared
`|∫₀^∞ r³ R_{n,l}(r) F_{κ,l'}(r) dr|²` (Bethe & Salpeter 1957; verified for `n ≤ 10`).
"""
function _exact_bf_M2(n::Int, l::Int, lp::Int, κ::Float64)
    k  = n - l - 1; α = 2 * l + 1
    N2 = (2.0 / n)^3 * _fact(k) / (2 * n * _fact(n + l))
    κe = max(κ, 1e-5)
    a  = complex(1.0 / n, -κe)
    w  = complex(0.0, -2.0 * κe) / a
    B  = 2 * lp + 2
    B_minus_A = complex(lp + 1.0, 1.0 / κe)
    θ  = atan(n * κe)
    acc = complex(0.0, 0.0)
    two_n = 2.0 / n
    pow_2n = two_n^l
    sgn = 1.0
    @inbounds for j in 0:k
        cj = (sgn * _binom(k + α, k - j) / _fact(j)) * pow_2n
        p  = 3 + l + j + lp
        m_deg = (p + 1) - B
        term = complex(1.0, 0.0); f21 = term
        for r in 0:(m_deg - 1)
            term *= (B_minus_A + r) * (-m_deg + r) / ((B + r) * (r + 1)) * w
            f21 += term
        end
        phase = cis(2.0 * (lp - p) * θ)
        acc += cj * _fact(p) / (a^(p + 1)) * phase * f21
        sgn = -sgn
        pow_2n *= two_n
    end
    prod_s = 1.0
    @inbounds for s in 1:lp
        prod_s *= (1.0 + (s * κe)^2)
    end
    C2_exact = (4.0^lp) * prod_s / (_fact(2 * lp + 1))^2
    return N2 * C2_exact * abs2(acc)
end

"""
    hyd_sigma_nl(Z, n, l_req, ν; χ1) -> σ_{n,l}(ν) [cm²]

Exact `l`-resolved hydrogenic bound–free photoionization cross section normalized so
`Σ_l (2l + 1) σ_{n,l}(ν) == n² σ_n(ν)` to machine precision (Gordon/Pfaff + Stobbe/Seaton).
"""
function hyd_sigma_nl(Z::Int, n::Int, l_req::Int, ν::Float64;
                      χ1::Float64 = Z == 1 ? CHI_H_ERG : CHI_HE2_ERG)
    νth = χ1 / (n * n * H_PLANCK)
    ν < νth && return 0.0
    s_avg = KRAMERS_C * (Z^4) / (Float64(n)^5 * ν^3) * gaunt_bf(n, ν / νth)
    n == 1 && return s_avg
    κ = sqrt(max((ν / νth - 1.0) / (n * n), 0.0))
    w_req = 0.0; w_sum = 0.0
    for l in 0:(n - 1)
        s = (l + 1) * _exact_bf_M2(n, l, l + 1, κ)
        l > 0 && (s += l * _exact_bf_M2(n, l, l - 1, κ))
        wl = s / (2 * l + 1)
        w_sum += (2 * l + 1) * wl
        l == l_req && (w_req = wl)
    end
    w_avg = w_sum / (n * n)
    return w_avg > 0.0 ? s_avg * (w_req / w_avg) : s_avg
end

# ==============================================================================
# 2. Collision Data: Johnson (1972), Pengelly & Seaton (1964), CHIANTI v10.1
# ==============================================================================
"""
Johnson (1972, ApJ 174, 227, eq. 36) pre-exponential factor `q_exc / exp(-ΔE/kT)` [cm³ s⁻¹]
for hydrogenic `n → np`, avoiding `exp(±y)` overflow/underflow for de-excitation at low `T`.
"""
function johnson_exc_noexp(n::Int, np::Int, T; Z::Int = 1)
    Tz  = T / (Z * Z)
    kT  = K_BOLTZ * Tz
    x   = 1.0 - (n / np)^2
    Enn = CHI_H_ERG * x / (n * n)
    rn  = n == 1 ? 0.45 : 1.94 * n^(-1.57)
    bn  = n == 1 ? -0.603 : (4.0 - 18.63 / n + 36.24 / (n * n) - 28.09 / (n * n * n)) / n
    A   = 2.0 * n * n / x * hyd_f(n, np)
    B   = 4.0 * n^4 / (np^3 * x * x) * (1.0 + 4.0 / (3.0 * x) + bn / (x * x))
    y   = Enn / kT
    dr  = rn * x
    z   = dr + y
    er  = exp(-dr)
    E1y = expE1(y); E2y = one(y) - y * E1y
    E1z = expE1(z) * er; E2z = er * (one(z) - z * expE1(z))
    pref = sqrt(8.0 * kT / (π * M_E)) * (2.0 * n * n / x) * π * A_BOHR^2 * (y * y)
    val  = pref * (A * ((1.0 / y + 0.5) * E1y - (1.0 / z + 0.5) * E1z) +
                   (B - A * log(2.0 * n * n / x)) * (E2y / y - E2z / z)) / (Z^3)
    return pval(val) > 0.0 ? val : zero(val)
end

"""
Johnson (1972, ApJ 174, 227, eq. 36) electron-impact excitation rate coefficient `n → np`
[cm³ s⁻¹] for hydrogenic ions (`Z = 1, 2`). Validity: `T / Z² ∈ [10³ K, 10⁸ K]`.
"""
function johnson_exc(n::Int, np::Int, T; Z::Int = 1)
    Tz  = T / (Z * Z)
    y   = CHI_H_ERG * (1.0 - (n / np)^2) / (n * n * K_BOLTZ * Tz)
    pval(y) > 700.0 && return zero(T)
    return johnson_exc_noexp(n, np, T; Z) * exp(-y)
end

"""
Johnson (1972, ApJ 174, 227, eq. 39) pre-exponential factor `q_ion / exp(-In/kT)` [cm³ s⁻¹]
for hydrogenic ionization from level `n`, cancelling `exp(±In/kT)` analytically in 3-body recombination.
"""
function johnson_ion_noexp(n::Real, T; Z::Int = 1, In::Float64 = CHI_H_ERG / (n * n))
    Tz = T / (Z * Z)
    kT = K_BOLTZ * Tz
    y  = In / kT
    rn = n == 1 ? 0.45 : 1.94 * n^(-1.57)
    bn = n == 1 ? -0.603 : (4.0 - 18.63 / n + 36.24 / (n * n) - 28.09 / (n * n * n)) / n
    g  = n == 1 ? (1.1330, -0.4059, 0.07014) :
         (n isa Integer && n == 2) ? (1.0785, -0.2319, 0.02947) :
         (0.9935 + 0.2328 / n - 0.1296 / (n * n),
          -(0.6282 - 0.5598 / n + 0.5299 / (n * n)) / n,
          (0.3887 - 1.181 / n + 1.470 / (n * n)) / (n * n))
    An = (32.0 / (3.0 * sqrt(3.0) * π)) * n * (g[1] / 3.0 + g[2] / 4.0 + g[3] / 5.0)
    Bn = (2.0 / 3.0) * n * n * (5.0 + bn)
    z  = rn + y
    er = exp(-rn)
    E0y = one(y) / y; E1y = expE1(y); E2y = one(y) - y * E1y
    E0z = er / z;     E1z = er * expE1(z); E2z = er * (one(z) - z * expE1(z))
    ξy  = E0y - 2.0 * E1y + E2y
    ξz  = E0z - 2.0 * E1z + E2z
    pref = sqrt(8.0 * kT / (π * M_E)) * (2.0 * n * n) * π * A_BOHR^2 * (y * y)
    val  = pref * (An * (E1y / y - E1z / z) + (Bn - An * log(2.0 * n * n)) * (ξy - ξz)) / (Z^3)
    return pval(val) > 0.0 ? val : zero(val)
end

"""
Johnson (1972, ApJ 174, 227, eq. 39) electron-impact ionization rate coefficient from
level `n` [cm³ s⁻¹] for hydrogenic ions (`Z = 1, 2`) or effective quantum number `n*`.
Validity: `T / Z² ∈ [10³ K, 10⁸ K]`.
"""
function johnson_ion(n::Real, T; Z::Int = 1, In::Float64 = CHI_H_ERG / (n * n))
    Tz = T / (Z * Z)
    y  = In / (K_BOLTZ * Tz)
    pval(y) > 700.0 && return zero(T)
    return johnson_ion_noexp(n, T; Z, In) * exp(-y)
end

"""
Pengelly & Seaton (1964, MNRAS 127, 165, eq. 43) proton `l`-mixing collision rate coefficient
`q_PS(n, l → n, l+1; T, ne, Z)` [cm³ s⁻¹] for `Δn = 0, Δl = +1` within hydrogenic shell `n`.
AD-generic over `T` and `ne`. Validity: `n ≥ 2, 0 ≤ l < n - 1, ne ∈ [1, 10¹⁶] cm⁻³, T ∈ [10² K, 10⁶ K]`.
"""
function pengelly_seaton_q(Z::Int, n::Int, l::Int, T::Real, ne::Real, A_sum::Float64)
    S = promote_type(typeof(T), typeof(ne), Float64)
    (l >= 0 && l < n - 1 && pval(ne) > 0.0 && pval(T) > 0.0) || return zero(S)
    Dnl   = 6.0 * (n * n) * (n * n - (l + 1)^2) * (l + 1) / ((2 * l + 1) * (Z * Z))
    μ_me  = Z == 1 ? 0.5 * 1836.15267 : 0.8 * 1836.15267
    RD    = sqrt(K_BOLTZ * T / (4.0 * π * ne * E_CHARGE * E_CHARGE))
    vth_p = sqrt(2.0 * K_BOLTZ * T / (μ_me * M_E))
    Rc    = A_sum > 0.0 ? one(S) / (one(S) / RD + A_sum / vth_p) : RD
    arg1  = T / (Dnl * μ_me)
    br    = 11.54 + log10(pval(arg1) > 1e-30 ? arg1 : convert(S, 1e-30)) +
            2.0 * log10(pval(Rc) > 1e-20 ? Rc : convert(S, 1e-20))
    br_s  = 0.5 * (br + sqrt(br * br + 0.25))
    return 0.92 * 9.93e-6 * sqrt(μ_me) * Dnl / sqrt(T) * br_s
end

# --- CHIANTI v10.1 readers (.elvlc, .scups, .wgfa) ---
const _NUMRE = r"-?\d+\.\d+(?:[eE][-+]?\d+)?|-?\d+"

function read_elvlc(path::String)
    out = NamedTuple{(:i, :conf, :mult, :L, :J, :E),Tuple{Int,String,Int,String,Float64,Float64}}[]
    for ln in eachline(path)
        strip(ln) == "-1" && break
        p = split(ln); length(p) < 7 && continue
        i  = parse(Int, p[1])
        Eo = parse(Float64, p[end - 1])
        Et = parse(Float64, p[end])
        push!(out, (i = i, conf = String(p[2]), mult = parse(Int, p[end - 4]),
                    L = String(p[end - 3]), J = parse(Float64, p[end - 2]),
                    E = (Eo > 0.0 || i == 1) ? Eo : Et))
    end
    return out
end

struct ScupsEntry
    i::Int; j::Int; dE::Float64; gf::Float64; lim::Float64
    tt::Int; C::Float64; x::Vector{Float64}; y::Vector{Float64}; M::Vector{Float64}
end

function _nspline_M(x::Vector{Float64}, y::Vector{Float64})
    n = length(x)
    M = zeros(Float64, n)
    n <= 2 && return M
    h_ = diff(x)
    a = zeros(Float64, n); b = zeros(Float64, n); cc = zeros(Float64, n); d = zeros(Float64, n)
    for k in 2:(n - 1)
        a[k] = h_[k - 1]; b[k] = 2.0 * (h_[k - 1] + h_[k]); cc[k] = h_[k]
        d[k] = 6.0 * ((y[k + 1] - y[k]) / h_[k] - (y[k] - y[k - 1]) / h_[k - 1])
    end
    T_ = Tridiagonal(a[3:(n - 1)], b[2:(n - 1)], cc[2:(n - 2)])
    M[2:(n - 1)] = T_ \ d[2:(n - 1)]
    return M
end

@inline function _nspline_eval(x::Vector{Float64}, y::Vector{Float64}, M::Vector{Float64}, t::Real)
    n = length(x)
    tv = pval(t)
    k = clamp(searchsortedlast(x, tv), 1, n - 1)
    hk = x[k + 1] - x[k]
    u  = (x[k + 1] - t) / hk
    w  = (t - x[k]) / hk
    return M[k] * (x[k + 1] - t)^3 / (6.0 * hk) + M[k + 1] * (t - x[k])^3 / (6.0 * hk) +
           (y[k] - M[k] * hk * hk / 6.0) * u + (y[k + 1] - M[k + 1] * hk * hk / 6.0) * w
end

function read_scups(path::String)
    L = readlines(path)
    out = ScupsEntry[]
    k = 1
    while k + 2 <= length(L)
        strip(L[k]) == "-1" && break
        h_ = [m.match for m in eachmatch(_NUMRE, L[k])]
        i  = parse(Int, h_[1]); j = parse(Int, h_[2])
        dE = parse(Float64, h_[3]); gf = parse(Float64, h_[4]); lim = parse(Float64, h_[5])
        nspl = parse(Int, h_[6]); tt = parse(Int, h_[7]); C = parse(Float64, h_[8])
        x = parse.(Float64, [m.match for m in eachmatch(_NUMRE, L[k + 1])])
        y = parse.(Float64, [m.match for m in eachmatch(_NUMRE, L[k + 2])])
        length(x) == nspl && length(y) == nspl || error("read_scups: bad record at line $k of $path")
        push!(out, ScupsEntry(i, j, dE, gf, lim, tt, C, x, y, _nspline_M(x, y)))
        k += 3
    end
    return out
end

function read_wgfa(path::String)
    out = NamedTuple{(:i, :j, :λ, :gf, :A),Tuple{Int,Int,Float64,Float64,Float64}}[]
    for ln in eachline(path)
        strip(ln) == "-1" && break
        m = match(r"^\s*(\d+)\s+(\d+)\s+(-?[\d.]+)\s+(-?[\d.eE+-]+)\s+(-?[\d.eE+-]+)", ln)
        m === nothing && continue
        push!(out, (i = parse(Int, m[1]), j = parse(Int, m[2]), λ = parse(Float64, m[3]),
                    gf = parse(Float64, m[4]), A = parse(Float64, m[5])))
    end
    return out
end

"""Burgess & Tully (1992, A&A 254, 436) scaled effective collision strength `Υ(T)` (AD-safe)."""
function chianti_ups(t::ScupsEntry, T::Real)
    kt = T / (157887.5 * t.dE)
    C  = t.C
    val = if t.tt == 1
        x_raw = 1.0 - log(C) / log(kt + C)
        x = pval(x_raw) <= 0.0 ? zero(x_raw) : (pval(x_raw) >= 1.0 ? one(x_raw) : x_raw)
        _nspline_eval(t.x, t.y, t.M, x) * log(kt + ℯ)
    elseif t.tt == 2
        x_raw = kt / (kt + C)
        x = pval(x_raw) <= 0.0 ? zero(x_raw) : (pval(x_raw) >= 1.0 ? one(x_raw) : x_raw)
        _nspline_eval(t.x, t.y, t.M, x)
    elseif t.tt == 3
        x_raw = kt / (kt + C)
        x = pval(x_raw) <= 0.0 ? zero(x_raw) : (pval(x_raw) >= 1.0 ? one(x_raw) : x_raw)
        _nspline_eval(t.x, t.y, t.M, x) / (kt + 1.0)
    elseif t.tt == 4
        x_raw = 1.0 - log(C) / log(kt + C)
        x = pval(x_raw) <= 0.0 ? zero(x_raw) : (pval(x_raw) >= 1.0 ? one(x_raw) : x_raw)
        _nspline_eval(t.x, t.y, t.M, x) * log(kt + C)
    else
        error("chianti_ups: transition type $(t.tt) not implemented")
    end
    return pval(val) > 0.0 ? val : zero(val)
end

@inline _nprin(conf::String) = parse(Int, match(r"(\d+)[spdfghi]\d*$", conf).captures[1])
@inline q_from_ups(Υ::Float64, gl::Float64, ΔE::Float64, T::Float64) =
    (ex = -ΔE / (K_BOLTZ * T); ex > -700.0 ? 8.629e-6 * Υ * exp(ex) / (gl * sqrt(T)) : 0.0)

function chianti_collapsed(stem::String)
    lv  = read_elvlc(stem * ".elvlc")
    nof = Dict(l.i => _nprin(l.conf) for l in lv)
    tr  = read_scups(stem * ".scups")
    pairs = Dict{Tuple{Int,Int},Vector{ScupsEntry}}()
    for t in tr
        p, q = nof[t.i], nof[t.j]
        (p == q || min(p, q) != 1) && continue
        push!(get!(pairs, (min(p, q), max(p, q)), ScupsEntry[]), t)
    end
    return (p::Int, q::Int, T::Float64) -> begin
        k = (min(p, q), max(p, q))
        haskey(pairs, k) ? sum(chianti_ups(t, T) for t in pairs[k]) : nothing
    end
end

# Potekhin unbounding volume consistent with FreeEnergyEOS.HI_DATA / HEI_DATA / HEII_DATA
@inline function _v_ub_hyd(Z::Int, n::Int)
    data = Z == 1 ? HI_DATA : HEII_DATA
    n <= length(data) && return data[n][3]
    rn = (n * n) * A_BOHR / Z
    return (4.0 * π / 3.0) * (rn^3)
end

@inline function _v_ub_he1(E_erg::Float64, n::Int)
    n == 1 && return HEI_DATA[1][3]
    return (4.0 * π / 3.0) * (A_BOHR * n * sqrt((7.0 * n * n + 5.0) / 4.0))^3
end

# ==============================================================================
# 3. Model Atom Builders: hydrogenic, hydrogenic_lres, and 99-term CHIANTI heI
# ==============================================================================
"""
    build_hydrogenic(Z::Int; nmax=5, coll=:chianti, stem=...) -> AtomModel

Build `l`-collapsed hydrogenic model atom (`Z = 1` H I, `Z = 2` He II) with exact Gordon
oscillator strengths, Stobbe/Seaton bound–free cross sections, CHIANTI v10.1 (`n = 1 → n'`) +
Johnson (1972) collisions, and `FreeEnergyEOS` Potekhin unbounding volumes.
"""
function build_hydrogenic(Z::Int; nmax::Int = 5, coll::Symbol = :chianti,
                          stem::String = joinpath(_CHIANTI_DIR, Z == 1 ? "h_1" : "he_2"))
    χ1 = Z == 1 ? CHI_H_ERG : CHI_HE2_ERG
    lv = [Level(χ1 * (1.0 - 1.0 / (n * n)), 2.0 * n * n, χ1 / (n * n), _v_ub_hyd(Z, n), "n=$n") for n in 1:nmax]
    f  = zeros(Float64, nmax, nmax)
    A  = zeros(Float64, nmax, nmax)
    for l in 1:(nmax - 1), u in (l + 1):nmax
        f[l, u] = hyd_f(l, u)
        ν = (lv[u].E - lv[l].E) / H_PLANCK
        A[u, l] = ACOEF * ν * ν * (lv[l].g / lv[u].g) * f[l, u]
    end
    A2 = nmax >= 2 ? [(2, 1, 8.2291 * (Z^6) * 0.25)] : Tuple{Int,Int,Float64}[]
    σ  = Function[(ν -> sigma_hyd_bf(Z, n, ν)) for n in 1:nmax]
    cup = (coll === :chianti && isfile(stem * ".scups")) ? chianti_collapsed(stem) : nothing
    qexc_fn = (l::Int, u::Int, T::Float64) -> begin
        Υ = cup === nothing ? nothing : cup(l, u, T)
        Υ === nothing ? johnson_exc(l, u, T; Z) : q_from_ups(Υ, lv[l].g, lv[u].E - lv[l].E, T)
    end
    qion_fn = (i::Int, T::Float64) -> johnson_ion(i, T; Z)
    return AtomModel(Z == 1 ? "H I" : "He II", Z, lv, 1.0, f, A, A2, σ, qexc_fn, qion_fn,
                     cup === nothing ? :johnson : :chianti)
end

"""
    build_hydrogenic_lres(Z::Int; n_lres=4, nmax=40, coll=:chianti, stem=...) -> AtomModel

Full `l`-resolved hydrogenic model atom (`Z = 1` H I, `Z = 2` He II) ported from validated
Titan v1: resolves every `(n, l)` sublevel for `n ≤ n_lres` with exact Laguerre dipole
A-values, exact `2s → 1s` `8.2291 Z⁶` two-photon decay, exact Gordon/Pfaff `l`-resolved
`hyd_sigma_nl`, Pengelly & Seaton (1964) proton `l`-mixing, CHIANTI v10.1 + Johnson (1972)
electron collisions, and `FreeEnergyEOS` Potekhin unbounding volumes.
"""
function build_hydrogenic_lres(Z::Int; n_lres::Int = 4, nmax::Int = 40, coll::Symbol = :chianti,
                               stem::String = joinpath(_CHIANTI_DIR, Z == 1 ? "h_1" : "he_2"))
    @assert 2 <= n_lres <= 10 "build_hydrogenic_lres supports n_lres ∈ 2..10"
    χ1 = Z == 1 ? CHI_H_ERG : CHI_HE2_ERG
    lnames = ("s", "p", "d", "f", "g", "h", "i", "k", "l", "m")
    lv = Level[]
    nl_info = Tuple{Int,Int}[]
    idx_nl  = Dict{Tuple{Int,Int},Int}()
    for n in 1:n_lres, l in 0:(n - 1)
        push!(lv, Level(χ1 * (1.0 - 1.0 / (n * n)), 2.0 * (2 * l + 1), χ1 / (n * n),
                        _v_ub_hyd(Z, n), "$(n)$(lnames[l + 1])"))
        push!(nl_info, (n, l))
        idx_nl[(n, l)] = length(lv)
    end
    for n in (n_lres + 1):nmax
        push!(lv, Level(χ1 * (1.0 - 1.0 / (n * n)), 2.0 * n * n, χ1 / (n * n),
                        _v_ub_hyd(Z, n), "n=$n"))
        push!(nl_info, (n, -1))
        idx_nl[(n, -1)] = length(lv)
    end
    N = length(lv)
    f = zeros(Float64, N, N); A = zeros(Float64, N, N)
    for i in 1:(N - 1), j in (i + 1):N
        ni, li = nl_info[i]; nj, lj = nl_info[j]
        nj > ni || continue
        ν = (lv[j].E - lv[i].E) / H_PLANCK
        if li >= 0 && lj >= 0
            abs(lj - li) == 1 || continue
            A[j, i] = hyd_A_nl(Z, nj, lj, ni, li; χ1)
        elseif li >= 0 && lj == -1
            if nj <= 12
                A_tot = 0.0
                for lp in (li - 1, li + 1)
                    (0 <= lp < nj) || continue
                    A_tot += ((2 * lp + 1) / (nj * nj)) * hyd_A_nl(Z, nj, lp, ni, li; χ1)
                end
                A[j, i] = A_tot
            else
                fl = hyd_f(ni, nj)
                A_shell = ACOEF * ν * ν * (2.0 * ni * ni / lv[j].g) * fl
                A[j, i] = A_shell * ((2 * li + 1) / (ni * ni))
            end
        else
            fl = hyd_f(ni, nj)
            A[j, i] = ACOEF * ν * ν * (lv[i].g / lv[j].g) * fl
        end
        if A[j, i] > 0.0
            f[i, j] = A[j, i] / (ACOEF * ν * ν * (lv[i].g / lv[j].g))
        end
    end
    A2 = [(idx_nl[(2, 0)], idx_nl[(1, 0)], 8.2291 * (Z^6))]
    A_life = [sum(A[i, :]) for i in 1:N]
    A_life[idx_nl[(2, 0)]] += 8.2291 * (Z^6)

    σ = Function[]
    for i in 1:N
        ni, li = nl_info[i]
        if li >= 0
            push!(σ, ν -> hyd_sigma_nl(Z, ni, li, ν; χ1))
        else
            push!(σ, ν -> sigma_hyd_bf(Z, ni, ν))
        end
    end

    cup = (coll === :chianti && isfile(stem * ".scups")) ? chianti_collapsed(stem) : nothing
    qexc_lres = (i::Int, j::Int, T::Float64, ne::Float64) -> begin
        ni, li = nl_info[i]; nj, lj = nl_info[j]
        if ni == nj
            (li >= 0 && lj == li + 1) || return 0.0
            return pengelly_seaton_q(Z, ni, li, T, ne, max(A_life[i], A_life[j]))
        end
        Υ = cup === nothing ? nothing : cup(ni, nj, T)
        q_shell = Υ === nothing ? johnson_exc(ni, nj, T; Z) :
                                  q_from_ups(Υ, 2.0 * ni * ni, lv[j].E - lv[i].E, T)
        return q_shell * (lv[j].g / (2.0 * nj * nj))
    end
    qion_lres = (i::Int, T::Float64) -> johnson_ion(nl_info[i][1], T; Z)
    return AtomModel(Z == 1 ? "H I (l-res)" : "He II (l-res)", Z, lv, 1.0, f, A, A2, σ,
                     qexc_lres, qion_lres, :lres)
end

"""
    build_he1(; nmax=40, stem=...) -> AtomModel

Validated Titan v1 He I model atom (`nmax = 40` gives 99 terms: CHIANTI v10.1 fine-structure-
collapsed terms `n ≤ 5` + singlet/triplet hydrogenic shells `n = 6..nmax`; `nmax = 5` gives the
29 CHIANTI terms) with Verner et al. (1996) `1¹S` photoionization, Voronov (1997) `1¹S` +
Johnson (1972) excited collisional ionization, CHIANTI v10.1 (`he_1.scups`) + van Regemorter /
Johnson collisions, and `FreeEnergyEOS` Potekhin unbounding volumes.
"""
function build_he1(; nmax::Int = 40, stem::String = joinpath(_CHIANTI_DIR, "he_1"))
    hc = H_PLANCK * C_LIGHT
    χ1 = CHI_HE1_ERG
    lv = read_elvlc(stem * ".elvlc")
    tkey(l) = (l.conf, l.mult, l.L)
    tkeys = unique([tkey(l) for l in lv])
    tid   = Dict(k => t for (t, k) in enumerate(tkeys))
    gT = zeros(Float64, length(tkeys))
    ET = zeros(Float64, length(tkeys))
    for l in lv
        t = tid[tkey(l)]; g = 2.0 * l.J + 1.0
        gT[t] += g; ET[t] += g * l.E * hc
    end
    ET ./= gT
    nT = [_nprin(k[1]) for k in tkeys]
    mT = [k[2] for k in tkeys]
    levels = [Level(ET[t], gT[t], χ1 - ET[t], _v_ub_he1(ET[t], nT[t]),
                    "$(tkeys[t][1]) $(tkeys[t][2])$(tkeys[t][3])") for t in eachindex(tkeys)]
    nC = length(levels)
    for n in 6:nmax, mult in (1, 3)
        E = χ1 - RY_ERG / (n * n)
        push!(levels, Level(E, Float64(mult * n * n), RY_ERG / (n * n), _v_ub_he1(E, n),
                            "n=$n $(mult == 1 ? "singlet" : "triplet")"))
        push!(nT, n); push!(mT, mult)
    end
    N = length(levels)
    A = zeros(Float64, N, N); f = zeros(Float64, N, N)
    A2 = Tuple{Int,Int,Float64}[]
    ν_lu(l, u) = (levels[u].E - levels[l].E) / H_PLANCK
    for w in read_wgfa(stem * ".wgfa")
        ti = tid[tkey(lv[w.i])]; tj = tid[tkey(lv[w.j])]
        ti == tj && continue
        lo, up = levels[ti].E < levels[tj].E ? (ti, tj) : (tj, ti)
        jup = levels[ti].E < levels[tj].E ? w.j : w.i
        gup = 2.0 * lv[jup].J + 1.0
        if w.λ == 0.0
            push!(A2, (up, lo, w.A * gup / levels[up].g))
        else
            A[up, lo] += w.A * gup / levels[up].g
        end
    end
    # Hydrogenic shells n ≥ 6 decaying to lower shells of the same spin
    for u in (nC + 1):N, nl in 1:(nT[u] - 1)
        mult = mT[u]
        ts = [t for t in 1:N if nT[t] == nl && mT[t] == mult]
        isempty(ts) && continue
        fl = hyd_f(nl, nT[u])
        gs = sum(levels[t].g for t in ts)
        for t in ts
            A[u, t] += ACOEF * ν_lu(t, u)^2 * (gs / levels[u].g) * fl * (levels[t].g / gs)
        end
    end
    for u in 1:N, l in 1:(u - 1)
        if A[u, l] > 0.0
            f[l, u] = A[u, l] / (ACOEF * ν_lu(l, u)^2 * (levels[l].g / levels[u].g))
        end
    end
    σ = Function[]
    for t in 1:N
        νt = levels[t].χ / H_PLANCK
        if t == 1
            push!(σ, sigma_he1_bf)
        else
            ns = sqrt(RY_ERG / levels[t].χ)
            push!(σ, ν -> ν < νt ? 0.0 : 7.906e-18 * ns * (νt / ν)^3)
        end
    end
    tr = read_scups(stem * ".scups")
    Υpairs = Dict{Tuple{Int,Int},Vector{ScupsEntry}}()
    for t_ in tr
        a_, b_ = tid[tkey(lv[t_.i])], tid[tkey(lv[t_.j])]
        a_ == b_ && continue
        push!(get!(Υpairs, (min(a_, b_), max(a_, b_)), ScupsEntry[]), t_)
    end
    qexc_he1 = (l::Int, u::Int, T::Float64) -> begin
        ΔE = levels[u].E - levels[l].E; ΔE <= 0.0 && return 0.0
        k = (min(l, u), max(l, u))
        if haskey(Υpairs, k)
            return q_from_ups(sum(chianti_ups(t_, T) for t_ in Υpairs[k]), levels[l].g, ΔE, T)
        end
        if l > nC && u > nC && mT[l] == mT[u]
            return johnson_exc(nT[l], nT[u], T)
        end
        f[l, u] > 1e-4 || return 0.0
        y = ΔE / (K_BOLTZ * T)
        y > 700.0 && return 0.0
        return 1.2521e-4 / sqrt(T) * (CHI_H_ERG / ΔE) * f[l, u] * 0.276 * expE1(y) * exp(-y)
    end
    qion_he1 = (t::Int, T::Float64) -> begin
        if t == 1
            U = CHI_HE1_ERG / (K_BOLTZ * T)
            return U > 700.0 ? 0.0 : 1.75e-8 * (U^0.35) * exp(-U) / (0.180 + U)
        end
        ns = sqrt(RY_ERG / levels[t].χ)
        return johnson_ion(max(ns, 1.5), T; In = levels[t].χ)
    end
    return AtomModel("He I", 0, levels, 2.0, f, A, A2, σ, qexc_he1, qion_he1, :chianti)
end

const ATOM_HI   = build_hydrogenic(1; nmax = 5, coll = :chianti)
const ATOM_HEI  = build_he1(; nmax = 5)
const ATOM_HEII = build_hydrogenic(2; nmax = 5, coll = :chianti)

# ==============================================================================
# 4. Exact Milne Bound–Free Rates & Statistical Equilibrium Solvers
# ==============================================================================
"""
Exact Milne bound–free photoionization (`R` [s⁻¹]), recombination (`α` [cm³ s⁻¹]),
and energy rates (`ΓE` [erg s⁻¹], `αE` [erg cm³ s⁻¹]) on a shared log-ν grid with
`FreeEnergyEOS` Potekhin unbounding `exp(-nc * v_ub + dmu_ex_kT)`.
"""
function bf_rates_and_energy(a::AtomModel, i::Int, T::Float64, Jfn;
                             nc::Float64 = 0.0, dmu_ex_kT::Float64 = 0.0, nν::Int = 300)
    lv    = a.levels[i]
    kT    = K_BOLTZ * T
    ν0    = lv.χ / H_PLANCK
    L     = log(max(50.0, 1.0 + 80.0 * kT / lv.χ))
    dl    = L / nν
    ln_wi = -nc * lv.v_ub + dmu_ex_kT
    pre   = (lv.g / (2.0 * a.gplus)) * _lam_e3(T)
    σ_fn  = a.σ[i]
    R = 0.0; α = 0.0; ΓE = 0.0; αE = 0.0
    for k in 1:nν
        ν  = ν0 * exp((k - 0.5) * dl)
        dν = ν * dl
        σ  = σ_fn(ν)
        σ == 0.0 && continue
        Jv = Jfn === nothing ? 0.0 : Jfn(ν)
        hν = H_PLANCK * ν
        s4π = 4.0 * π * σ * dν
        R  += s4π * Jv / hν
        ΓE += s4π * Jv
        ex = -(hν - lv.χ) / kT + ln_wi
        if ex > -700.0
            rad_fac = (2.0 * H_PLANCK * ν^3 / (C_LIGHT * C_LIGHT) + Jv) * exp(ex)
            α  += s4π * rad_fac / hν
            αE += s4π * rad_fac
        end
    end
    return (R = R, α = pre * α, ΓE = ΓE, αE = pre * αE)
end

function _build_rate_matrix(a::AtomModel, T::Float64, ne::Float64;
                            J = nothing, β = (l, u) -> 1.0,
                            nc::Float64 = 0.0, dmu_ex_kT::Float64 = 0.0, nν::Int = 300)
    N  = nlev(a)
    kT = K_BOLTZ * T
    P  = zeros(Float64, N + 1, N + 1)

    for l in 1:(N - 1), u in (l + 1):N
        ΔE = a.levels[u].E - a.levels[l].E
        ln_wl_wu = nc * (a.levels[u].v_ub - a.levels[l].v_ub)
        Aul = a.A[u, l]
        if Aul > 0.0
            b   = β(l, u)
            ν   = ΔE / H_PLANCK
            Jc  = J === nothing ? 0.0 : J(ν)
            Bul = Aul * (C_LIGHT * C_LIGHT) / (2.0 * H_PLANCK * ν^3)
            Blu = Bul * (a.levels[u].g / a.levels[l].g) * exp(-ln_wl_wu)
            P[u, l] += b * (Aul + Bul * Jc)
            P[l, u] += b * Blu * Jc
        end
        qu = a.coll === :lres ? a.qexc(l, u, T, ne) : a.qexc(l, u, T)
        if qu > 0.0
            P[l, u] += ne * qu * exp(-ln_wl_wu)
            ex = ΔE / kT
            ex < 700.0 && (P[u, l] += ne * qu * (a.levels[l].g / a.levels[u].g) * exp(ex))
        end
    end

    for (u, l, A2) in a.A2
        ΔE = a.levels[u].E - a.levels[l].E
        ln_wl_wu = nc * (a.levels[u].v_ub - a.levels[l].v_ub)
        P[u, l] += A2
        if J !== nothing
            ν_mid = 0.5 * ΔE / H_PLANCK
            xmid  = H_PLANCK * ν_mid / kT
            if xmid < 700.0
                Jm = J(ν_mid)
                Bm = (2.0 * H_PLANCK * ν_mid^3 / (C_LIGHT * C_LIGHT)) / expm1(xmid)
                if Bm > 0.0
                    jrat = Jm / Bm
                    ex   = -ΔE / kT - ln_wl_wu
                    ex > -700.0 && (P[l, u] += A2 * (a.levels[u].g / a.levels[l].g) * exp(ex) * (jrat * jrat))
                end
            end
        end
    end

    bf_list = Vector{NamedTuple{(:R, :α, :ΓE, :αE),NTuple{4,Float64}}}(undef, N)
    for i in 1:N
        bf = bf_rates_and_energy(a, i, T, J; nc, dmu_ex_kT, nν)
        bf_list[i] = bf
        P[i, N + 1] += bf.R
        P[N + 1, i] += ne * bf.α
        qi = a.qion(i, T)
        if qi > 0.0
            ln_wi = -nc * a.levels[i].v_ub + dmu_ex_kT
            ex    = a.levels[i].χ / kT + ln_wi
            P[i, N + 1] += ne * qi
            if ex < 700.0
                Φ_i = (a.levels[i].g / (2.0 * a.gplus)) * _lam_e3(T) * exp(ex)
                P[N + 1, i] += ne * ne * qi * Φ_i
            end
        end
    end
    return P, bf_list
end

"""
    solve_atom(a, T, ne, n_tot; J=nothing, β=(l,u)->1.0, nc=0.0, dmu_ex_kT=0.0, nν=300)

Solve statistical equilibrium for `AtomModel` `a` with exact detailed balance and
`FreeEnergyEOS` Potekhin unbounding (`exp(ln_w_u - ln_w_l)`).
Returns `(n_lev, n_plus, Λ_net, Λ_lines, Λ_bf, Λ_2ph)`.
"""
function solve_atom(a::AtomModel, T::Float64, ne::Float64, n_tot::Float64;
                    J = nothing, β = (l, u) -> 1.0,
                    nc::Float64 = 0.0, dmu_ex_kT::Float64 = 0.0, nν::Int = 300)
    N  = nlev(a)
    kT = K_BOLTZ * T
    P, bf_list = _build_rate_matrix(a, T, ne; J, β, nc, dmu_ex_kT, nν)

    M = zeros(Float64, N + 1, N + 1)
    @inbounds for i in 1:(N + 1)
        s_out = 0.0
        for j in 1:(N + 1)
            i == j && continue
            s_out += P[i, j]
            M[i, j] = P[j, i]
        end
        M[i, i] = -s_out
    end
    M[N + 1, :] .= 1.0
    rhs = zeros(Float64, N + 1)
    rhs[N + 1] = n_tot
    sol = M \ rhs
    n_lev  = max.(sol[1:N], 0.0)
    n_plus = max(sol[N + 1], 0.0)

    Λ_lines = 0.0
    for l in 1:(N - 1), u in (l + 1):N
        Aul = a.A[u, l]
        Aul > 0.0 || continue
        ΔE = a.levels[u].E - a.levels[l].E
        ln_wl_wu = nc * (a.levels[u].v_ub - a.levels[l].v_ub)
        b   = β(l, u)
        ν   = ΔE / H_PLANCK
        Jc  = J === nothing ? 0.0 : J(ν)
        Bul = Aul * (C_LIGHT * C_LIGHT) / (2.0 * H_PLANCK * ν^3)
        Blu = Bul * (a.levels[u].g / a.levels[l].g) * exp(-ln_wl_wu)
        Λ_lines += ΔE * b * (n_lev[u] * (Aul + Bul * Jc) - n_lev[l] * Blu * Jc)
    end
    Λ_bf = 0.0
    for i in 1:N
        bf = bf_list[i]
        Λ_bf += ne * n_plus * bf.αE - n_lev[i] * bf.ΓE
    end
    Λ_2ph = 0.0
    for (u, l, A2) in a.A2
        ΔE = a.levels[u].E - a.levels[l].E
        ln_wl_wu = nc * (a.levels[u].v_ub - a.levels[l].v_ub)
        jterm = 0.0
        if J !== nothing
            ν_mid = 0.5 * ΔE / H_PLANCK
            xmid  = H_PLANCK * ν_mid / kT
            if xmid < 700.0
                Jm = J(ν_mid)
                Bm = (2.0 * H_PLANCK * ν_mid^3 / (C_LIGHT * C_LIGHT)) / expm1(xmid)
                if Bm > 0.0
                    jrat = Jm / Bm
                    ex   = -ΔE / kT - ln_wl_wu
                    ex > -700.0 && (jterm = (a.levels[u].g / a.levels[l].g) * exp(ex) * (jrat * jrat))
                end
            end
        end
        Λ_2ph += ΔE * A2 * (n_lev[u] - n_lev[l] * jterm)
    end
    return (n_lev = n_lev, n_plus = n_plus, Λ_net = Λ_lines + Λ_bf + Λ_2ph,
            Λ_lines = Λ_lines, Λ_bf = Λ_bf, Λ_2ph = Λ_2ph)
end

"""
    solve_upper(a, T, ne, nplus; nfix=[0.0], J=nothing, β=(l,u)->1.0, nc=0.0, dmu_ex_kT=0.0, nν=300)

Solve upper-level populations above `k = length(nfix)` fixed lower levels for a given ion
density `nplus` (recombination-cascade / Case-B benchmark solver, ported from v1 `ModelAtom.jl`).
"""
function solve_upper(a::AtomModel, T::Float64, ne::Float64, nplus::Float64;
                     nfix::Vector{Float64} = [0.0], J = nothing, β = (l, u) -> 1.0,
                     nc::Float64 = 0.0, dmu_ex_kT::Float64 = 0.0, nν::Int = 300)
    P, _ = _build_rate_matrix(a, T, ne; J, β, nc, dmu_ex_kT, nν)
    N = nlev(a); k = length(nfix)
    idx = (k + 1):N
    M   = zeros(Float64, N - k, N - k)
    rhs = zeros(Float64, N - k)
    @inbounds for (r, i) in enumerate(idx)
        s_out = 0.0
        for j in 1:(N + 1)
            j == i && continue
            s_out += P[i, j]
        end
        M[r, r] = -s_out
        for (q, j) in enumerate(idx)
            j == i && continue
            M[r, q] += P[j, i]
        end
        rhs[r] = -(nplus * P[N + 1, i] + sum(nfix[j] * P[j, i] for j in 1:k))
    end
    return vcat(nfix, max.(M \ rhs, 0.0))
end

"""Escaping line emissivity `4π j = n_u A_ul β h ν_lu` [erg cm⁻³ s⁻¹]."""
@inline line_emissivity(a::AtomModel, n::AbstractVector{Float64}, l::Int, u::Int; β::Float64 = 1.0) =
    n[u] * a.A[u, l] * β * H_PLANCK * νline(a, l, u)

"""Sum escaping line emissivity across all `(n, l)` sublevels between principal shells `nl` and `nu`."""
function shell_line_emissivity(a::AtomModel, n_pops::AbstractVector{Float64}, nl::Int, nu::Int; β = 1.0)
    χ1 = a.levels[1].χ
    em = 0.0
    for l in 1:(nlev(a) - 1), u in (l + 1):nlev(a)
        a.A[u, l] > 0.0 || continue
        n_l = round(Int, sqrt(χ1 / a.levels[l].χ))
        n_u = round(Int, sqrt(χ1 / a.levels[u].χ))
        (n_l == nl && n_u == nu) || continue
        b = β isa Function ? β(l, u) : Float64(β)
        em += line_emissivity(a, n_pops, l, u; β = b)
    end
    return em
end

# ==============================================================================
# 5. Runtime AD-Safe Atomic Line Cooling (CHIANTI v10.1 He I Rate & Group Routing)
# ==============================================================================
const _HE1_1S_2P1_SCUPS = let
    sc = read_scups(joinpath(_CHIANTI_DIR, "he_1.scups"))
    idx = findfirst(t -> t.i == 1 && t.j == 7, sc)
    idx === nothing && error("ModelAtom: He I 1¹S → 2¹P (1→7) missing from he_1.scups")
    sc[idx]
end

"""
    atomic_line_cooling(T, nH, nHe, nHep, ne, E_opt, E_hi, b_opt, b_hi;
                        E_he1=E_hi, b_he1=b_hi, β_lya=1.0, nc=0.0) -> Λ_atom [erg cm⁻³ s⁻¹]

Fast, AD-safe runtime collisional-excitation line cooling of H I Lyα (10.20 eV, `g_opt`),
He I `1¹S → 2¹P` (21.22 eV, `g_hi`), and He II Lyα (40.81 eV, `g_he1`) with 2-level
Boltzmann thermalization, `FreeEnergyEOS` Potekhin unbounding, and linear LTE
radiation balance `(1 - E_g / (a_rad T⁴ b_g(T)))`.

Sources:
- H I `1s → 2p` (10.20 eV): Cen (1992, ApJS 78, 341); `A_{2→1} = (3/4) * 6.265×10⁸ s⁻¹`.
- He I `1¹S → 2¹P` (21.22 eV): CHIANTI v10.1 `he_1.scups` (1→7, Sawey & Berrington 1993 /
  Bray et al. 2000; Burgess & Tully 1992 scaled spline) and `he_1.wgfa` (`A = 1.800×10⁹ s⁻¹`).
- He II `1s → 2p` (40.81 eV): Cen (1992, ApJS 78, 341); `A_{2→1} = 16 * 4.699×10⁸ s⁻¹`.
"""
function atomic_line_cooling(T, nH, nHe, nHep, ne, E_opt, E_hi, b_opt, b_hi;
                             E_he1 = E_hi, b_he1 = b_hi,
                             β_lya = one(T), nc = zero(T))
    S = promote_type(typeof(T), typeof(nH), typeof(ne), Float64)
    pval(ne) <= 0.0 && return zero(S)
    kT   = K_BOLTZ * T
    Btot = A_RAD * T^4
    T5   = T * 1.0e-5

    # 1. H I Lyα (10.20 eV -> optical group g_opt)
    #    A_{2→1,eff} = (g_{2p}/g_{n=2}) * A_{2p→1s} = (3/4) * 6.265e8 = 4.699e8 s⁻¹
    ΔE_lya = 0.75 * CHI_H_ERG
    y_lya  = ΔE_lya / kT
    Λ_H = if pval(nH) > 0.0 && pval(y_lya) < 200.0
        q12_noexp = (7.5e-19 / (1.0 + sqrt(T5))) / ΔE_lya
        q12 = q12_noexp * exp(-y_lya)
        q21 = 0.25 * q12_noexp # exact g_1/g_2 = 1/4, exp(±y_lya) cancelled analytically!
        A21 = 4.699e8 * β_lya
        w21 = exp(-nc * (HI_DATA[2][3] - HI_DATA[1][3]))
        E_eq = Btot * b_opt
        net  = pval(E_eq) > 0.0 ? (one(S) - E_opt / E_eq) : one(S)
        ΔE_lya * nH * ne * q12 * w21 * (A21 / (A21 + ne * q21)) * net
    else
        zero(S)
    end

    # 2. He I 1¹S → 2¹P resonance line (21.218 eV -> H I continuum group g_hi)
    #    CHIANTI v10.1 he_1.scups (1→7) effective collision strength Υ(T), g1 = 1, g2 = 3
    ΔE_he1 = 21.2180 * EV_ERG
    y_he1  = ΔE_he1 / kT
    Λ_He1 = if pval(nHe) > 0.0 && pval(y_he1) < 200.0
        Υ_he1 = chianti_ups(_HE1_1S_2P1_SCUPS, T)
        q12_noexp = 8.629e-6 * Υ_he1 / sqrt(T)
        q12 = q12_noexp * exp(-y_he1)
        q21 = (1.0 / 3.0) * q12_noexp
        A21 = 1.800e9
        w21 = exp(-nc * (HEI_DATA[5][3] - HEI_DATA[1][3]))
        E_eq = Btot * b_hi
        net  = pval(E_eq) > 0.0 ? (one(S) - E_hi / E_eq) : one(S)
        ΔE_he1 * nHe * ne * q12 * w21 * (A21 / (A21 + ne * q21)) * net
    else
        zero(S)
    end

    # 3. He II Lyα (40.81 eV -> He I continuum group g_he1)
    ΔE_he2 = 0.75 * CHI_HE2_ERG
    y_he2  = ΔE_he2 / kT
    Λ_He2 = if pval(nHep) > 0.0 && pval(y_he2) < 200.0
        q12_noexp = (5.54e-17 * (T^(-0.397)) / (1.0 + sqrt(T5))) / ΔE_he2
        q12 = q12_noexp * exp(-y_he2)
        q21 = 0.25 * q12_noexp
        A21 = 16.0 * 4.699e8
        w21 = exp(-nc * (HEII_DATA[2][3] - HEII_DATA[1][3]))
        E_eq = Btot * b_he1
        net  = pval(E_eq) > 0.0 ? (one(S) - E_he1 / E_eq) : one(S)
        ΔE_he2 * nHep * ne * q12 * w21 * (A21 / (A21 + ne * q21)) * net
    else
        zero(S)
    end

    return Λ_H + Λ_He1 + Λ_He2
end

# ==============================================================================
# 6. Runtime Unified Multilevel Collisional–Radiative (CR) Atomic Model
#    with Exact Analytical Implicit-Function-Theorem (IFT) ForwardDiff
# ==============================================================================
const _GL4_X = (
    0.06943184420297371, 0.33000947820757187, 0.6699905217924281, 0.9305681557970262,
)
const _GL4_W = (
    0.17392742256872693, 0.3260725774312731,  0.3260725774312731, 0.17392742256872693,
)
const _BF_OFFSET_EV = (0.0, 0.02, 0.25, 3.0, 35.0, 400.0, 3000.0)

struct CRLine
    l::Int
    u::Int
    g_line::Int       # photon group containing ν_{lu}
    ΔE::Float64       # E_u - E_l [erg]
    Aul::Float64      # Einstein A_{u→l} [s⁻¹]
    g_ratio::Float64  # g_u / g_l
    dv_ub::Float64    # v_ub[u] - v_ub[l] [cm³]
    is_lya::Bool      # true for 1s ↔ 2p resonance transition
end

struct CRTwoPhoton
    l::Int
    u::Int
    g_mid::Int        # photon group containing ν_{lu} / 2
    ΔE::Float64       # E_u - E_l [erg]
    A2::Float64       # two-photon decay rate [s⁻¹]
    g_ratio::Float64  # g_u / g_l
    dv_ub::Float64    # v_ub[u] - v_ub[l] [cm³]
end

struct CRColl
    l::Int
    u::Int
    kind::UInt8                # 1=CHIANTI, 2=Johnson, 3=Pengelly-Seaton, 4=van Regemorter (1962)
    ΔE::Float64                # E_u - E_l [erg]
    g_ratio::Float64           # g_u / g_l
    dv_ub::Float64             # v_ub[u] - v_ub[l] [cm³]
    scups::Vector{ScupsEntry}  # used when kind == 1
    scale::Float64             # kind 1: dn_scale; kind 2: g_l / g_shell_u; kind 4: f_lu
    ni::Int                    # kind 2,3
    nj::Int                    # kind 2: nj; kind 3: li
    Z::Int                     # kind 2,3
    A_life::Float64            # kind 3: max(A_life[l], A_life[u])
end

struct CRIon
    kind::UInt8       # 1=Voronov He I 1¹S, 2=Johnson (1972)
    n_eff::Float64    # effective quantum number n or n*
    Z::Int
    χ::Float64        # ionization energy [erg]
end

struct CRBFPanel
    g::Int                      # photon group index ∈ 1..ng
    E_lo_erg::Float64           # lower edge of group g [erg]
    hν::Vector{Float64}         # [erg]
    w4πσ::Vector{Float64}       # 4π σ(ν) w_dν [cm² Hz]
    w4πσ_hν::Vector{Float64}    # 4π σ(ν) w_dν / (hν) [cm² Hz erg⁻¹]
    Bpref::Vector{Float64}      # 2 h ν³ / c² [erg cm⁻² s⁻¹ Hz⁻¹ sr⁻¹]
end

struct CRAtom
    name::String
    Z::Int                              # 1=H I, 0=He I, 2=He II
    N::Int                              # number of resolved bound levels
    ng::Int                             # number of radiation groups
    gplus::Float64                      # statistical weight of next ion ground state
    mass_lam_ratio::Float64             # (m_atom / m_ion)^1.5 matching FreeEnergyEOS _lam3
    E::Vector{Float64}                  # level energies [erg]
    g::Vector{Float64}                  # statistical weights
    χ::Vector{Float64}                  # ionization potentials [erg]
    v_ub::Vector{Float64}               # Potekhin unbounding volumes [cm³]
    shell_n::Vector{Int}                # principal quantum number n for each level
    lo_ev::Vector{Float64}              # ng lower group edges [eV]
    hi_ev::Vector{Float64}              # ng upper group edges [eV]
    lines::Vector{CRLine}
    twoph::Vector{CRTwoPhoton}
    colls::Vector{CRColl}
    ions::Vector{CRIon}
    bf_panels::Vector{Vector{CRBFPanel}} # bf_panels[i] for level i = 1..N
    eos_tail::Vector{Tuple{Float64,Float64,Float64}} # (E_erg, g_atom_units, v_ub) for n > nmax
    top_indices::Vector{Int}            # resolved top-shell indices coupled to eos_tail
    g_top::Float64                      # sum(g[top_indices])
    E_top::Float64                      # energy of top resolved shell [erg]
    v_top::Float64                      # v_ub of top resolved shell [cm³]
end

@inline function _find_group_ev(E_ev::Float64, ng::Int, edges_ev::Vector{Float64})
    ng <= 1 && return 1
    return clamp(searchsortedlast(edges_ev, E_ev) + 1, 1, ng)
end

function _parse_level_nl(a::AtomModel, i::Int)
    lbl = a.levels[i].label
    if a.Z == 0
        m = match(r"^n=(\d+)\s+(singlet|triplet)$", lbl)
        if m !== nothing
            return (parse(Int, m.captures[1]), -1, m.captures[2] == "singlet" ? 1 : 3)
        end
        m2 = match(r"(\d+)[spdfghi]\d*\s+(\d)", lbl)
        if m2 !== nothing
            return (parse(Int, m2.captures[1]), -1, parse(Int, m2.captures[2]))
        end
        return (1, 0, 1)
    end
    m = match(r"^(\d+)([spdfghiklm])$", lbl)
    if m !== nothing
        lmap = Dict("s"=>0,"p"=>1,"d"=>2,"f"=>3,"g"=>4,"h"=>5,"i"=>6,"k"=>7,"l"=>8,"m"=>9)
        return (parse(Int, m.captures[1]), lmap[m.captures[2]], 2)
    end
    m2 = match(r"^n=(\d+)$", lbl)
    if m2 !== nothing
        return (parse(Int, m2.captures[1]), -1, 2)
    end
    return (i, -1, 2)
end

function _build_bf_panels_for_level(σ_fn::Function, χ_erg::Float64, ng::Int,
                                    lo_ev::Vector{Float64}, hi_ev::Vector{Float64})
    panels = CRBFPanel[]
    χ_ev = χ_erg / EV_ERG
    for g in 1:ng
        ehi = hi_ev[g]
        (isfinite(ehi) && ehi <= χ_ev * (1.0 + 1e-12)) && continue
        elo_g = lo_ev[g]
        E_a = max(elo_g, χ_ev)
        E_b = isfinite(ehi) ? ehi : max(E_a + 5000.0, 10.0 * E_a)
        span = E_b - E_a
        span <= 0.0 && continue

        pts = Float64[E_a]
        for off in _BF_OFFSET_EV
            (off > 0.0 && off < span * (1.0 - 1e-9)) && push!(pts, E_a + off)
        end
        push!(pts, E_b)

        hν_v = Float64[]; w4_v = Float64[]; w4h_v = Float64[]; Bp_v = Float64[]
        for k in 1:(length(pts) - 1)
            a_e = pts[k]; b_e = pts[k + 1]
            dE_e = b_e - a_e
            for q in 1:4
                E_ev = a_e + _GL4_X[q] * dE_e
                hν   = E_ev * EV_ERG
                ν    = hν / H_PLANCK
                dν   = (_GL4_W[q] * dE_e * EV_ERG) / H_PLANCK
                σ    = σ_fn(ν)
                σ > 0.0 || continue
                w4 = 4.0 * π * σ * dν
                push!(hν_v, hν)
                push!(w4_v, w4)
                push!(w4h_v, w4 / hν)
                push!(Bp_v, 2.0 * H_PLANCK * ν^3 / (C_LIGHT * C_LIGHT))
            end
        end
        isempty(hν_v) && continue
        push!(panels, CRBFPanel(g, elo_g * EV_ERG, hν_v, w4_v, w4h_v, Bp_v))
    end
    return panels
end

"""
    build_cr_atom(atom::AtomModel, ng::Int, edges_ev::Vector{Float64}; include_eos_tail=true) -> CRAtom

Compile an immutable, zero-allocation, AD-exact collisional–radiative model for `atom`
(H I, He I, or He II) on an arbitrary `ng`-group radiation partition `edges_ev`.
Pre-tabulates threshold-clustered bound–free quadrature panels, exact CHIANTI v10.1 /
Johnson (1972) / Pengelly–Seaton (1964) collision descriptors, and exact `FreeEnergyEOS`
high-Rydberg partition-function closure (`n > nmax`) so LTE populations and `(e, P)` match
`FreeEnergyEOS.equilibrate` to machine precision across all `(ρ, T)`.
"""
function build_cr_atom(atom::AtomModel, ng::Int, edges_ev::Vector{Float64};
                       include_eos_tail::Bool = true)
    N = nlev(atom)
    ng_eff = max(ng, 1)
    lo_ev = [g == 1 ? 0.0 : edges_ev[g - 1] for g in 1:ng_eff]
    hi_ev = [g == ng_eff ? Inf : edges_ev[g] for g in 1:ng_eff]

    E = [lv.E for lv in atom.levels]
    g = [lv.g for lv in atom.levels]
    χ = [lv.χ for lv in atom.levels]
    v_ub = [lv.v_ub for lv in atom.levels]
    parsed = [_parse_level_nl(atom, i) for i in 1:N]
    shell_n = [p[1] for p in parsed]
    shell_l = [p[2] for p in parsed]
    mult_v  = [p[3] for p in parsed]
    nmax_res = maximum(shell_n)

    # 1. Bound–bound radiative lines
    lines = CRLine[]
    for l in 1:(N - 1), u in (l + 1):N
        Aul = atom.A[u, l]
        Aul > 0.0 || continue
        ΔE = E[u] - E[l]
        ΔE > 0.0 || continue
        gl = _find_group_ev(ΔE / EV_ERG, ng_eff, edges_ev)
        is_lya = (atom.Z != 0 && l == 1 && shell_n[u] == 2 && (shell_l[u] == 1 || shell_l[u] == -1))
        push!(lines, CRLine(l, u, gl, ΔE, Aul, g[u] / g[l], v_ub[u] - v_ub[l], is_lya))
    end

    # 2. Two-photon decays
    twoph = CRTwoPhoton[]
    for (u, l, A2) in atom.A2
        A2 > 0.0 || continue
        ΔE = E[u] - E[l]
        gmid = _find_group_ev(0.5 * ΔE / EV_ERG, ng_eff, edges_ev)
        push!(twoph, CRTwoPhoton(l, u, gmid, ΔE, A2, g[u] / g[l], v_ub[u] - v_ub[l]))
    end

    # 3. Collisional excitation/de-excitation descriptors (zero Dict lookups at runtime)
    A_life = [sum(atom.A[i, :]) for i in 1:N]
    for (u, _, A2) in atom.A2
        A_life[u] += A2
    end
    colls = CRColl[]
    if atom.Z == 0
        # He I: CHIANTI he_1.scups for n ≤ 5, Johnson (1972) for excited same-spin,
        # van Regemorter (1962, ApJ 136, 906, ḡ = 0.2) for 1¹S → n ≥ 6 singlet.
        stem = joinpath(_CHIANTI_DIR, "he_1")
        lv_c = read_elvlc(stem * ".elvlc")
        tkey(x) = (x.conf, x.mult, x.L)
        tkeys = unique([tkey(x) for x in lv_c])
        tid = Dict(k => t for (t, k) in enumerate(tkeys))
        nC = length(tkeys)
        Υpairs = Dict{Tuple{Int,Int},Vector{ScupsEntry}}()
        for t_ in read_scups(stem * ".scups")
            a_, b_ = tid[tkey(lv_c[t_.i])], tid[tkey(lv_c[t_.j])]
            a_ == b_ && continue
            push!(get!(Υpairs, (min(a_, b_), max(a_, b_)), ScupsEntry[]), t_)
        end
        for l in 1:(N - 1), u in (l + 1):N
            ΔE = E[u] - E[l]
            ΔE > 0.0 || continue
            dv = v_ub[u] - v_ub[l]
            gr = g[u] / g[l]
            if haskey(Υpairs, (l, u))
                push!(colls, CRColl(l, u, UInt8(1), ΔE, gr, dv, Υpairs[(l, u)], 1.0 / g[u], 0, 0, 0, 0.0))
            elseif l > nC && u > nC && mult_v[l] == mult_v[u] && shell_n[u] > shell_n[l]
                ni = shell_n[l]; nj = shell_n[u]
                push!(colls, CRColl(l, u, UInt8(2), ΔE, gr, dv, ScupsEntry[],
                                    (ni * ni) / (nj * nj), ni, nj, 1, 0.0))
            elseif l <= nC && u > nC && shell_n[l] >= 2 && mult_v[l] == mult_v[u] && shell_n[u] > shell_n[l]
                ni = shell_n[l]; nj = shell_n[u]
                g_sh_l = Float64(mult_v[l] * ni * ni)
                g_sh_u = Float64(mult_v[u] * nj * nj)
                # Distribute shell-to-shell Johnson rate proportionally to term statistical weight
                push!(colls, CRColl(l, u, UInt8(2), ΔE, gr, dv, ScupsEntry[],
                                    g[l] / g_sh_u * (ni * ni / (g_sh_l / mult_v[l])), ni, nj, 1, 0.0))
            elseif atom.f[l, u] > 1e-4
                # van Regemorter (1962, ApJ 136, 906) for neutral dipole 1¹S → n ≥ 6 singlet (ḡ = 0.2)
                push!(colls, CRColl(l, u, UInt8(4), ΔE, gr, dv, ScupsEntry[], atom.f[l, u], 0, 0, 0, 0.0))
            end
        end
    else
        # Hydrogenic (H I Z=1, He II Z=2): CHIANTI v10.1 (n=1→n') + Johnson (1972) + Pengelly-Seaton (1964)
        stem = joinpath(_CHIANTI_DIR, atom.Z == 1 ? "h_1" : "he_2")
        ch_pairs = Dict{Tuple{Int,Int},Vector{ScupsEntry}}()
        if isfile(stem * ".scups")
            lv_c = read_elvlc(stem * ".elvlc")
            nof = Dict(x.i => _nprin(x.conf) for x in lv_c)
            for t_ in read_scups(stem * ".scups")
                p_, q_ = nof[t_.i], nof[t_.j]
                (p_ == q_ || min(p_, q_) != 1) && continue
                push!(get!(ch_pairs, (min(p_, q_), max(p_, q_)), ScupsEntry[]), t_)
            end
        end
        for l in 1:(N - 1), u in (l + 1):N
            ni = shell_n[l]; li = shell_l[l]
            nj = shell_n[u]; lj = shell_l[u]
            dv = v_ub[u] - v_ub[l]
            gr = g[u] / g[l]
            if ni == nj
                if li >= 0 && lj == li + 1
                    push!(colls, CRColl(l, u, UInt8(3), 0.0, gr, dv, ScupsEntry[],
                                        1.0, ni, li, atom.Z, max(A_life[l], A_life[u])))
                end
                continue
            end
            ΔE = E[u] - E[l]
            if haskey(ch_pairs, (ni, nj))
                # q_dn(u→l) = 8.629e-6 * Υ / sqrt(T) * (g[l]/(2 ni²)) / (2 nj²)
                dn_sc = (g[l] / (2.0 * ni * ni)) / (2.0 * nj * nj)
                push!(colls, CRColl(l, u, UInt8(1), ΔE, gr, dv, ch_pairs[(ni, nj)], dn_sc, ni, nj, atom.Z, 0.0))
            else
                # q_dn(u→l) = johnson_exc_noexp(ni, nj, T; Z) * (g[l] / (2 nj²))
                dn_sc = g[l] / (2.0 * nj * nj)
                push!(colls, CRColl(l, u, UInt8(2), ΔE, gr, dv, ScupsEntry[], dn_sc, ni, nj, atom.Z, 0.0))
            end
        end
    end

    # 4. Collisional ionization descriptors
    ions = Vector{CRIon}(undef, N)
    for i in 1:N
        if atom.Z == 0
            if i == 1
                ions[i] = CRIon(UInt8(1), 1.0, 0, χ[i])
            else
                ns = max(sqrt(RY_ERG / χ[i]), 1.5)
                ions[i] = CRIon(UInt8(2), ns, 1, χ[i])
            end
        else
            ions[i] = CRIon(UInt8(2), Float64(shell_n[i]), atom.Z, χ[i])
        end
    end

    # 5. Threshold-clustered bound–free quadrature panels per level
    bf_panels = [_build_bf_panels_for_level(atom.σ[i], χ[i], ng_eff, lo_ev, hi_ev) for i in 1:N]

    # 6. Exact FreeEnergyEOS Rydberg tail closure (n = nmax_res+1 .. N_EOS)
    eos_tail = Tuple{Float64,Float64,Float64}[]
    if include_eos_tail
        if atom.Z == 1
            for n in (nmax_res + 1):length(HI_DATA)
                En, gn, vn = HI_DATA[n]
                push!(eos_tail, (En, 0.5 * gn, vn)) # divide out proton spin 2 to match ModelAtom g
            end
        elseif atom.Z == 2
            for n in (nmax_res + 1):length(HEII_DATA)
                push!(eos_tail, HEII_DATA[n])
            end
        else
            # HEI_DATA has 29 CHIANTI n≤5 terms + n=6..35 (index 29 + (n - 5))
            idx0 = 29 + (nmax_res - 5) + 1
            for idx in idx0:length(HEI_DATA)
                push!(eos_tail, HEI_DATA[idx])
            end
        end
    end
    top_indices = [i for i in 1:N if shell_n[i] == nmax_res]
    g_top = sum(g[i] for i in top_indices)
    E_top = E[top_indices[1]]
    v_top = v_ub[top_indices[1]]

    mass_lam_ratio = if atom.Z == 1
        (M_H / M_P)^1.5
    elseif atom.Z == 0
        (M_HE / (M_HE - M_E))^1.5
    else
        ((M_HE - M_E) / (M_HE - 2.0 * M_E))^1.5
    end

    return CRAtom(atom.name, atom.Z, N, ng_eff, atom.gplus, mass_lam_ratio,
                  E, g, χ, v_ub, shell_n, lo_ev, hi_ev,
                  lines, twoph, colls, ions, bf_panels,
                  eos_tail, top_indices, g_top, E_top, v_top)
end

# Exact Analytical IFT linear solver for A U = B (B has 2 columns) with zero Dual LU
function _solve_mmat_ift(A::Matrix{Float64}, B::Matrix{Float64})
    return lu!(copy(A)) \ B
end

function _solve_mmat_ift(A::Matrix{ForwardDiff.Dual{Tag,Float64,C}},
                         B::Matrix{ForwardDiff.Dual{Tag,Float64,C}}) where {Tag,C}
    m = size(A, 1)
    Av = Matrix{Float64}(undef, m, m)
    Bv = Matrix{Float64}(undef, m, 2)
    @inbounds for j in 1:m, i in 1:m
        Av[i, j] = ForwardDiff.value(A[i, j])
    end
    @inbounds for k in 1:2, i in 1:m
        Bv[i, k] = ForwardDiff.value(B[i, k])
    end
    F = lu!(Av)
    Uv = F \ Bv
    dU = Array{Float64,3}(undef, m, 2, C)
    Rhs = Matrix{Float64}(undef, m, 2)
    @inbounds for c in 1:C
        for k in 1:2, i in 1:m
            s = ForwardDiff.partials(B[i, k], c)
            for j in 1:m
                s -= ForwardDiff.partials(A[i, j], c) * Uv[j, k]
            end
            Rhs[i, k] = s
        end
        ldiv!(F, Rhs)
        for k in 1:2, i in 1:m
            dU[i, k, c] = Rhs[i, k]
        end
    end
    U = Matrix{ForwardDiff.Dual{Tag,Float64,C}}(undef, m, 2)
    @inbounds for k in 1:2, i in 1:m
        U[i, k] = ForwardDiff.Dual{Tag}(Uv[i, k], ntuple(c -> dU[i, k, c], Val(C)))
    end
    return U
end

@inline function _exp_neg_safe(x)
    return pval(x) > 700.0 ? zero(x) : exp(-x)
end

@inline _lift_t(::Type{S}, x::Float64, Ts::S) where {S} = convert(S, x)
@inline function _lift_t(::Type{S}, x::ForwardDiff.Dual{Tag,Float64,1}, Ts::S) where {S<:ForwardDiff.Dual,Tag}
    return S(ForwardDiff.value(x), ForwardDiff.partials(x)[1] * ForwardDiff.partials(Ts))
end

function _fill_T_rates!(P::Matrix{S}, Φ::Vector{S}, I_E_abs::Matrix{S}, I_E_st::Matrix{S}, I_E_sp::Matrix{S},
                        cr::CRAtom, T1::T1T, Ts::S, nes::S, ncs::S, dm::S, α3::Float64,
                        r_sc_g::AbstractVector, caseB::Bool) where {S,T1T}
    N = cr.N
    kT1     = K_BOLTZ * T1
    inv_kT1 = one(T1) / kT1
    inv_sT1 = one(T1) / sqrt(T1)

    if pval(nes) > 0.0
        @inbounds for cl in cr.colls
            w_ul = _exp_neg_safe(ncs * α3 * cl.dv_ub)
            if cl.kind == UInt8(1)
                Υ1 = zero(T1)
                for sc in cl.scups
                    Υ1 += chianti_ups(sc, T1)
                end
                q_dn1 = 8.629e-6 * Υ1 * cl.scale * inv_sT1
                q_up1 = q_dn1 * cl.g_ratio * _exp_neg_safe(cl.ΔE * inv_kT1)
                P[cl.u, cl.l] += nes * _lift_t(S, q_dn1, Ts)
                P[cl.l, cl.u] += nes * _lift_t(S, q_up1, Ts) * w_ul
            elseif cl.kind == UInt8(2)
                q_ne1 = johnson_exc_noexp(cl.ni, cl.nj, T1; Z = cl.Z)
                q_dn1 = q_ne1 * cl.scale
                q_up1 = q_dn1 * cl.g_ratio * _exp_neg_safe(cl.ΔE * inv_kT1)
                P[cl.u, cl.l] += nes * _lift_t(S, q_dn1, Ts)
                P[cl.l, cl.u] += nes * _lift_t(S, q_up1, Ts) * w_ul
            elseif cl.kind == UInt8(3)
                q_up = pengelly_seaton_q(cl.Z, cl.ni, cl.nj, Ts, nes, cl.A_life)
                P[cl.l, cl.u] += nes * q_up * w_ul
                P[cl.u, cl.l] += nes * (q_up / cl.g_ratio)
            else
                y1    = cl.ΔE * inv_kT1
                q_ne1 = (1.2521e-4 * inv_sT1) * (CHI_H_ERG / cl.ΔE) * cl.scale * 0.2 * expE1(y1)
                q_dn1 = q_ne1 / cl.g_ratio
                q_up1 = q_ne1 * _exp_neg_safe(y1)
                P[cl.u, cl.l] += nes * _lift_t(S, q_dn1, Ts)
                P[cl.l, cl.u] += nes * _lift_t(S, q_up1, Ts) * w_ul
            end
        end
    end

    lam_e3 = _lift_t(S, _lam_e3(T1), Ts)
    Φ_base = (lam_e3 * cr.mass_lam_ratio / (2.0 * cr.gplus)) * exp(-dm)
    Γ_1    = zero(S)

    @inbounds for i in 1:N
        Φ_i = Φ_base * cr.g[i] * _exp_neg_safe(ncs * α3 * cr.v_ub[i])
        Φ[i] = Φ_i
        χ_i  = cr.χ[i]
        R_i  = zero(S)
        α_i  = zero(S)
        if !(caseB && i == 1)
            for pan in cr.bf_panels[i]
                g = pan.g
                rg = r_sc_g[g]
                Elo = pan.E_lo_erg
                E_anchor = max(Elo, χ_i)
                sh_lo = _exp_neg_safe((E_anchor - Elo) * inv_kT1)
                sh_χ  = _exp_neg_safe((E_anchor - χ_i) * inv_kT1)
                sh_0  = _exp_neg_safe(E_anchor * inv_kT1)
                hνv = pan.hν; w4v = pan.w4πσ; w4hv = pan.w4πσ_hν; Bpv = pan.Bpref
                r_p1 = zero(T1); a_sp1 = zero(T1); a_st1 = zero(T1)
                ie_a1 = zero(T1); ie_sp1 = zero(T1); ie_st1 = zero(T1)
                for q in eachindex(hνv)
                    hν = hνv[q]
                    du = (hν - E_anchor) * inv_kT1
                    pval(du) > 700.0 && continue
                    e_u   = exp(-du)
                    ex_lo = e_u * sh_lo
                    ex_χ  = e_u * sh_χ
                    ex_0  = e_u * sh_0
                    x = hν * inv_kT1
                    om = pval(x) > 35.0 ? one(T1) : (pval(x) < 1e-2 ? -expm1(-x) : (one(T1) - ex_0))
                    Bp    = Bpv[q]
                    fac_abs = Bp * ex_lo / om
                    w4  = w4v[q]
                    w4h = w4hv[q]
                    r_p1   += w4h * fac_abs
                    a_sp1  += w4h * Bp * ex_χ
                    a_st1  += w4h * fac_abs * ex_χ
                    ie_a1  += w4  * fac_abs
                    ie_sp1 += w4  * Bp * ex_χ
                    ie_st1 += w4  * fac_abs * ex_χ
                end
                r_p = _lift_t(S, r_p1, Ts)
                R_i += rg * r_p
                α_i += Φ_i * (_lift_t(S, a_sp1, Ts) + rg * _lift_t(S, a_st1, Ts))
                I_E_abs[i, g] += _lift_t(S, ie_a1, Ts)
                I_E_sp[i, g]  += Φ_i * _lift_t(S, ie_sp1, Ts)
                I_E_st[i, g]  += Φ_i * _lift_t(S, ie_st1, Ts)
            end
        end
        i == 1 && (Γ_1 = R_i)
        P[i, N + 1] += R_i
        P[N + 1, i] += nes * α_i

        if pval(nes) > 0.0
            io = cr.ions[i]
            q_ne1 = if io.kind == UInt8(1)
                U1 = io.χ * inv_kT1
                1.75e-8 * (U1^0.35) / (0.180 + U1)
            else
                johnson_ion_noexp(io.n_eff, T1; Z = io.Z, In = io.χ)
            end
            q_ne = _lift_t(S, q_ne1, Ts)
            P[i, N + 1] += nes * _lift_t(S, q_ne1 * _exp_neg_safe(χ_i * inv_kT1), Ts)
            P[N + 1, i] += nes * nes * q_ne * Φ_i
        end
    end
    return Γ_1
end

"""
    solve_atom_qss(cr::CRAtom, T, ne, n_bound, n_ion, E_g, r_sc_g;
                   β_lya=one(T), nc=zero(T), α3=1.0, dmu_nonub=zero(T), caseB=false)

Solve the hybrid Bates–Kingston–McWhirter (1962) collisional–radiative excited-state QSS
system for `cr::CRAtom` with analytical IFT `ForwardDiff.Dual` support.
Returns a NamedTuple with:
- `n_lev::Vector{S}`: level populations `1..N` [cm⁻³]
- `n_tail::S`: Rydberg tail population `n > nmax` [cm⁻³]
- `S_CR, α_CR_ne, S_eff, α_eff_ne, net_ion`: effective CR ionization/recombination rates
- `Γ_1, α_tot`: ground-state photoionization [s⁻¹] and effective recombination [cm³ s⁻¹]
- `Λ_bb_g::Vector{S}`: per-group net bound–bound + two-photon cooling [erg cm⁻³ s⁻¹]
- `α_bf_net_g::Vector{S}`: per-group net bound–free absorption [cm⁻¹] (true − stimulated)
- `α_E_sp_g::Vector{S}`: per-group spontaneous recombination emissivity [erg cm⁻³ s⁻¹]
- `E_exc::S`: total internal electronic excitation energy `Σ n_i E_i` [erg cm⁻³]
- `P_ub::S`: Potekhin unbounding pressure `kT nc α³ Σ n_i v_i` [dyn cm⁻²]
- `u1, up, S1, Sp`: QSS response vectors for diagnostics & departure coefficients `b_n`.
"""
function solve_atom_qss(cr::CRAtom, T, ne, n_bound, n_ion,
                        E_g::AbstractVector, r_sc_g::AbstractVector, inv_norm_g::AbstractVector;
                        β_lya = one(T), nc = zero(T), α3::Float64 = 1.0,
                        dmu_nonub = zero(T), caseB::Bool = false)
    S = promote_type(typeof(T), typeof(ne), typeof(n_bound), typeof(n_ion),
                     eltype(E_g), typeof(β_lya), typeof(nc), typeof(dmu_nonub), Float64)
    N  = cr.N
    ng = cr.ng
    kT = K_BOLTZ * convert(S, T)
    Ts = convert(S, T)
    nes = convert(S, ne)
    ncs = convert(S, nc)
    nb  = convert(S, n_bound)
    ni_ = convert(S, n_ion)
    βl  = convert(S, β_lya)
    dm  = convert(S, dmu_nonub)

    # Zero-element fast path (e.g. pure-H Y=0 runs skip He I / He II cleanly with exact zero types!)
    if pval(nb) == 0.0 && pval(ni_) == 0.0
        z = zero(S)
        return (; n_lev = zeros(S, N), n_tail = z, S_CR = z, α_CR_ne = z,
                  S_eff = z, α_eff_ne = z, net_ion = z, Γ_1 = z, α_tot = z,
                  Λ_bb_g = zeros(S, ng), α_bf_net_g = zeros(S, ng), α_E_sp_g = zeros(S, ng),
                  E_exc = z, P_ub = z, u1 = zeros(S, N - 1), up = zeros(S, N - 1), S1 = z, Sp = z)
    end

    # Exact zero-partial ForwardDiff.Dual fast path (skips Dual arithmetic on 80% inactive zones in 5-color assemble_band!)
    if S <: ForwardDiff.Dual
        zpart = true
        for x in (Ts, nes, nb, ni_, βl, ncs, dm)
            for p in ForwardDiff.partials(x)
                if p != 0.0
                    zpart = false; break
                end
            end
            zpart || break
        end
        if zpart
            for g in 1:ng
                for x in (E_g[g], r_sc_g[g], inv_norm_g[g])
                    if x isa ForwardDiff.Dual
                        for p in ForwardDiff.partials(x)
                            if p != 0.0
                                zpart = false; break
                            end
                        end
                    end
                    zpart || break
                end
                zpart || break
            end
        end
        if zpart
            E_f  = Float64[pval(E_g[g])        for g in 1:ng]
            r_f  = Float64[pval(r_sc_g[g])     for g in 1:ng]
            in_f = Float64[pval(inv_norm_g[g]) for g in 1:ng]
            rf = solve_atom_qss(cr, pval(Ts), pval(nes), pval(nb), pval(ni_), E_f, r_f, in_f;
                                β_lya = pval(βl), nc = pval(ncs), α3 = α3,
                                dmu_nonub = pval(dm), caseB = caseB)
            return (; n_lev = S.(rf.n_lev), n_tail = S(rf.n_tail),
                      S_CR = S(rf.S_CR), α_CR_ne = S(rf.α_CR_ne),
                      S_eff = S(rf.S_eff), α_eff_ne = S(rf.α_eff_ne),
                      net_ion = S(rf.net_ion), Γ_1 = S(rf.Γ_1), α_tot = S(rf.α_tot),
                      Λ_bb_g = S.(rf.Λ_bb_g), α_bf_net_g = S.(rf.α_bf_net_g),
                      α_E_sp_g = S.(rf.α_E_sp_g), E_exc = S(rf.E_exc), P_ub = S(rf.P_ub),
                      u1 = S.(rf.u1), up = S.(rf.up), S1 = S(rf.S1), Sp = S(rf.Sp))
        end
    end

    P = zeros(S, N + 1, N + 1)

    # 1. Bound–bound radiative rates (exact group-Planckian n̄, exact LTE cancellation)
    inv_kT = one(S) / kT
    @inbounds for ln in cr.lines
        b = if caseB && ln.l == 1
            zero(S)
        elseif ln.is_lya
            βl
        else
            one(S)
        end
        pval(b) > 0.0 || continue
        g  = ln.g_line
        x  = ln.ΔE * inv_kT
        dx = (ln.ΔE - cr.lo_ev[g] * EV_ERG) * inv_kT
        om = pval(x) > 35.0 ? one(S) : -expm1(-x)
        nbar = r_sc_g[g] * _exp_neg_safe(dx) / om
        w_ul = _exp_neg_safe(ncs * α3 * ln.dv_ub)
        bA   = b * ln.Aul
        P[ln.u, ln.l] += bA * (one(S) + nbar)
        P[ln.l, ln.u] += bA * ln.g_ratio * w_ul * nbar
    end

    # 2. Two-photon decays (exact LTE reverse)
    @inbounds for tp in cr.twoph
        P[tp.u, tp.l] += tp.A2
        g = tp.g_mid
        dx2 = (tp.ΔE - 2.0 * cr.lo_ev[g] * EV_ERG) * inv_kT
        rg = r_sc_g[g]
        if pval(rg) > 0.0
            w_ul = _exp_neg_safe(ncs * α3 * tp.dv_ub)
            P[tp.l, tp.u] += tp.A2 * tp.g_ratio * w_ul * (rg * rg) * _exp_neg_safe(dx2)
        end
    end

    Φ = Vector{S}(undef, N)
    I_E_abs = zeros(S, N, ng)
    I_E_st  = zeros(S, N, ng)
    I_E_sp  = zeros(S, N, ng)
    t_act = false
    if S <: ForwardDiff.Dual
        for p in ForwardDiff.partials(Ts)
            if p != 0.0
                t_act = true; break
            end
        end
    end
    Γ_1 = if t_act
        _fill_T_rates!(P, Φ, I_E_abs, I_E_st, I_E_sp, cr,
                       ForwardDiff.Dual{Nothing}(pval(Ts), 1.0),
                       Ts, nes, ncs, dm, α3, r_sc_g, caseB)
    else
        _fill_T_rates!(P, Φ, I_E_abs, I_E_st, I_E_sp, cr,
                       pval(Ts), Ts, nes, ncs, dm, α3, r_sc_g, caseB)
    end

    # 5. Assemble & solve strictly diagonally dominant (N-1)×(N-1) excited-state M-matrix via exact IFT
    m = N - 1
    A_exc = zeros(S, m, m)
    B_exc = zeros(S, m, 2)
    @inbounds for r in 1:m
        i = r + 1
        s_out = zero(S)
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
    U = _solve_mmat_ift(A_exc, B_exc)
    u1 = Vector{S}(undef, m)
    up = Vector{S}(undef, m)
    @inbounds for r in 1:m
        u1[r] = U[r, 1]
        up[r] = U[r, 2]
    end

    # 6. Exact FreeEnergyEOS Rydberg tail closure (coupled to top resolved shell nmax)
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
    u1_top = zero(S); up_top = zero(S)
    @inbounds for idx in cr.top_indices
        u1_top += u1[idx - 1]
        up_top += up[idx - 1]
    end
    u_tail_1 = r_tail * u1_top
    u_tail_p = r_tail * up_top

    S1 = u_tail_1; Sp = u_tail_p
    @inbounds for r in 1:m
        S1 += u1[r]
        Sp += up[r]
    end

    # 7. Exact Bates–Kingston–McWhirter (1962) effective CR ionization & recombination rates
    S_CR    = P[1, N + 1]
    α_CR_ne = P[N + 1, 1]
    @inbounds for r in 1:m
        i = r + 1
        S_CR    += u1[r] * P[i, N + 1]
        α_CR_ne += up[r] * P[i, 1]
    end
    inv_1S1  = one(S) / (one(S) + S1)
    S_eff    = S_CR * inv_1S1
    α_eff_ne = α_CR_ne + S_CR * Sp * inv_1S1
    net_ion  = S_eff * nb - α_eff_ne * ni_
    α_tot    = pval(nes) > 0.0 ? (α_CR_ne / nes) : zero(S)

    # 8. Reconstruct level populations n_lev[1..N] + n_tail (exact conservation & positivity)
    n_lev = Vector{S}(undef, N)
    n_tail = zero(S)
    if pval(nb) <= 0.0
        n_lev[1] = zero(S)
        @inbounds for r in 1:m
            n_lev[r + 1] = up[r] * ni_
        end
        n_tail = u_tail_p * ni_
    else
        n1_raw = (nb - Sp * ni_) * inv_1S1
        if pval(n1_raw) > 0.0
            n_lev[1] = n1_raw
            @inbounds for r in 1:m
                n_lev[r + 1] = u1[r] * n1_raw + up[r] * ni_
            end
            n_tail = u_tail_1 * n1_raw + u_tail_p * ni_
        else
            n_lev[1] = zero(S)
            sc_p = pval(Sp * ni_) > 0.0 ? (nb / (Sp * ni_)) : zero(S)
            @inbounds for r in 1:m
                n_lev[r + 1] = sc_p * up[r] * ni_
            end
            n_tail = sc_p * u_tail_p * ni_
        end
    end

    # 9. Exact per-group net bound–bound + two-photon cooling/heating Λ_bb_g[1..ng]
    Λ_bb_g = zeros(S, ng)
    @inbounds for ln in cr.lines
        b = if caseB && ln.l == 1
            zero(S)
        elseif ln.is_lya
            βl
        else
            one(S)
        end
        pval(b) > 0.0 || continue
        g  = ln.g_line
        x  = ln.ΔE / kT
        dx = (ln.ΔE - cr.lo_ev[g] * EV_ERG) / kT
        om = pval(x) > 35.0 ? one(S) : -expm1(-x)
        nbar = r_sc_g[g] * _exp_neg_safe(dx) / om
        w_ul = _exp_neg_safe(ncs * α3 * ln.dv_ub)
        bA   = b * ln.Aul
        Λ_bb_g[g] += ln.ΔE * bA * (n_lev[ln.u] * (one(S) + nbar) - n_lev[ln.l] * ln.g_ratio * w_ul * nbar)
    end
    @inbounds for tp in cr.twoph
        g = tp.g_mid
        dx2 = (tp.ΔE - 2.0 * cr.lo_ev[g] * EV_ERG) / kT
        rg = r_sc_g[g]
        rev = pval(rg) > 0.0 ? (tp.g_ratio * _exp_neg_safe(ncs * α3 * tp.dv_ub) * (rg * rg) * _exp_neg_safe(dx2)) : zero(S)
        Λ_bb_g[g] += tp.ΔE * tp.A2 * (n_lev[tp.u] - n_lev[tp.l] * rev)
    end

    # 10. Exact per-group bound–free net absorption α_bf_net_g [cm⁻¹] & spontaneous emissivity α_E_sp_g [erg cm⁻³ s⁻¹]
    α_bf_net_g = zeros(S, ng)
    α_E_sp_g   = zeros(S, ng)
    ne_ni = nes * ni_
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

    return (; n_lev, n_tail, S_CR, α_CR_ne, S_eff, α_eff_ne, net_ion,
              Γ_1, α_tot, Λ_bb_g, α_bf_net_g, α_E_sp_g, E_exc, P_ub, u1, up, S1, Sp)
end

# Cached default runtime CR triplets (immutable data, thread-safe memoization for custom ng)
const _CR_CACHE_LOCK = ReentrantLock()
const _CR_CACHE = Dict{Tuple{Int,Vector{Float64}},Tuple{CRAtom,CRAtom,CRAtom}}()

function _build_cr_triplet(ng::Int, edges_ev::Vector{Float64})
    # Default runtime models (justified by §6 N-convergence & QSS validity study):
    # - H I & He II: l-resolved n_lres=2 (1s, 2s, 2p) + n=3..16 (17 levels, exact 2s->1s 2γ,
    #   Pengelly-Seaton 2s<->2p, exact Lyα β trapping, exact FreeEnergyEOS n=17..50/35 closure)
    # - He I: 29 CHIANTI v10.1 n≤5 terms + n=6..10 singlet/triplet (39 levels + n=11..35 closure)
    a_H   = build_hydrogenic_lres(1; n_lres = 2, nmax = 16, coll = :chianti)
    a_He1 = build_he1(; nmax = 10)
    a_He2 = build_hydrogenic_lres(2; n_lres = 2, nmax = 16, coll = :chianti)
    return (build_cr_atom(a_H, ng, edges_ev),
            build_cr_atom(a_He1, ng, edges_ev),
            build_cr_atom(a_He2, ng, edges_ev))
end

const _DEFAULT_CR_EDGES_MG6 = collect(DEFAULT_MG6_EDGES_EV)
const DEFAULT_CR_MG6  = _build_cr_triplet(6, _DEFAULT_CR_EDGES_MG6)
const DEFAULT_CR_GREY = _build_cr_triplet(1, Float64[])

function get_cr_atoms(ng::Int, edges_ev::Vector{Float64})
    if ng == 6 && edges_ev == _DEFAULT_CR_EDGES_MG6
        return DEFAULT_CR_MG6
    elseif ng <= 1
        return DEFAULT_CR_GREY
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
                     β_lya=one(T), nc=zero(T), α3_H=1.0, α3_He=1.0,
                     dmu_H=zero(T), dmu_He1=zero(T), dmu_He2=zero(T), caseB=false)

Solve the coupled H I, He I, He II collisional–radiative atomic triplet consistently
(He I recombining from the actual solved He II `1s` ground-state density `cr_He2.n_lev[1]`,
sharing exact group radiation factors `r_sc_g` and `inv_norm_g`).
"""
function solve_cr_triplet(T, ne, nH, nHp, nHe, nHep, nHepp,
                          E_g::AbstractVector, ng::Int, edges_ev::Vector{Float64};
                          β_lya = one(T), nc = zero(T), α3_H::Float64 = 1.0, α3_He::Float64 = 1.0,
                          dmu_H = zero(T), dmu_He1 = zero(T), dmu_He2 = zero(T),
                          caseB::Bool = false)
    cr_H_m, cr_He1_m, cr_He2_m = get_cr_atoms(ng, edges_ev)
    S = promote_type(typeof(T), typeof(ne), typeof(nH), typeof(nHp), typeof(nHe),
                     typeof(nHep), typeof(nHepp), eltype(E_g), typeof(β_lya), typeof(nc), Float64)
    ng_eff = cr_H_m.ng
    kT   = K_BOLTZ * convert(S, T)
    Btot = A_RAD * convert(S, T)^4
    r_sc_g     = Vector{S}(undef, ng_eff)
    inv_norm_g = Vector{S}(undef, ng_eff)
    @inbounds for g in 1:ng_eff
        xlo = cr_H_m.lo_ev[g] * EV_ERG / kT
        xhi = isfinite(cr_H_m.hi_ev[g]) ? (cr_H_m.hi_ev[g] * EV_ERG / kT) : Inf
        bs  = planck_frac_scaled(xlo, xhi)
        inv_norm_g[g] = one(S) / (Btot * bs)
        Eg = (ng > 0 && g <= length(E_g)) ? convert(S, E_g[g]) : zero(S)
        r_sc_g[g] = Eg * inv_norm_g[g]
    end

    # Solve H I, He II (first, so He⁺ 1s ground state is exact!), then He I
    res_H   = solve_atom_qss(cr_H_m,   T, ne, nH,   nHp,   E_g, r_sc_g, inv_norm_g;
                             β_lya = β_lya, nc = nc, α3 = α3_H,  dmu_nonub = dmu_H,   caseB = caseB)
    res_He2 = solve_atom_qss(cr_He2_m, T, ne, nHep, nHepp, E_g, r_sc_g, inv_norm_g;
                             β_lya = one(S), nc = nc, α3 = α3_He, dmu_nonub = dmu_He2, caseB = caseB)
    # He I recombines from He⁺ ground state 1s (res_He2.n_lev[1])!
    nHep_1s = res_He2.n_lev[1]
    res_He1 = solve_atom_qss(cr_He1_m, T, ne, nHe,  nHep_1s, E_g, r_sc_g, inv_norm_g;
                             β_lya = one(S), nc = nc, α3 = α3_He, dmu_nonub = dmu_He1, caseB = caseB)
    return (H = res_H, He1 = res_He1, He2 = res_He2,
            models = (cr_H_m, cr_He1_m, cr_He2_m))
end

export Level, AtomModel, ATOM_HI, ATOM_HEI, ATOM_HEII, nlev, νline,
       hyd_f, hyd_f_approx, hyd_f_nl, hyd_A_nl, hyd_sigma_nl,
       johnson_exc, johnson_exc_noexp, johnson_ion, johnson_ion_noexp, pengelly_seaton_q,
       read_elvlc, read_scups, read_wgfa, chianti_ups, chianti_collapsed,
       build_hydrogenic, build_hydrogenic_lres, build_he1,
       bf_rates_and_energy, solve_atom, solve_upper,
       line_emissivity, shell_line_emissivity, atomic_line_cooling,
       CRLine, CRTwoPhoton, CRColl, CRIon, CRBFPanel, CRAtom,
       build_cr_atom, get_cr_atoms, solve_atom_qss, solve_cr_triplet

end # module ModelAtom
