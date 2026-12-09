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
- Single runtime collisional–radiative solver (`CRAtom`, `solve_atom_qss`, `solve_cr_triplet`)
  used uniformly for both multigroup (`ng ≥ 1`) and zero-group (`ng == 0`) runs, including
  derived single-flight escape probabilities for all resonance/Lyman lines (`1s → np`,
  `1¹S → n¹P`) and radiative recombination cascade feed from Rydberg shells `n > nmax`
  (`nmax + 1 .. 500`) with exact Milne LTE detailed balance.
"""
module ModelAtom

using LinearAlgebra
using ForwardDiff
using ..Constants: C_LIGHT, H_PLANCK, K_BOLTZ, EV_ERG, E_CHARGE, M_E, M_H, M_P, M_HE, A_BOHR, A_RAD,
                   CHI_H_ERG, CHI_HE1_ERG, CHI_HE2_ERG, DEFAULT_MG6_EDGES_EV, TITAN_MAX_SLOTS, titan_slot
using ..FermiDirac: pval
using ..DualIFT: _allfinite, _anynz, _hasder, _ift_factor, _ift_solve, _IFTBaseWS, IFTWorkspace, ift_solve!
using ..MultigroupRad: planck_frac_scaled
using ..FreeEnergyEOS: HI_DATA, HEI_DATA, HEII_DATA, potekhin_ln_w_ratio, lnZ_atom, _lnZ_ideal
using ..AtomicData: KRAMERS_C, gaunt_bf, sigma_hyd_bf, sigma_he1_bf
using ..LyaPressure: lya_escape_prob, voigt_escape_prob

# Codegen barrier around the (inlinable) Voigt escape probability.  In the pre-optimisation solver (71f8afb) this call
# was inlined into the big per-line loops of `solve_atom_qss`; with ForwardDiff duals of chunk size 5 (and others) the
# LLVM SLP vectorizer then miscompiled `b * ln.Aul` / `b`'s partial lanes (non-deterministic garbage in single partial
# lanes of Λ_bb; absent with `-O0`, `-O1`, `JULIA_LLVM_ARGS=-vectorize-slp=false`, or this barrier; not an out-of-bounds
# or uninitialised read: `--check-bounds=yes` and NaN-filled `undef` buffers behave identically).  The call is one per
# resonance line, so the barrier costs nothing measurable.
@noinline _voigt_beta(τ0, a) = voigt_escape_prob(τ0, a)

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
    return _johnson_exc_eval(_johnson_exc_pre(n, np, Z), T)
end

"""T-independent factors of the Johnson (1972) excitation rate `n → np` (hoisted once per `CRColl`)."""
struct JohnsonExcPre
    n::Int; np::Int; Z::Int
    Enn::Float64   # CHI_H * x / n²
    dr::Float64    # rn * x
    er::Float64    # exp(-dr)
    c1::Float64    # 2 n² / x
    A::Float64
    BA::Float64    # B - A log(2 n² / x)
end

function _johnson_exc_pre(n::Int, np::Int, Z::Int)
    x   = 1.0 - (n / np)^2
    Enn = CHI_H_ERG * x / (n * n)
    rn  = n == 1 ? 0.45 : 1.94 * n^(-1.57)
    bn  = n == 1 ? -0.603 : (4.0 - 18.63 / n + 36.24 / (n * n) - 28.09 / (n * n * n)) / n
    A   = 2.0 * n * n / x * hyd_f(n, np)
    B   = 4.0 * n^4 / (np^3 * x * x) * (1.0 + 4.0 / (3.0 * x) + bn / (x * x))
    dr  = rn * x
    return JohnsonExcPre(n, np, Z, Enn, dr, exp(-dr), 2.0 * n * n / x, A, B - A * log(2.0 * n * n / x))
end

@inline function _johnson_exc_eval(jp::JohnsonExcPre, T)
    Z   = jp.Z
    Tz  = T / (Z * Z)
    kT  = K_BOLTZ * Tz
    y   = jp.Enn / kT
    z   = jp.dr + y
    er  = jp.er
    E1y = expE1(y); E2y = one(y) - y * E1y
    eZ  = expE1(z)
    E1z = eZ * er; E2z = er * (one(z) - z * eZ)
    pref = sqrt(8.0 * kT / (π * M_E)) * jp.c1 * π * A_BOHR^2 * (y * y)
    val  = pref * (jp.A * ((1.0 / y + 0.5) * E1y - (1.0 / z + 0.5) * E1z) +
                   jp.BA * (E2y / y - E2z / z)) / (Z^3)
    return pval(val) > 0.0 ? val : zero(val)
end

# Voronov (1997, ADNDT 65, 1) fit parameters (P, A [cm³ s⁻¹], X, K) for ground-state ionization;
# single source for the He I 1¹S rate of the model atoms and the reference `k_coll_ion_*`.
const VORONOV97_H   = (0.0, 2.91e-8, 0.232, 0.39)
const VORONOV97_HE1 = (0.0, 1.75e-8, 0.180, 0.35)
const VORONOV97_HE2 = (1.0, 2.05e-9, 0.265, 0.25)

"""Voronov (1997) ground-state ionization parameters of the hydrogenic ion with charge `Z` (1: H I, 2: He II)."""
@inline voronov_hydrogenic_par(Z::Int) = Z == 1 ? VORONOV97_H : VORONOV97_HE2

"""
    voronov_pref(T, χ_erg, P, A, X, K)

Pre-exponential factor `A (1 + P √U) U^K / (X + U)` [cm³ s⁻¹] of Voronov (1997, ADNDT 65, 1)
electron-impact collisional ionization (`k = pref * exp(-U)`, `U = χ / (k_B T)`).
Factored out so 3-body recombination `k_3r = pref * exp(-lnK_noexp)` cancels `exp(±χ/kT)`
analytically to machine precision at all `T > 0`.
- Validity range: `10³ K ≤ T ≤ 10⁸ K`.
"""
@inline function voronov_pref(T, χ_erg::Float64, P::Float64, A::Float64, X::Float64, K::Float64)
    U = χ_erg / (K_BOLTZ * T)
    return A * (1.0 + P * sqrt(U)) * (U^K) / (X + U)
end

@inline voronov_pref(T, χ_erg::Float64, par::NTuple{4,Float64}) = voronov_pref(T, χ_erg, par...)

"""Voronov (1997) collisional ionization coefficient `pref * exp(-χ/kT)` [cm³ s⁻¹]; zero for `χ/kT > 700`."""
@inline function voronov_ion(T, χ_erg::Float64, par::NTuple{4,Float64})
    U = χ_erg / (K_BOLTZ * T)
    pval(U) > 700.0 && return zero(T)
    return voronov_pref(T, χ_erg, par) * exp(-U)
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
    return _johnson_ion_eval(_johnson_ion_pre(n, Z, In), T)
end

"""T-independent factors of the Johnson (1972) ionization rate from level `n` (hoisted once per `CRIon`)."""
struct JohnsonIonPre
    Z::Int
    In::Float64
    rn::Float64
    er::Float64    # exp(-rn)
    An::Float64
    c1::Float64    # 2 n²
    BA::Float64    # Bn - An log(2 n²)
end

function _johnson_ion_pre(n::Real, Z::Int, In::Float64)
    rn = n == 1 ? 0.45 : 1.94 * n^(-1.57)
    bn = n == 1 ? -0.603 : (4.0 - 18.63 / n + 36.24 / (n * n) - 28.09 / (n * n * n)) / n
    g  = n == 1 ? (1.1330, -0.4059, 0.07014) :
         (n isa Integer && n == 2) ? (1.0785, -0.2319, 0.02947) :
         (0.9935 + 0.2328 / n - 0.1296 / (n * n),
          -(0.6282 - 0.5598 / n + 0.5299 / (n * n)) / n,
          (0.3887 - 1.181 / n + 1.470 / (n * n)) / (n * n))
    An = (32.0 / (3.0 * sqrt(3.0) * π)) * n * (g[1] / 3.0 + g[2] / 4.0 + g[3] / 5.0)
    Bn = (2.0 / 3.0) * n * n * (5.0 + bn)
    return JohnsonIonPre(Z, In, rn, exp(-rn), An, 2.0 * n * n, Bn - An * log(2.0 * n * n))
end

@inline function _johnson_ion_eval(jp::JohnsonIonPre, T)
    Z  = jp.Z
    Tz = T / (Z * Z)
    kT = K_BOLTZ * Tz
    y  = jp.In / kT
    z  = jp.rn + y
    er = jp.er
    E0y = one(y) / y; E1y = expE1(y); E2y = one(y) - y * E1y
    eZ  = expE1(z)
    E0z = er / z;     E1z = er * eZ; E2z = er * (one(z) - z * eZ)
    ξy  = E0y - 2.0 * E1y + E2y
    ξz  = E0z - 2.0 * E1z + E2z
    pref = sqrt(8.0 * kT / (π * M_E)) * jp.c1 * π * A_BOHR^2 * (y * y)
    val  = pref * (jp.An * (E1y / y - E1z / z) + jp.BA * (ξy - ξz)) / (Z^3)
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
    # One rate per reaction: ground-state (n = 1) ionization is the Voronov (1997) fit (as in k_coll_ion_*);
    # Johnson (1972) eq. 39 is used for the excited shells n >= 2 only.
    qion_lres = (i::Int, T::Float64) -> nl_info[i][1] == 1 ?
        voronov_ion(T, χ1, voronov_hydrogenic_par(Z)) : johnson_ion(nl_info[i][1], T; Z)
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
        t == 1 && return voronov_ion(T, CHI_HE1_ERG, VORONOV97_HE1)
        ns = sqrt(RY_ERG / levels[t].χ)
        return johnson_ion(max(ns, 1.5), T; In = levels[t].χ)
    end
    return AtomModel("He I", 0, levels, 2.0, f, A, A2, σ, qexc_he1, qion_he1, :chianti)
end

# ==============================================================================
# 4. Runtime Unified Multilevel Collisional–Radiative (CR) Atomic Model
#    with Exact Analytical Implicit-Function-Theorem (IFT) ForwardDiff,
#    All-Lyman Escape Probabilities, and n > nmax Recombination Cascade Feed
# ==============================================================================
const _GL4_X = (
    0.06943184420297371, 0.33000947820757187, 0.6699905217924281, 0.9305681557970262,
)
const _GL4_W = (
    0.17392742256872693, 0.3260725774312731,  0.3260725774312731, 0.17392742256872693,
)
const _GL8_X = (
    0.019855071751231884, 0.10166676129318663, 0.23723379504183550, 0.40828267875217510,
    0.59171732124782490,  0.76276620495816450, 0.89833323870681340, 0.98014492824876810,
)
const _GL8_W = (
    0.05061426814518813, 0.11119051722668724, 0.15685332293894364, 0.18134189168918100,
    0.18134189168918100, 0.15685332293894364, 0.11119051722668724, 0.05061426814518813,
)
const _BF_OFFSET_EV = (0.0, 0.02, 0.25, 3.0, 35.0, 400.0, 3000.0)

struct CRLine
    l::Int
    u::Int
    g_line::Int        # photon group containing ν_{lu} (0 when ng == 0)
    ΔE::Float64        # E_u - E_l [erg]
    Aul::Float64       # Einstein A_{u→l} [s⁻¹]
    g_ratio::Float64   # g_u / g_l
    dv_ub::Float64     # v_ub[u] - v_ub[l] [cm³]
    is_res::Bool       # true for ALL ground-state resonance/Lyman lines (l == 1)
    sigma0_T1::Float64 # derived line-center cross-section factor σ_0(T) * √T [cm² K^{1/2}]
    av_T1::Float64     # derived natural Voigt damping factor a_v(T) * √T = Γ_u / (4π Δν_D(1 K)) [K^{1/2}]
end

struct CRTwoPhoton
    l::Int
    u::Int
    g_mid::Int        # photon group containing ν_{lu} / 2 (0 when ng == 0)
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
    jidx::Int                  # kind 2: index into `CRAtom.jexc` (shared Johnson factors of equal (ni, nj, Z)); else 0
end

CRColl(l, u, kind::UInt8, ΔE, g_ratio, dv_ub, scups, scale, ni, nj, Z, A_life) =
    CRColl(l, u, kind, ΔE, g_ratio, dv_ub, scups, scale, ni, nj, Z, A_life, 0)

struct CRIon
    kind::UInt8       # 1=Voronov (1997) ground state (He I 1¹S, H I 1s, He II 1s), 2=Johnson (1972)
    n_eff::Float64    # effective quantum number n or n*
    Z::Int
    χ::Float64        # ionization energy [erg]
    jidx::Int         # kind 2: index into `CRAtom.jion` (shared Johnson factors of equal (n_eff, Z, In)); else 0
end

CRIon(kind::UInt8, n_eff::Float64, Z::Int, χ::Float64) = CRIon(kind, n_eff, Z, χ, 0)

struct CRBFPanel
    g::Int                      # photon group index ∈ 1..ng (or 1 when ng == 0)
    E_lo_erg::Float64           # lower edge of group g [erg]
    hν::Vector{Float64}         # [erg]
    w4πσ::Vector{Float64}       # 4π σ(ν) w_dν [cm² Hz]
    w4πσ_hν::Vector{Float64}    # 4π σ(ν) w_dν / (hν) [cm² Hz erg⁻¹]
    Bpref::Vector{Float64}      # 2 h ν³ / c² [erg cm⁻² s⁻¹ Hz⁻¹ sr⁻¹]
    set::Int                    # index into `CRAtom.bf_sets` (levels sharing identical nodes share their T-only node factors)
end

CRBFPanel(g, E_lo_erg, hν, w4πσ, w4πσ_hν, Bpref) = CRBFPanel(g, E_lo_erg, hν, w4πσ, w4πσ_hν, Bpref, 0)

"""Frequency-node set shared by every panel with identical `(g, E_lo, χ_level, hν, Bpref)`; the T-only
node factors (`exp(-(hν-E_a)/kT)`, `Bp e^{-..}/(1-e^{-hν/kT})`) are evaluated once per set and call."""
struct CRBFSet
    g::Int
    E_lo_erg::Float64
    χ::Float64
    hν::Vector{Float64}
    Bpref::Vector{Float64}
    off::Int                    # offset of this set's nodes in the per-call node scratch
end

"""Rydberg shell (or composite log-n bin) above `nmax` for radiative recombination cascade feed."""
struct CRTailShell
    n_eff::Float64    # principal quantum number n
    w_shells::Float64 # shell multiplicity (1.0 for individual shells, Δn for composite bins)
    g_tot::Float64    # total shell statistical weight (2 n² for H I/He II, 4 n² for He I)
    χ::Float64        # ionization energy Z_eff² Ry / n² [erg]
    ν_th::Float64     # threshold frequency χ / h [Hz]
    sig_th::Float64   # Kramers threshold cross section [cm²] (before Gaunt factor)
    v_ub::Float64     # Potekhin unbounding volume [cm³]
    Z_eff::Int        # effective ionic core charge (1 for H I & He I, 2 for He II)
end

"""Precomputed `C²` Quintic-Hermite `ln(T)` spline table of temperature-only pre-exponential CR rates
(`T ∈ [30 K, 10⁸ K]`, `192` uniform `ln(T)` intervals), reconstructing detailed-balance pairs via exact
Milne/Boltzmann algebraic identities (`< 10⁻¹⁴` LTE detailed balance, zero locks, zero `_TBlock` heap allocations)."""
struct _TRateTable
    coll_rows::Vector{Int}      # 0 for kind == 3 (Pengelly-Seaton), else 1..n_coll_act
    ion_row0::Int               # level i = 1..N is row ion_row0 + i
    pan_row0::Int               # bound-free panel p = 1..n_pan starts at pan_row0 + stride*(p-1)
    n_pan::Int
    pan_E_lo::Vector{Float64}
    pan_chi::Vector{Float64}
    pan_E_a::Vector{Float64}
    tail_row0::Int              # active tail piece m = 1..n_tl_act starts at tail_row0 + stride*(m-1)
    n_tl_act::Int
    tl_ti::Vector{Int}
    tl_E_lo::Vector{Float64}
    tl_chi::Vector{Float64}
    tl_E_a::Vector{Float64}
    tl_E_min::Vector{Float64}
    n_rows::Int
    knots::Matrix{Float64}      # (3 * n_rows) × (_TTAB_NINT + 1): (y, dy/du * du, d²y/du² * du²)
end

struct CRAtom
    name::String
    Z::Int                              # 1=H I, 0=He I, 2=He II
    N::Int                              # number of resolved bound levels
    ng::Int                             # number of radiation groups (0 for radiation-free runs!)
    gplus::Float64                      # statistical weight of next ion ground state
    mass_lam_ratio::Float64             # (m_atom / m_ion)^1.5 matching FreeEnergyEOS _lam3
    E::Vector{Float64}                  # level energies [erg]
    g::Vector{Float64}                  # statistical weights
    χ::Vector{Float64}                  # ionization potentials [erg]
    v_ub::Vector{Float64}               # Potekhin unbounding volumes [cm³]
    shell_n::Vector{Int}                # principal quantum number n for each level
    lo_ev::Vector{Float64}              # ng lower group edges [eV] (empty when ng == 0)
    hi_ev::Vector{Float64}              # ng upper group edges [eV] (empty when ng == 0)
    lines::Vector{CRLine}
    twoph::Vector{CRTwoPhoton}
    colls::Vector{CRColl}
    ions::Vector{CRIon}
    bf_panels::Vector{Vector{CRBFPanel}} # bf_panels[i] for level i = 1..N
    eos_tail::Vector{Tuple{Float64,Float64,Float64}} # (E_erg, g_atom_units, v_ub) for n > nmax
    rec_tail::Vector{CRTailShell}        # n = nmax+1 .. 500 recombination cascade feed into top_indices
    top_indices::Vector{Int}            # resolved top-shell indices coupled to eos_tail & rec_tail
    g_top::Float64                      # sum(g[top_indices])
    E_top::Float64                      # energy of top resolved shell [erg]
    v_top::Float64                      # v_ub of top resolved shell [cm³]
    tail_edges_erg::Vector{Float64}     # interior group edges [erg] splitting the n > nmax tail continuum
                                        # (the ng upper edges but the last; default MG6 edges when ng == 0)
    # Exact common-subexpression tables (same inputs -> same function value), built once in `build_cr_atom`
    jexc::Vector{JohnsonExcPre}         # unique Johnson excitation factor sets, indexed by `CRColl.jidx`
    jion::Vector{JohnsonIonPre}         # unique Johnson ionization factor sets, indexed by `CRIon.jidx`
    bf_sets::Vector{CRBFSet}            # unique bound-free node sets, indexed by `CRBFPanel.set`
    n_bf_nodes::Int                     # total number of nodes over `bf_sets`
    uid::Int                            # process-unique id
    ttab_lck::Threads.SpinLock          # lazy init lock for Quintic-Hermite _TRateTable
    ttab::Base.RefValue{Union{Nothing,_TRateTable}}
end

const _CRATOM_UID = Threads.Atomic{Int}(0)
# unique within and across processes/precompile images: wall-clock ns xor a per-process counter
_new_cratom_uid() = Int(time_ns() & 0x3fffffffffffffff) ⊻ (Threads.atomic_add!(_CRATOM_UID, 1) << 20)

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
    ng_in = max(ng, 0)
    lo_ev = ng_in > 0 ? [g == 1 ? 0.0 : edges_ev[g - 1] for g in 1:ng_in] : Float64[]
    hi_ev = ng_in > 0 ? [g == ng_in ? Inf : edges_ev[g] for g in 1:ng_in] : Float64[]
    # Spontaneous bound–free quadrature uses the same internal frequency breakpoints when ng == 0
    # so ng == 0 and ng == 6 (with E_g = 0) agree to machine precision!
    ng_bf = ng_in > 0 ? ng_in : (length(DEFAULT_MG6_EDGES_EV) + 1)
    lo_bf = ng_in > 0 ? lo_ev : vcat(0.0, collect(DEFAULT_MG6_EDGES_EV))
    hi_bf = ng_in > 0 ? hi_ev : vcat(collect(DEFAULT_MG6_EDGES_EV), Inf)

    E = [lv.E for lv in atom.levels]
    g = [lv.g for lv in atom.levels]
    χ = [lv.χ for lv in atom.levels]
    v_ub = [lv.v_ub for lv in atom.levels]
    parsed = [_parse_level_nl(atom, i) for i in 1:N]
    shell_n = [p[1] for p in parsed]
    shell_l = [p[2] for p in parsed]
    mult_v  = [p[3] for p in parsed]
    nmax_res = maximum(shell_n)
    m_atom = atom.Z == 1 ? M_H : M_HE

    # Total upper-level radiative decay rate Γ_u = Σ_{l<u} A_{ul} + A_{2γ} [s⁻¹]
    # (used both for natural Voigt damping a_v(T) = Γ_u / (4π Δν_D(T)) and collisional rates)
    A_life = [sum(atom.A[i, :]) for i in 1:N]
    for (u, _, A2) in atom.A2
        A_life[u] += A2
    end

    # 1. Bound–bound radiative lines (with exact derived σ_0(T)√T and a_v(T)√T for ALL resonance lines l == 1)
    lines = CRLine[]
    for l in 1:(N - 1), u in (l + 1):N
        Aul = atom.A[u, l]
        Aul > 0.0 || continue
        ΔE = E[u] - E[l]
        ΔE > 0.0 || continue
        gl = ng_in > 0 ? _find_group_ev(ΔE / EV_ERG, ng_in, edges_ev) : 0
        is_res = (l == 1)
        ν_lu = ΔE / H_PLANCK
        # Derived thermal line-center cross-section factor σ_0(T)*√T = (√π e²/(m_e c)) f_lu / ((ν/c)√(2 k_B / m_atom))
        f_lu = atom.f[l, u] > 0.0 ? atom.f[l, u] : (Aul * (g[u] / g[l]) / (ACOEF * ν_lu * ν_lu))
        ΔνD_T1 = (ν_lu / C_LIGHT) * sqrt(2.0 * K_BOLTZ / m_atom)
        sigma0_T1 = is_res ? ((sqrt(π) * E_CHARGE * E_CHARGE / (M_E * C_LIGHT)) * f_lu / ΔνD_T1) : 0.0
        av_T1     = is_res ? (A_life[u] / (4.0 * π * ΔνD_T1)) : 0.0
        push!(lines, CRLine(l, u, gl, ΔE, Aul, g[u] / g[l], v_ub[u] - v_ub[l], is_res, sigma0_T1, av_T1))
    end

    # 2. Two-photon decays
    twoph = CRTwoPhoton[]
    for (u, l, A2) in atom.A2
        A2 > 0.0 || continue
        ΔE = E[u] - E[l]
        gmid = ng_in > 0 ? _find_group_ev(0.5 * ΔE / EV_ERG, ng_in, edges_ev) : 0
        push!(twoph, CRTwoPhoton(l, u, gmid, ΔE, A2, g[u] / g[l], v_ub[u] - v_ub[l]))
    end

    # 3. Collisional excitation/de-excitation descriptors (zero Dict lookups at runtime)
    colls = CRColl[]
    if atom.Z == 0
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
                push!(colls, CRColl(l, u, UInt8(2), ΔE, gr, dv, ScupsEntry[],
                                    g[l] / g_sh_u * (ni * ni / (g_sh_l / mult_v[l])), ni, nj, 1, 0.0))
            elseif atom.f[l, u] > 1e-4
                push!(colls, CRColl(l, u, UInt8(4), ΔE, gr, dv, ScupsEntry[], atom.f[l, u], 0, 0, 0, 0.0))
            end
        end
    else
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
                dn_sc = (g[l] / (2.0 * ni * ni)) / (2.0 * nj * nj)
                push!(colls, CRColl(l, u, UInt8(1), ΔE, gr, dv, ch_pairs[(ni, nj)], dn_sc, ni, nj, atom.Z, 0.0))
            else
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
            # kind 1: Voronov (1997) ground state (n = 1) of H I / He II; kind 2: Johnson (1972) for n >= 2
            ions[i] = CRIon(shell_n[i] == 1 ? UInt8(1) : UInt8(2), Float64(shell_n[i]), atom.Z, χ[i])
        end
    end

    # 5. Threshold-clustered bound–free quadrature panels per level
    bf_panels = [_build_bf_panels_for_level(atom.σ[i], χ[i], ng_bf, lo_bf, hi_bf) for i in 1:N]

    # 6. Exact FreeEnergyEOS Rydberg tail closure (n = nmax_res+1 .. N_EOS)
    eos_tail = Tuple{Float64,Float64,Float64}[]
    if include_eos_tail
        if atom.Z == 1
            for n in (nmax_res + 1):length(HI_DATA)
                En, gn, vn = HI_DATA[n]
                push!(eos_tail, (En, 0.5 * gn, vn))
            end
        elseif atom.Z == 2
            for n in (nmax_res + 1):length(HEII_DATA)
                push!(eos_tail, HEII_DATA[n])
            end
        else
            idx0 = 29 + (nmax_res - 5) + 1
            for idx in idx0:length(HEI_DATA)
                push!(eos_tail, HEI_DATA[idx])
            end
        end
    end

    # 7. Recombination cascade feed above nmax (10 log-spaced composite bins covering n = nmax+1 .. 500;
    #    within 0.3% of exact 484-shell sum / <0.02% of total α_A and 4.6x faster per zone!)
    rec_tail = CRTailShell[]
    Z_eff = atom.Z == 2 ? 2 : 1
    g_mult = atom.Z == 0 ? 4.0 : 2.0 # He I singlet (1) + triplet (3) = 4 n²; H I & He II = 2 n²
    @inline function _mk_tail_shell(n_eff::Float64, w_sh::Float64)
        χ_n   = (Z_eff * Z_eff * RY_ERG) / (n_eff * n_eff)
        ν_th  = χ_n / H_PLANCK
        sig_t = KRAMERS_C * (Float64(Z_eff)^4) / ((n_eff^5) * (ν_th^3))
        # Exact Potekhin rms radius formula matching FreeEnergyEOS HI_DATA/HEI_DATA/HEII_DATA
        # (guarantees sh.v_ub > cr.v_top strictly for all n > nmax -> exact 1e-15 LTE detailed balance!)
        v_n = (4.0 * π / 3.0) * (A_BOHR * n_eff * sqrt((7.0 * n_eff * n_eff + 5.0) / 4.0) / Z_eff)^3
        return CRTailShell(n_eff, w_sh, g_mult * n_eff * n_eff, χ_n, ν_th, sig_t, v_n, Z_eff)
    end
    nbins_tail = 10
    n_lo_e = Float64(nmax_res) + 0.5
    n_hi_e = 500.5
    if n_hi_e > n_lo_e
        ratio_b = (n_hi_e / n_lo_e)^(1.0 / nbins_tail)
        for b in 0:(nbins_tail - 1)
            ea = n_lo_e * ratio_b^b
            eb = n_lo_e * ratio_b^(b + 1)
            push!(rec_tail, _mk_tail_shell(sqrt(ea * eb), eb - ea))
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

    # Exact common subexpressions: collisions of equal (ni, nj, Z), ionizations of equal (n_eff, Z, In) and
    # bound-free panels with identical node sets evaluate the same function of T on the same inputs.
    jexc = JohnsonExcPre[]; jexc_map = Dict{Tuple{Int,Int,Int},Int}()
    for (k, c) in enumerate(colls)
        c.kind == UInt8(2) || continue
        id = get!(jexc_map, (c.ni, c.nj, c.Z)) do
            push!(jexc, _johnson_exc_pre(c.ni, c.nj, c.Z)); length(jexc)
        end
        colls[k] = CRColl(c.l, c.u, c.kind, c.ΔE, c.g_ratio, c.dv_ub, c.scups, c.scale, c.ni, c.nj, c.Z, c.A_life, id)
    end
    jion = JohnsonIonPre[]; jion_map = Dict{Tuple{Float64,Int,Float64},Int}()
    for (i, io) in enumerate(ions)
        io.kind == UInt8(2) || continue
        In = io.χ / (io.Z * io.Z)
        id = get!(jion_map, (io.n_eff, io.Z, In)) do
            push!(jion, _johnson_ion_pre(io.n_eff, io.Z, In)); length(jion)
        end
        ions[i] = CRIon(io.kind, io.n_eff, io.Z, io.χ, id)
    end
    bf_sets = CRBFSet[]; bf_map = Dict{Tuple{Int,Float64,Float64,Vector{Float64},Vector{Float64}},Int}()
    n_bf_nodes = 0
    for i in 1:N, (k, pan) in enumerate(bf_panels[i])
        id = get!(bf_map, (pan.g, pan.E_lo_erg, χ[i], pan.hν, pan.Bpref)) do
            push!(bf_sets, CRBFSet(pan.g, pan.E_lo_erg, χ[i], pan.hν, pan.Bpref, n_bf_nodes))
            n_bf_nodes += length(pan.hν)
            length(bf_sets)
        end
        bf_panels[i][k] = CRBFPanel(pan.g, pan.E_lo_erg, pan.hν, pan.w4πσ, pan.w4πσ_hν, pan.Bpref, id)
    end

    return CRAtom(atom.name, atom.Z, N, ng_in, atom.gplus, mass_lam_ratio,
                  E, g, χ, v_ub, shell_n, lo_ev, hi_ev,
                  lines, twoph, colls, ions, bf_panels,
                  eos_tail, rec_tail, top_indices, g_top, E_top, v_top,
                  hi_bf[1:(end - 1)] .* EV_ERG,
                  jexc, jion, bf_sets, n_bf_nodes, _new_cratom_uid(),
                  Threads.SpinLock(), Ref{Union{Nothing,_TRateTable}}(nothing))
end

# Exact Analytical IFT linear solver for A U = B (B has 2 columns) with zero Dual LU
#
# Failure convention (Unification rule 6; same as the rest of the microphysics on a Newton trial state): a non-finite or
# singular system is NOT an exception.  The solve returns NaN in every value and every partial, the atom outputs are
# then non-finite, the residual is non-finite and the line search / `advance_step!` reject the trial state.  `lu!` would
# throw an untyped `ArgumentError` (LAPACK `chkfinite`) that escapes the step.
@inline _nan_of(::Type{Float64}) = NaN
@inline _nan_of(::Type{ForwardDiff.Dual{Tag,V,C}}) where {Tag,V,C} =
    ForwardDiff.Dual{Tag}(_nan_of(V), ForwardDiff.Partials{C,V}(ntuple(_ -> _nan_of(V), Val(C))))

@inline function _solve_mmat_ift_f64!(U::Matrix{Float64}, A::Matrix{Float64}, B::Matrix{Float64})
    if !all(isfinite, A)
        fill!(U, NaN)
        return U
    end
    F = lu!(A; check = false)
    if !issuccess(F)
        fill!(U, NaN)
        return U
    end
    copyto!(U, B)
    ldiv!(F, U)
    return U
end

_solve_mmat_ift(A::Matrix{Float64}, B::Matrix{Float64}) =
    _solve_mmat_ift_f64!(Matrix{Float64}(undef, size(B)...), copy(A), B)

function _solve_mmat_ift(A::Matrix{ForwardDiff.Dual{Tag,Float64,C}},
                         B::Matrix{ForwardDiff.Dual{Tag,Float64,C}}) where {Tag,C}
    m = size(A, 1)
    U = Matrix{ForwardDiff.Dual{Tag,Float64,C}}(undef, m, 2)
    return _solve_mmat_ift!(U, Matrix{Float64}(undef, m, m), Matrix{Float64}(undef, m, 2),
                            Matrix{Float64}(undef, m, 2), Matrix{Float64}(undef, m, 2 * C), A, B)
end

@inline _sub_scaled(s::NTuple{C,Float64}, p::NTuple{C,Float64}, u::Float64) where {C} =
    ntuple(c -> @inbounds(s[c] - p[c] * u), Val(C))

# Dual IFT solve with caller-provided scratch (U: m×2; Av, Bv, Uv: m×m, m×2, m×2; Rhs: m×2C).  All C right-hand sides
# are formed with the per-element operation order of the former per-lane loop (s = ∂B; s -= ∂A[i,j] U[j,k], j ascending)
# and solved lane by lane (one getrs per lane: a single batched solve changes the last bits).
function _solve_mmat_ift!(U::Matrix{ForwardDiff.Dual{Tag,Float64,C}},
                          Av::Matrix{Float64}, Bv::Matrix{Float64}, Uv::Matrix{Float64}, Rhs::Matrix{Float64},
                          A::Matrix{ForwardDiff.Dual{Tag,Float64,C}},
                          B::Matrix{ForwardDiff.Dual{Tag,Float64,C}}) where {Tag,C}
    m = size(A, 1)
    @inbounds for j in 1:m, i in 1:m
        Av[i, j] = ForwardDiff.value(A[i, j])
    end
    @inbounds for k in 1:2, i in 1:m
        Bv[i, k] = ForwardDiff.value(B[i, k])
    end
    if !all(isfinite, Av)
        fill!(U, _nan_of(ForwardDiff.Dual{Tag,Float64,C}))
        return U
    end
    F = lu!(Av; check = false)
    if !issuccess(F)
        fill!(U, _nan_of(ForwardDiff.Dual{Tag,Float64,C}))
        return U
    end
    copyto!(Uv, Bv)
    ldiv!(F, Uv)
    @inbounds for k in 1:2, i in 1:m
        sacc = ForwardDiff.partials(B[i, k]).values
        for j in 1:m
            u = Uv[j, k]
            pa = ForwardDiff.partials(A[i, j]).values
            sacc = _sub_scaled(sacc, pa, u)
        end
        for c in 1:C
            Rhs[i, 2 * (c - 1) + k] = sacc[c]
        end
    end
    @inbounds for c in 1:C
        c1 = 2 * c - 1
        c2 = 2 * c
        nz_col = false
        for i in 1:m
            r1 = Rhs[i, c1]; r2 = Rhs[i, c2]
            if r1 != 0.0 || r2 != 0.0 || !isfinite(r1) || !isfinite(r2)
                nz_col = true
                break
            end
        end
        if nz_col
            ldiv!(F, view(Rhs, :, c1:c2))
        else
            for i in 1:m
                Rhs[i, c1] = 0.0
                Rhs[i, c2] = 0.0
            end
        end
    end
    @inbounds for k in 1:2, i in 1:m
        U[i, k] = ForwardDiff.Dual{Tag}(Uv[i, k], ntuple(c -> Rhs[i, 2 * (c - 1) + k], Val(C)))
    end
    return U
end

function _solve_mmat_ift(A::Matrix{S}, B::Matrix{S}) where {Tag,V<:ForwardDiff.Dual,C,S<:ForwardDiff.Dual{Tag,V,C}}
    ws = IFTWorkspace(S, size(A, 1), size(B, 2))
    res = ift_solve!(ws, A, B)
    res === nothing && return fill(_nan_of(S), size(B))
    return copy(res)
end

@inline function _exp_neg_safe(x)
    return pval(x) > 700.0 ? zero(x) : exp(-x)
end


# Temperature jet of the T-only blocks: a Dual of the same nesting depth as `S` with ONE partial per level, seeded
# `T1 = t + ε₁ + ε₂ + …`, so a block value carries f, f′, f″, … (depth 1: f, f′; depth 2: f, f′, f″).
@inline _jet_type(::Type{Float64}) = Float64
@inline _jet_type(::Type{ForwardDiff.Dual{Tag,V,C}}) where {Tag,V,C} = ForwardDiff.Dual{Nothing,_jet_type(V),1}
@inline _t_jet(::Type{Float64}, t::Float64) = t
@inline function _t_jet(::Type{ForwardDiff.Dual{Tag,V,C}}, t::Float64) where {Tag,V,C}
    J = _jet_type(V)
    return ForwardDiff.Dual{Nothing,J,1}(_t_jet(V, t), ForwardDiff.Partials{1,J}((one(J),)))
end

# Lift a T-jet value `x` (function of T1) to the call type `S` by the chain rule through the (possibly nested) Dual `Ts`:
# f(Ts) = Dual(f(value Ts), f′(value Ts) · partials Ts), recursively on the value type.
@inline _is_poszero_dual(v::ForwardDiff.Dual{Tag,Float64,W}) where {Tag,W} =
    ForwardDiff.value(v) === 0.0 && all(p -> p === 0.0, ForwardDiff.partials(v).values)
@inline _is_poszero_partials(v::ForwardDiff.Dual{Tag,Float64,W}) where {Tag,W} =
    all(p -> p === 0.0, ForwardDiff.partials(v).values)
@inline _is_vconst(x::ForwardDiff.Dual{Tag,V,C}) where {Tag,V<:ForwardDiff.Dual,C} =
    _is_poszero_partials(ForwardDiff.value(x)) && all(_is_poszero_partials, ForwardDiff.partials(x).values)
@inline _strip_v(::Type{ForwardDiff.Dual{Tag,Float64,C}}, x::ForwardDiff.Dual{Tag,V,C}) where {Tag,V<:ForwardDiff.Dual,C} =
    ForwardDiff.Dual{Tag,Float64,C}(
        ForwardDiff.value(ForwardDiff.value(x)),
        ForwardDiff.Partials{C,Float64}(ntuple(c -> ForwardDiff.value(@inbounds(ForwardDiff.partials(x)[c])), Val(C))),
    )
@inline _embed_v(::Type{ForwardDiff.Dual{Tag,V,C}}, x::ForwardDiff.Dual{Tag,Float64,C}) where {Tag,V<:ForwardDiff.Dual,C} =
    ForwardDiff.Dual{Tag,V,C}(
        convert(V, ForwardDiff.value(x)),
        ForwardDiff.Partials{C,V}(ntuple(c -> convert(V, @inbounds(ForwardDiff.partials(x)[c])), Val(C))),
    )

@inline _lift_t(::Type{S}, x::Float64, Ts::S) where {S} = convert(S, x)
@inline function _lift_t(::Type{S}, x::ForwardDiff.Dual{Tag1,Float64,1},
                         Ts::S) where {Tag,W,S<:ForwardDiff.Dual{Tag,Float64,W},Tag1}
    if _is_poszero_partials(Ts)
        p0 = ForwardDiff.partials(x)[1] * 0.0
        return S(ForwardDiff.value(x), ForwardDiff.Partials{W,Float64}(ntuple(_ -> p0, Val(W))))
    end
    return S(ForwardDiff.value(x), ForwardDiff.partials(x)[1] * ForwardDiff.partials(Ts))
end
@inline function _lift_t(::Type{S}, x::ForwardDiff.Dual{TagJ,X,1},
                         Ts::S) where {Tag,TagV,W,V<:ForwardDiff.Dual{TagV,Float64,W},C,S<:ForwardDiff.Dual{Tag,V,C},TagJ,X}
    tv = ForwardDiff.value(Ts)
    val_V = _lift_t(V, ForwardDiff.value(x), tv)
    der_V = _lift_t(V, ForwardDiff.partials(x)[1], tv)
    zV = zero(V)
    z_prod = der_V * zV
    ps = ForwardDiff.partials(Ts).values
    return S(val_V, ForwardDiff.Partials{C,V}(ntuple(Val(C)) do c
        pc = @inbounds ps[c]
        _is_poszero_dual(pc) ? z_prod : (der_V * pc)
    end))
end
@inline function _lift_t(::Type{S}, x::ForwardDiff.Dual{Tag,X,1}, Ts::S) where {S<:ForwardDiff.Dual,Tag,X}
    tv = ForwardDiff.value(Ts)
    V = typeof(tv)
    return S(_lift_t(V, ForwardDiff.value(x), tv), _lift_t(V, ForwardDiff.partials(x)[1], tv) * ForwardDiff.partials(Ts))
end

# Seaton (1959) asymptotic bound-free Gaunt factor for Rydberg tail shells n > nmax (AD-generic in ν)
@inline function _gaunt_bf_seaton(n_eff::Float64, Z_eff::Int, ν)
    u = H_PLANCK * ν / (Float64(Z_eff * Z_eff) * RY_ERG)
    u13 = cbrt(u)
    x = one(u) / (n_eff * n_eff * u)
    g = one(u) - 0.1728 * u13 * (2.0 * x - one(u)) - 0.0496 * (u13 * u13) * (x * x + (4.0 / 3.0) * x + (1.0 / 3.0))
    return pval(g) > 0.1 ? g : convert(typeof(g), 0.1)
end

# Scratch of the temperature-only (T1-typed) factors shared between rates: grows once, never shrinks.
struct _T1Scr{V}
    jx::Vector{V}      # Johnson excitation factor per unique (ni, nj, Z)
    ji::Vector{V}      # Johnson ionization factor per unique (n_eff, Z, In)
    ex::Vector{V}      # per bound-free node: exp(-(hν-E_a)/kT) e^{-(E_a-χ)/kT}
    fac::Vector{V}     # per bound-free node: Bp e^{-(E_a-E_lo)/kT}... / (1 - e^{-hν/kT})  (ng > 0 only)
    ok::Vector{Bool}   # per bound-free node: contributes (exponent below the underflow cut)
    _T1Scr{V}() where {V} = new{V}(V[], V[], V[], V[], Bool[])
end
function _ensure!(sc::_T1Scr, cr)
    length(sc.jx) < length(cr.jexc) && resize!(sc.jx, length(cr.jexc))
    length(sc.ji) < length(cr.jion) && resize!(sc.ji, length(cr.jion))
    if length(sc.ex) < cr.n_bf_nodes
        resize!(sc.ex, cr.n_bf_nodes); resize!(sc.fac, cr.n_bf_nodes); resize!(sc.ok, cr.n_bf_nodes)
    end
    return sc
end

# Per-task scratch for `solve_atom_qss` (internal temporaries; when `need_opac == false`, scratch vectors
# `n_lev_a`/`n_lev_b` and `empty_g` avoid heap allocations for internal-only scalar evaluations).
# Keyed on (number type, N, ng); a solve never yields, so a task-local buffer is never shared mid-call.
@inline _ift_ws_sub_type(::Type{ForwardDiff.Dual{Tag,Float64,C}}) where {Tag,C} =
    IFTWorkspace{ForwardDiff.Dual{Tag,Float64,C},Float64,_IFTBaseWS}
@inline _ift_ws_sub_type(::Type{ForwardDiff.Dual{Tag,V,C}}) where {Tag,V<:ForwardDiff.Dual,C} =
    IFTWorkspace{ForwardDiff.Dual{Tag,V,C},V,_ift_ws_sub_type(V)}
@inline _ift_ws_type(::Type{Float64}) = Nothing
@inline _ift_ws_type(::Type{ForwardDiff.Dual{Tag,Float64,C}}) where {Tag,C} = Nothing
@inline _ift_ws_type(::Type{S}) where {Tag,V<:ForwardDiff.Dual,C,S<:ForwardDiff.Dual{Tag,V,C}} = _ift_ws_sub_type(S)

const _Jet1 = ForwardDiff.Dual{Nothing,Float64,1}
const _Jet2 = ForwardDiff.Dual{Nothing,_Jet1,1}

mutable struct _TBlock{V}
    last_uid::Int
    last_t1::V
    use_tab::Bool
    tab_idx::Int
    h00::V; h10::V; h20::V; h01::V; h11::V; h21::V
    coll_done::Bool
    ion_done::Bool
    qd::Vector{V}; qu::Vector{V}     # per collision (kinds 1, 2, 4): q_dn1, q_up1
    qi::Vector{V}; qiu::Vector{V}    # per level: ionization q_ne1 and q_ne1 e^{-χ/kT}
    pan::Vector{V}                   # 6 per bound-free panel: r_p1, a_sp1, a_st1, ie_a1, ie_sp1, ie_st1
    tl::Vector{V}                    # 6 per (tail shell, group): acc_sp1, acc_st1, acc_ph1, ece_sp1, ece_st1, ece_ph1
    tv::Vector{Bool}                 # (tail shell, group) contributes
    function _TBlock{V}() where {V}
        z = zero(V)
        new{V}(0, z, false, 1, z, z, z, z, z, z, false, false, V[], V[], V[], V[], V[], V[], Bool[])
    end
end

function _ensure_tblock!(blk::_TBlock{V}, cr::CRAtom) where {V}
    nc = length(cr.colls)
    length(blk.qd) < nc && (resize!(blk.qd, nc); resize!(blk.qu, nc))
    length(blk.qi) < cr.N && (resize!(blk.qi, cr.N); resize!(blk.qiu, cr.N))
    npan = 0
    @inbounds for i in 1:cr.N
        npan += length(cr.bf_panels[i])
    end
    length(blk.pan) < 6 * npan && resize!(blk.pan, 6 * npan)
    ngt = length(cr.tail_edges_erg) + 1
    ntl = length(cr.rec_tail) * ngt
    if length(blk.tv) < ntl
        resize!(blk.tl, 6 * ntl)
        resize!(blk.tv, ntl)
    end
    return blk
end

mutable struct _AtomWS{S,IWS}
    P::Matrix{S}; Φ::Vector{S}
    I_abs::Matrix{S}; I_st::Matrix{S}; I_sp::Matrix{S}
    A::Matrix{S}; B::Matrix{S}; U_out::Matrix{S}
    tg1::Vector{S}; tg2::Vector{S}; tg3::Vector{S}; tg4::Vector{S}; tg5::Vector{S}
    s64::_T1Scr{Float64}
    sd1::_T1Scr{_Jet1}
    sd2::_T1Scr{_Jet2}
    sx::Dict{DataType,Any}          # scratch of deeper jet types (>2nd order Duals)
    b64::NTuple{3,_TBlock{Float64}}
    bd1::NTuple{3,_TBlock{_Jet1}}
    bd2::NTuple{3,_TBlock{_Jet2}}
    bx::Dict{DataType,Any}
    bl::Vector{S}                   # per-line escape factor (shared by the rate and the cooling pass)
    Av::Matrix{Float64}; Bv::Matrix{Float64}; Uv::Matrix{Float64}; Rhs::Matrix{Float64}   # 1st-order IFT solve scratch
    ift_ws::IWS                     # arbitrary-depth nested IFTWorkspace (concretely typed, zero dynamic dispatch)
    n_lev_a::Vector{S}; n_lev_b::Vector{S}
    empty_g::Vector{S}; r_sc::Vector{S}; inv_norm::Vector{S}
    out_Lbb::Vector{S}; out_abf::Vector{S}; out_esp::Vector{S}; out_sh::Vector{S}
    ef_buf::Vector{Float64}
    function _AtomWS{S}(N::Int, ng::Int) where {S}
        m = N - 1
        C = S <: ForwardDiff.Dual ? ForwardDiff.npartials(S) : 1
        nested_ws = (S <: ForwardDiff.Dual && ForwardDiff.valtype(S) <: ForwardDiff.Dual) ?
                    IFTWorkspace(S, m, 2) : nothing
        IWS = typeof(nested_ws)
        new{S,IWS}(Matrix{S}(undef, N + 1, N + 1), Vector{S}(undef, N),
                   Matrix{S}(undef, N, ng), Matrix{S}(undef, N, ng), Matrix{S}(undef, N, ng),
                   Matrix{S}(undef, m, m), Matrix{S}(undef, m, 2), Matrix{S}(undef, m, 2),
                   Vector{S}(undef, ng), Vector{S}(undef, ng), Vector{S}(undef, ng), Vector{S}(undef, ng), Vector{S}(undef, ng),
                   _T1Scr{Float64}(), _T1Scr{_Jet1}(), _T1Scr{_Jet2}(), Dict{DataType,Any}(),
                   (_TBlock{Float64}(), _TBlock{Float64}(), _TBlock{Float64}()),
                   (_TBlock{_Jet1}(), _TBlock{_Jet1}(), _TBlock{_Jet1}()),
                   (_TBlock{_Jet2}(), _TBlock{_Jet2}(), _TBlock{_Jet2}()),
                   Dict{DataType,Any}(),
                   S[], Matrix{Float64}(undef, m, m), Matrix{Float64}(undef, m, 2), Matrix{Float64}(undef, m, 2),
                   Matrix{Float64}(undef, m, 2 * C), nested_ws,
                   Vector{S}(undef, N), Vector{S}(undef, N),
                   Vector{S}(undef, 0), Vector{S}(undef, ng), Vector{S}(undef, ng),
                   Vector{S}(undef, ng), Vector{S}(undef, ng), Vector{S}(undef, ng), Vector{S}(undef, 49),
                   Vector{Float64}(undef, ng))
    end
end

@inline _solve_mmat_ift_ws(ws::_AtomWS{Float64,Nothing}, A::Matrix{Float64}, B::Matrix{Float64}) =
    _solve_mmat_ift_f64!(ws.U_out, A, B)

@inline function _solve_mmat_ift_ws(ws::_AtomWS{S,IWS}, A::Matrix{S},
                                    B::Matrix{S}) where {Tag,V<:ForwardDiff.Dual,C,S<:ForwardDiff.Dual{Tag,V,C},IWS}
    res = ift_solve!(ws.ift_ws, A, B)
    if res === nothing
        fill!(ws.U_out, _nan_of(S))
        return ws.U_out
    end
    return res::Matrix{S}
end

@inline _solve_mmat_ift_ws(ws::_AtomWS{ForwardDiff.Dual{Tag,Float64,C},Nothing}, A::Matrix{ForwardDiff.Dual{Tag,Float64,C}},
                           B::Matrix{ForwardDiff.Dual{Tag,Float64,C}}) where {Tag,C} =
    _solve_mmat_ift!(ws.U_out, ws.Av, ws.Bv, ws.Uv, ws.Rhs, A, B)

@inline _scr(ws::_AtomWS, ::Float64) = ws.s64
@inline _scr(ws::_AtomWS, ::_Jet1) = ws.sd1
@inline _scr(ws::_AtomWS, ::_Jet2) = ws.sd2
# deeper (>2nd order) jets: scratch per jet type, created on first use
@inline _scr(ws::_AtomWS, ::V) where {V<:ForwardDiff.Dual} =
    get!(() -> _T1Scr{V}(), ws.sx, V)::_T1Scr{V}

@inline _ws_tblk(ws::_AtomWS, zslot::Int, ::Float64) = @inbounds ws.b64[zslot]
@inline _ws_tblk(ws::_AtomWS, zslot::Int, ::_Jet1)   = @inbounds ws.bd1[zslot]
@inline _ws_tblk(ws::_AtomWS, zslot::Int, ::_Jet2)   = @inbounds ws.bd2[zslot]
@inline function _ws_tblk(ws::_AtomWS, zslot::Int, ::V) where {V<:ForwardDiff.Dual}
    tup = get!(() -> (_TBlock{V}(), _TBlock{V}(), _TBlock{V}()), ws.bx, V)::NTuple{3,_TBlock{V}}
    return @inbounds tup[zslot]
end

const _SLOT_ATOM_WS = [Dict{Tuple{DataType,Int,Int},Any}() for _ in 1:TITAN_MAX_SLOTS]
const _SLOT_TRIP_RAD_WS = [Dict{Tuple{DataType,Int},Any}() for _ in 1:TITAN_MAX_SLOTS]

function _triplet_rad_ws(::Type{S}, ng::Int) where {S}
    s = titan_slot()
    d = s > 0 ? (@inbounds _SLOT_TRIP_RAD_WS[s]) :
        get!(() -> Dict{Tuple{DataType,Int},Any}(), task_local_storage(), :titan_trip_rad_ws)::Dict{Tuple{DataType,Int},Any}
    key = (S, ng)
    p = get(d, key, nothing)
    if p === nothing
        p = (Vector{S}(undef, ng), Vector{S}(undef, ng))
        d[key] = p
    end
    return p::Tuple{Vector{S},Vector{S}}
end

function _atom_ws(::Type{S}, N::Int, ng::Int, ::Int = 0) where {S}
    s = titan_slot()
    d = if s > 0
        @inbounds _SLOT_ATOM_WS[s]
    else
        tls = task_local_storage()
        get!(() -> Dict{Tuple{DataType,Int,Int},Any}(), tls, :titan_modelatom_ws)::Dict{Tuple{DataType,Int,Int},Any}
    end
    key = (S, N, ng)
    ws = get(d, key, nothing)
    if ws === nothing
        ws = _AtomWS{S}(N, ng)
        d[key] = ws
    end
    return ws::_AtomWS{S,_ift_ws_type(S)}
end

# ------------------------------------------------------------------------------
# Quintic-Hermite `ln(T)` spline table (`T ∈ [30 K, 10⁸ K]`, `192` intervals) + thread-local `_TBlock`.
# Pre-exponential downward/spontaneous/stimulated integrals are `C²`-interpolated in `u = ln(T)` while
# reverse/upward/photoionization counterparts are reconstructed via exact Milne/Boltzmann identities,
# preserving `< 10⁻¹⁴` LTE detailed balance and eliminating the 66 MiB `_SHARDED_TCACHE` + heap `_TBlock`s.
# ------------------------------------------------------------------------------
const _TTAB_TMIN   = 30.0
const _TTAB_TMAX   = 1.0e8
const _TTAB_NINT   = 512
const _TTAB_UMIN   = log(_TTAB_TMIN)
const _TTAB_UMAX   = log(_TTAB_TMAX)
const _TTAB_DU     = (_TTAB_UMAX - _TTAB_UMIN) / _TTAB_NINT
const _TTAB_DU2    = _TTAB_DU * _TTAB_DU
const _TTAB_INV_DU = 1.0 / _TTAB_DU
const _TTAB_TKNOT  = Float64[exp(_TTAB_UMIN + (k - 1) * _TTAB_DU) for k in 1:(_TTAB_NINT + 1)]
const _TTAB_INVT   = Float64[1.0 / T for T in _TTAB_TKNOT]

@inline function _store_jet2_knot!(knots::Matrix{Float64}, r::Int, k_knot::Int, v::_Jet2)
    v0 = ForwardDiff.value(v)
    v1 = ForwardDiff.partials(v)[1]
    base = 3 * (r - 1)
    @inbounds begin
        knots[base + 1, k_knot] = ForwardDiff.value(v0)
        knots[base + 2, k_knot] = ForwardDiff.value(v1) * _TTAB_DU
        knots[base + 3, k_knot] = ForwardDiff.partials(v1)[1] * _TTAB_DU2
    end
    return nothing
end

@inline function _eval_qh_row(knots::Matrix{Float64}, idx::Int, r::Int,
                              ::V, h10::V, h20::V, h01::V, h11::V, h21::V) where {V}
    b = 3 * (r - 1)
    @inbounds begin
        y0 = knots[b + 1, idx]
        return y0 + (h01 * (knots[b + 1, idx + 1] - y0) +
                     h10 * knots[b + 2, idx] + h11 * knots[b + 2, idx + 1] +
                     h20 * knots[b + 3, idx] + h21 * knots[b + 3, idx + 1])
    end
end

function _build_trate_table(cr::CRAtom)
    N  = cr.N
    ng = cr.ng
    pstride = ng > 0 ? 4 : 2

    coll_rows = zeros(Int, length(cr.colls))
    r_cur = 0
    for (k, cl) in enumerate(cr.colls)
        if cl.kind != UInt8(3)
            r_cur += 1
            coll_rows[k] = r_cur
        end
    end
    ion_row0 = r_cur
    r_cur += N
    pan_row0 = r_cur

    pan_E_lo = Float64[]; pan_chi = Float64[]; pan_E_a = Float64[]
    for i in 1:N, pan in cr.bf_panels[i]
        E_lo = pan.E_lo_erg
        χ_i  = cr.χ[i]
        push!(pan_E_lo, E_lo)
        push!(pan_chi,  χ_i)
        push!(pan_E_a,  max(E_lo, χ_i))
    end
    n_pan = length(pan_E_lo)
    r_cur += pstride * n_pan
    tail_row0 = r_cur

    tl_ti = Int[]; tl_E_lo = Float64[]; tl_chi = Float64[]; tl_E_a = Float64[]; tl_E_min = Float64[]
    if !isempty(cr.rec_tail)
        edges_t = cr.tail_edges_erg
        ngt = length(edges_t) + 1
        for (ish, sh) in enumerate(cr.rec_tail), g in 1:ngt
            E_hi = g < ngt ? edges_t[g] : Inf
            E_hi <= sh.χ && continue
            E_lo = g > 1 ? edges_t[g - 1] : 0.0
            push!(tl_ti,    (ish - 1) * ngt + g)
            push!(tl_E_lo,  E_lo)
            push!(tl_chi,   sh.χ)
            push!(tl_E_a,   max(E_lo, sh.χ))
            push!(tl_E_min, min(E_lo, sh.χ))
        end
    end
    n_tl_act = length(tl_ti)
    n_rows   = tail_row0 + pstride * n_tl_act
    knots    = Matrix{Float64}(undef, 3 * n_rows, _TTAB_NINT + 1)

    jx_buf = Vector{_Jet2}(undef, length(cr.jexc))
    ji_buf = Vector{_Jet2}(undef, length(cr.jion))
    d1_one = _Jet1(1.0, ForwardDiff.Partials((0.0,)))

    for k_knot in 1:(_TTAB_NINT + 1)
        u_k   = _TTAB_UMIN + (k_knot - 1) * _TTAB_DU
        u_jet = _Jet2(_Jet1(u_k, ForwardDiff.Partials((1.0,))), ForwardDiff.Partials((d1_one,)))
        T1      = exp(u_jet)
        inv_kT1 = one(_Jet2) / (K_BOLTZ * T1)
        inv_sT1 = one(_Jet2) / sqrt(T1)

        # 1. Collisions
        @inbounds for j in eachindex(cr.jexc)
            jx_buf[j] = _johnson_exc_eval(cr.jexc[j], T1)
        end
        @inbounds for (k, cl) in enumerate(cr.colls)
            rk = coll_rows[k]
            rk == 0 && continue
            q_dn1 = if cl.kind == UInt8(1)
                Υ1 = zero(_Jet2)
                for scp in cl.scups
                    Υ1 += chianti_ups(scp, T1)
                end
                8.629e-6 * Υ1 * cl.scale * inv_sT1
            elseif cl.kind == UInt8(2)
                jx_buf[cl.jidx] * cl.scale
            else
                y1 = cl.ΔE * inv_kT1
                ((1.2521e-4 * inv_sT1) * (CHI_H_ERG / cl.ΔE) * cl.scale * 0.2 * expE1(y1)) / cl.g_ratio
            end
            _store_jet2_knot!(knots, rk, k_knot, q_dn1)
        end

        # 2. Ionizations
        @inbounds for j in eachindex(cr.jion)
            ji_buf[j] = _johnson_ion_eval(cr.jion[j], T1)
        end
        @inbounds for i in 1:N
            io = cr.ions[i]
            q_ne1 = io.kind == UInt8(1) ?
                voronov_pref(T1, io.χ, io.Z == 0 ? VORONOV97_HE1 : voronov_hydrogenic_par(io.Z)) :
                ji_buf[io.jidx]
            _store_jet2_knot!(knots, ion_row0 + i, k_knot, q_ne1)
        end

        # 3. Bound-free panels
        p_idx = 0
        @inbounds for i in 1:N, pan in cr.bf_panels[i]
            p_idx += 1
            E_a  = pan_E_a[p_idx]
            S_sp = zero(_Jet2); SE_sp = zero(_Jet2)
            S_st = zero(_Jet2); SE_st = zero(_Jet2)
            hνv = pan.hν; w4v = pan.w4πσ; w4hv = pan.w4πσ_hν; Bpv = pan.Bpref
            for q in eachindex(hνv)
                hν = hνv[q]
                du = (hν - E_a) * inv_kT1
                pval(du) > 700.0 && continue
                e_u = exp(-du)
                be  = Bpv[q] * e_u
                w4  = w4v[q]; w4h = w4hv[q]
                S_sp  += w4h * be
                SE_sp += w4  * be
                if ng > 0
                    x  = hν * inv_kT1
                    om = pval(x) > 700.0 ? one(_Jet2) : -expm1(-x)
                    bst = (be * e_u) / om
                    S_st  += w4h * bst
                    SE_st += w4  * bst
                end
            end
            rp = pan_row0 + pstride * (p_idx - 1)
            _store_jet2_knot!(knots, rp + 1, k_knot, S_sp)
            _store_jet2_knot!(knots, rp + 2, k_knot, SE_sp)
            if ng > 0
                _store_jet2_knot!(knots, rp + 3, k_knot, S_st)
                _store_jet2_knot!(knots, rp + 4, k_knot, SE_st)
            end
        end

        # 4. Rydberg tail pieces
        if !isempty(cr.rec_tail)
            edges_t = cr.tail_edges_erg
            ngt = length(edges_t) + 1
            m_idx = 0
            @inbounds for (ish, sh) in enumerate(cr.rec_tail)
                beta1 = sh.χ * inv_kT1
                sc1   = one(_Jet2) / (one(_Jet2) + beta1)
                for g in 1:ngt
                    E_hi = g < ngt ? edges_t[g] : Inf
                    E_hi <= sh.χ && continue
                    m_idx += 1
                    E_lo = tl_E_lo[m_idx]
                    w_lo = max(E_lo / sh.χ - 1.0, 0.0)
                    ξ_b  = isfinite(E_hi) ? (E_hi / sh.χ - 1.0 - w_lo) / ((E_hi / sh.χ - 1.0 - w_lo) + sc1) : one(_Jet2)
                    T_sp = zero(_Jet2); TE_sp = zero(_Jet2)
                    T_st = zero(_Jet2); TE_st = zero(_Jet2)
                    for q in 1:8
                        xi   = ξ_b * _GL8_X[q]; wi = ξ_b * _GL8_W[q]
                        om   = 1.0 - xi
                        dw   = sc1 * (xi / om)
                        opw1 = one(_Jet2) + (w_lo + dw)
                        gbf  = _gaunt_bf_seaton(sh.n_eff, sh.Z_eff, sh.ν_th * opw1)
                        jac1 = sc1 / (om * (om * (1.0 + w_lo) + sc1 * xi))
                        t_core = wi * gbf * jac1
                        hν1    = sh.χ * opw1
                        e_dw   = _exp_neg_safe(beta1 * dw)
                        t_sp_s = t_core * e_dw
                        T_sp  += t_sp_s
                        TE_sp += t_sp_s * hν1
                        if ng > 0
                            u1 = beta1 * opw1
                            inv_om_u = one(_Jet2) / (pval(u1) > 700.0 ? one(_Jet2) : -expm1(-u1))
                            t_st_s = (t_sp_s * e_dw) * inv_om_u
                            T_st  += t_st_s
                            TE_st += t_st_s * hν1
                        end
                    end
                    rt = tail_row0 + pstride * (m_idx - 1)
                    _store_jet2_knot!(knots, rt + 1, k_knot, T_sp)
                    _store_jet2_knot!(knots, rt + 2, k_knot, TE_sp)
                    if ng > 0
                        _store_jet2_knot!(knots, rt + 3, k_knot, T_st)
                        _store_jet2_knot!(knots, rt + 4, k_knot, TE_st)
                    end
                end
            end
        end
    end

    return _TRateTable(coll_rows, ion_row0, pan_row0, n_pan, pan_E_lo, pan_chi, pan_E_a,
                       tail_row0, n_tl_act, tl_ti, tl_E_lo, tl_chi, tl_E_a, tl_E_min, n_rows, knots)
end

@inline function _get_trate_table(cr::CRAtom)
    t = cr.ttab[]
    t !== nothing && return t
    lock(cr.ttab_lck)
    try
        t2 = cr.ttab[]
        t2 !== nothing && return t2
        built = _build_trate_table(cr)
        cr.ttab[] = built
        return built
    finally
        unlock(cr.ttab_lck)
    end
end

struct _TCacheShard
    lck::Threads.SpinLock
    d64::Dict{Tuple{Int,UInt64},_TBlock{Float64}}
    d1::Dict{Tuple{Int,UInt64},_TBlock{_Jet1}}
    d2::Dict{Tuple{Int,UInt64},_TBlock{_Jet2}}
    dx::Dict{DataType,Any}
end
const _SHARDED_TCACHE = _TCacheShard[]

function clear_tcache!()
    for cr_tup in (DEFAULT_CR_MG6, DEFAULT_CR_GREY, DEFAULT_CR_ZERO)
        for cr in cr_tup
            Base.@lock cr.ttab_lck (cr.ttab[] = nothing)
        end
    end
    for d in _SLOT_ATOM_WS
        for ws in values(d)
            for b in ws.b64; b.last_uid = 0; end
            for b in ws.bd1; b.last_uid = 0; end
            for b in ws.bd2; b.last_uid = 0; end
            empty!(ws.bx)
        end
    end
    return nothing
end

function _eval_ttab_pan_tail!(blk::_TBlock{V}, tab::_TRateTable, cr::CRAtom, T1::V) where {V}
    ng      = cr.ng
    pstride = ng > 0 ? 4 : 2
    inv_kT1 = one(V) / (K_BOLTZ * T1)

    idx = clamp(floor(Int, (log(Float64(pval(T1))) - _TTAB_UMIN) * _TTAB_INV_DU) + 1, 1, _TTAB_NINT)
    t   = log1p((T1 - @inbounds(_TTAB_TKNOT[idx])) * @inbounds(_TTAB_INVT[idx])) * _TTAB_INV_DU
    t2  = t * t
    t3  = t2 * t
    t4  = t2 * t2
    t5  = t3 * t2
    h01 = 10.0 * t3 - 15.0 * t4 + 6.0 * t5
    h00 = one(V) - h01
    h10 = t - 6.0 * t3 + 8.0 * t4 - 3.0 * t5
    h11 = -4.0 * t3 + 7.0 * t4 - 3.0 * t5
    h20 = 0.5 * t2 - 1.5 * t3 + 1.5 * t4 - 0.5 * t5
    h21 = 0.5 * (t3 - 2.0 * t4 + t5)

    blk.tab_idx = idx
    blk.h00 = h00; blk.h10 = h10; blk.h20 = h20
    blk.h01 = h01; blk.h11 = h11; blk.h21 = h21

    knots = tab.knots
    zV    = zero(V)

    @inbounds for p in 1:tab.n_pan
        rp    = tab.pan_row0 + pstride * (p - 1)
        E_lo  = tab.pan_E_lo[p]
        χ_i   = tab.pan_chi[p]
        E_a   = tab.pan_E_a[p]
        S_sp  = _eval_qh_row(knots, idx, rp + 1, h00, h10, h20, h01, h11, h21)
        SE_sp = _eval_qh_row(knots, idx, rp + 2, h00, h10, h20, h01, h11, h21)
        e_χ   = E_a == χ_i ? one(V) : _exp_neg_safe((E_a - χ_i) * inv_kT1)
        b     = 6 * (p - 1)
        blk.pan[b + 2] = e_χ * S_sp
        blk.pan[b + 5] = e_χ * SE_sp
        if ng > 0
            S_st   = _eval_qh_row(knots, idx, rp + 3, h00, h10, h20, h01, h11, h21)
            SE_st  = _eval_qh_row(knots, idx, rp + 4, h00, h10, h20, h01, h11, h21)
            e_lo   = E_a == E_lo ? one(V) : _exp_neg_safe((E_a - E_lo) * inv_kT1)
            e_a    = _exp_neg_safe(E_a * inv_kT1)
            e_both = e_lo * e_χ
            blk.pan[b + 1] = e_lo * (S_sp  + e_a * S_st)
            blk.pan[b + 3] = e_both * S_st
            blk.pan[b + 4] = e_lo * (SE_sp + e_a * SE_st)
            blk.pan[b + 6] = e_both * SE_st
        else
            blk.pan[b + 1] = zV; blk.pan[b + 3] = zV
            blk.pan[b + 4] = zV; blk.pan[b + 6] = zV
        end
    end

    if !isempty(cr.rec_tail)
        fill!(blk.tv, false)
        @inbounds for m in 1:tab.n_tl_act
            ti   = tab.tl_ti[m]
            E_lo = tab.tl_E_lo[m]
            sh_χ = tab.tl_chi[m]
            E_a  = tab.tl_E_a[m]
            d_χ  = (E_a - sh_χ) * inv_kT1
            (ng == 0 && pval(d_χ) > 700.0) && continue
            rt    = tab.tail_row0 + pstride * (m - 1)
            T_sp  = _eval_qh_row(knots, idx, rt + 1, h00, h10, h20, h01, h11, h21)
            TE_sp = _eval_qh_row(knots, idx, rt + 2, h00, h10, h20, h01, h11, h21)
            e_χ   = E_a == sh_χ ? one(V) : _exp_neg_safe(d_χ)
            b     = 6 * (ti - 1)
            blk.tl[b + 1] = e_χ * T_sp
            blk.tl[b + 4] = e_χ * TE_sp
            if ng > 0
                T_st   = _eval_qh_row(knots, idx, rt + 3, h00, h10, h20, h01, h11, h21)
                TE_st  = _eval_qh_row(knots, idx, rt + 4, h00, h10, h20, h01, h11, h21)
                e_lo   = E_a == E_lo ? one(V) : _exp_neg_safe((E_a - E_lo) * inv_kT1)
                E_min  = tab.tl_E_min[m]
                e_min  = E_min == 0.0 ? one(V) : exp(E_min * inv_kT1)
                e_both = e_lo * e_χ
                acc_st = e_both * T_st
                ece_st = e_both * TE_st
                blk.tl[b + 2] = acc_st
                blk.tl[b + 3] = e_min * T_sp + acc_st
                blk.tl[b + 5] = ece_st
                blk.tl[b + 6] = e_min * TE_sp + ece_st
            else
                blk.tl[b + 2] = zV; blk.tl[b + 3] = zV
                blk.tl[b + 5] = zV; blk.tl[b + 6] = zV
            end
            blk.tv[ti] = true
        end
    end
    return blk
end

function _t_block(ws::_AtomWS, cr::CRAtom, T1::V) where {V}
    zslot = clamp(cr.Z + 1, 1, 3)
    blk   = _ws_tblk(ws, zslot, T1)
    if blk.last_uid == cr.uid && blk.last_t1 === T1
        return blk
    end
    _ensure_tblock!(blk, cr)
    blk.last_uid  = cr.uid
    blk.last_t1   = T1
    blk.coll_done = false
    blk.ion_done  = false
    Tv = Float64(pval(T1))
    if isfinite(Tv) && _TTAB_TMIN <= Tv < _TTAB_TMAX
        blk.use_tab = true
        _eval_ttab_pan_tail!(blk, _get_trate_table(cr), cr, T1)
    else
        blk.use_tab = false
        _tb_pan_tail!(blk, ws, cr, T1)
    end
    return blk
end

# collision coefficients (T-only part of every kind but Pengelly-Seaton)
function _tb_coll!(blk::_TBlock{V}, ws::_AtomWS, cr::CRAtom, T1::V) where {V}
    blk.coll_done && return blk
    inv_kT1 = one(T1) / (K_BOLTZ * T1)
    if blk.use_tab
        tab   = (cr.ttab[]::_TRateTable)
        knots = tab.knots
        crows = tab.coll_rows
        idx   = blk.tab_idx
        h00, h10, h20, h01, h11, h21 = blk.h00, blk.h10, blk.h20, blk.h01, blk.h11, blk.h21
        @inbounds for (k, cl) in enumerate(cr.colls)
            rk = crows[k]
            rk == 0 && continue
            qd = _eval_qh_row(knots, idx, rk, h00, h10, h20, h01, h11, h21)
            blk.qd[k] = qd
            blk.qu[k] = qd * cl.g_ratio * _exp_neg_safe(cl.ΔE * inv_kT1)
        end
        blk.coll_done = true
        return blk
    end
    inv_sT1 = one(T1) / sqrt(T1)
    scr = _ensure!(_scr(ws, T1), cr)
    @inbounds for k in eachindex(cr.jexc)
        scr.jx[k] = _johnson_exc_eval(cr.jexc[k], T1)
    end
    @inbounds for (k, cl) in enumerate(cr.colls)
        if cl.kind == UInt8(1)
            Υ1 = zero(T1)
            for scp in cl.scups
                Υ1 += chianti_ups(scp, T1)
            end
            q_dn1 = 8.629e-6 * Υ1 * cl.scale * inv_sT1
            blk.qd[k] = q_dn1
            blk.qu[k] = q_dn1 * cl.g_ratio * _exp_neg_safe(cl.ΔE * inv_kT1)
        elseif cl.kind == UInt8(2)
            q_ne1 = scr.jx[cl.jidx]
            q_dn1 = q_ne1 * cl.scale
            blk.qd[k] = q_dn1
            blk.qu[k] = q_dn1 * cl.g_ratio * _exp_neg_safe(cl.ΔE * inv_kT1)
        elseif cl.kind == UInt8(4)
            y1    = cl.ΔE * inv_kT1
            q_ne1 = (1.2521e-4 * inv_sT1) * (CHI_H_ERG / cl.ΔE) * cl.scale * 0.2 * expE1(y1)
            blk.qd[k] = q_ne1 / cl.g_ratio
            blk.qu[k] = q_ne1 * _exp_neg_safe(y1)
        end
    end
    blk.coll_done = true
    return blk
end

# collisional ionization coefficients
function _tb_ion!(blk::_TBlock{V}, ws::_AtomWS, cr::CRAtom, T1::V) where {V}
    blk.ion_done && return blk
    inv_kT1 = one(T1) / (K_BOLTZ * T1)
    if blk.use_tab
        tab   = (cr.ttab[]::_TRateTable)
        knots = tab.knots
        r0    = tab.ion_row0
        idx   = blk.tab_idx
        h00, h10, h20, h01, h11, h21 = blk.h00, blk.h10, blk.h20, blk.h01, blk.h11, blk.h21
        @inbounds for i in 1:cr.N
            qi = _eval_qh_row(knots, idx, r0 + i, h00, h10, h20, h01, h11, h21)
            blk.qi[i]  = qi
            blk.qiu[i] = qi * _exp_neg_safe(cr.χ[i] * inv_kT1)
        end
        blk.ion_done = true
        return blk
    end
    scr = _ensure!(_scr(ws, T1), cr)
    @inbounds for k in eachindex(cr.jion)
        scr.ji[k] = _johnson_ion_eval(cr.jion[k], T1)
    end
    @inbounds for i in 1:cr.N
        io = cr.ions[i]
        q_ne1 = if io.kind == UInt8(1)
            voronov_pref(T1, io.χ, io.Z == 0 ? VORONOV97_HE1 : voronov_hydrogenic_par(io.Z))
        else
            scr.ji[io.jidx]
        end
        blk.qi[i]  = q_ne1
        blk.qiu[i] = q_ne1 * _exp_neg_safe(cr.χ[i] * inv_kT1)
    end
    blk.ion_done = true
    return blk
end

# bound-free panel sums and tail quadrature sums
function _tb_pan_tail!(blk::_TBlock{V}, ws::_AtomWS, cr::CRAtom, T1::V) where {V}
    N = cr.N
    ng = cr.ng
    kT1     = K_BOLTZ * T1
    inv_kT1 = one(T1) / kT1
    sc = _ensure!(_scr(ws, T1), cr)

    # node factors, once per unique node set (levels of one shell share their nodes)
    @inbounds for set in cr.bf_sets
        Elo = set.E_lo_erg
        E_anchor = max(Elo, set.χ)
        sh_lo = _exp_neg_safe((E_anchor - Elo) * inv_kT1)
        sh_χ  = _exp_neg_safe((E_anchor - set.χ) * inv_kT1)
        sh_0  = _exp_neg_safe(E_anchor * inv_kT1)
        hνv = set.hν; Bpv = set.Bpref; off = set.off
        for q in eachindex(hνv)
            hν = hνv[q]
            du = (hν - E_anchor) * inv_kT1
            if pval(du) > 700.0
                sc.ok[off + q] = false
                continue
            end
            e_u   = exp(-du)
            ex_lo = e_u * sh_lo
            ex_χ  = e_u * sh_χ
            ex_0  = e_u * sh_0
            sc.ok[off + q] = true
            sc.ex[off + q] = ex_χ
            if ng > 0
                x = hν * inv_kT1
                om = pval(x) > 35.0 ? one(T1) : (pval(x) < 1e-2 ? -expm1(-x) : (one(T1) - ex_0))
                sc.fac[off + q] = Bpv[q] * ex_lo / om
            end
        end
    end

    pidx = 0
    @inbounds for i in 1:N
        for pan in cr.bf_panels[i]
            off = cr.bf_sets[pan.set].off
            hνv = pan.hν; w4v = pan.w4πσ; w4hv = pan.w4πσ_hν; Bpv = pan.Bpref
            r_p1 = zero(T1); a_sp1 = zero(T1); a_st1 = zero(T1)
            ie_a1 = zero(T1); ie_sp1 = zero(T1); ie_st1 = zero(T1)
            for q in eachindex(hνv)
                sc.ok[off + q] || continue
                ex_χ = sc.ex[off + q]
                Bp    = Bpv[q]
                w4  = w4v[q]
                w4h = w4hv[q]
                a_sp1  += w4h * Bp * ex_χ
                ie_sp1 += w4  * Bp * ex_χ
                if ng > 0
                    fac_abs = sc.fac[off + q]
                    r_p1   += w4h * fac_abs
                    a_st1  += w4h * fac_abs * ex_χ
                    ie_a1  += w4  * fac_abs
                    ie_st1 += w4  * fac_abs * ex_χ
                end
            end
            b = 6 * pidx
            blk.pan[b + 1] = r_p1;  blk.pan[b + 2] = a_sp1; blk.pan[b + 3] = a_st1
            blk.pan[b + 4] = ie_a1; blk.pan[b + 5] = ie_sp1; blk.pan[b + 6] = ie_st1
            pidx += 1
        end
    end

    if !isempty(cr.rec_tail)
        edges_t = cr.tail_edges_erg
        ngt = length(edges_t) + 1
        fill!(blk.tv, false)
        @inbounds for (ish, sh) in enumerate(cr.rec_tail)
            beta1 = sh.χ * inv_kT1
            sc1   = one(T1) / (one(T1) + beta1)
            for g in 1:ngt
                E_hi = g < ngt ? edges_t[g] : Inf
                E_hi <= sh.χ && continue
                E_lo = g > 1 ? edges_t[g - 1] : 0.0
                w_lo = max(E_lo / sh.χ - 1.0, 0.0)
                # spontaneous recombination ~ exp(-β w) is negligible beyond here (photoionization is not)
                ng == 0 && pval(beta1 * w_lo) > 700.0 && break
                ξ_b = isfinite(E_hi) ? (E_hi / sh.χ - 1.0 - w_lo) / ((E_hi / sh.χ - 1.0 - w_lo) + sc1) : one(T1)
                eE = E_lo * inv_kT1
                acc_sp1 = zero(T1); acc_st1 = zero(T1); acc_ph1 = zero(T1)
                ece_sp1 = zero(T1); ece_st1 = zero(T1); ece_ph1 = zero(T1)
                for q in 1:8
                    xi = ξ_b * _GL8_X[q]; wi = ξ_b * _GL8_W[q]
                    om = 1.0 - xi
                    w1 = w_lo + sc1 * (xi / om)
                    arg1 = beta1 * w1
                    opw1 = one(T1) + w1
                    gbf  = _gaunt_bf_seaton(sh.n_eff, sh.Z_eff, sh.ν_th * opw1)
                    jac1 = sc1 / (om * (om * (1.0 + w_lo) + sc1 * xi))
                    t_core = wi * gbf * jac1
                    hν1 = sh.χ * opw1
                    t_sp1 = t_core * _exp_neg_safe(arg1)
                    acc_sp1 += t_sp1
                    ece_sp1 += t_sp1 * hν1
                    if ng > 0
                        u1 = beta1 * opw1
                        inv_om_u = one(T1) / (pval(u1) > 35.0 ? one(T1) : -expm1(-u1))
                        t_st1 = t_sp1 * _exp_neg_safe(u1 - eE) * inv_om_u
                        t_ph1 = t_core * _exp_neg_safe(arg1 - eE) * inv_om_u
                        acc_st1 += t_st1
                        ece_st1 += t_st1 * hν1
                        acc_ph1 += t_ph1
                        ece_ph1 += t_ph1 * hν1
                    end
                end
                ti = (ish - 1) * ngt + g
                b = 6 * (ti - 1)
                blk.tl[b + 1] = acc_sp1; blk.tl[b + 2] = acc_st1; blk.tl[b + 3] = acc_ph1
                blk.tl[b + 4] = ece_sp1; blk.tl[b + 5] = ece_st1; blk.tl[b + 6] = ece_ph1
                blk.tv[ti] = true
            end
        end
    end
    return blk
end

function _fill_T_rates_vconst_noopac!(ws::_AtomWS{S}, cr::CRAtom, Ts::S, nes::S, ncs::S, dm::S, α3::Float64,
                                      r_sc_g::AbstractVector) where {Tag,V<:ForwardDiff.Dual,C,S<:ForwardDiff.Dual{Tag,V,C}}
    S1 = ForwardDiff.Dual{Tag,Float64,C}
    N  = cr.N
    ng = cr.ng
    P  = ws.P; Φ = ws.Φ
    Ts1  = _strip_v(S1, Ts)
    nes1 = _strip_v(S1, nes)
    ncs1 = _strip_v(S1, ncs)
    dm1  = _strip_v(S1, dm)
    ws1  = _atom_ws(S1, N, ng)
    T1   = _hasder(Ts1) ? _t_jet(S1, pval(Ts1)) : pval(Ts1)
    blk  = _t_block(ws1, cr, T1)

    if pval(nes1) > 0.0
        _tb_coll!(blk, ws1, cr, T1)
        @inbounds for (k, cl) in enumerate(cr.colls)
            w_ul = _exp_neg_safe(ncs1 * α3 * cl.dv_ub)
            if cl.kind == UInt8(3)
                q_up = pengelly_seaton_q(cl.Z, cl.ni, cl.nj, Ts1, nes1, cl.A_life)
                P[cl.l, cl.u] += _embed_v(S, nes1 * q_up * w_ul)
                P[cl.u, cl.l] += _embed_v(S, nes1 * (q_up / cl.g_ratio))
            else
                P[cl.u, cl.l] += _embed_v(S, nes1 * _lift_t(S1, blk.qd[k], Ts1))
                P[cl.l, cl.u] += _embed_v(S, nes1 * _lift_t(S1, blk.qu[k], Ts1) * w_ul)
            end
        end
        _tb_ion!(blk, ws1, cr, T1)
    end

    lam_e3 = _lift_t(S1, _lam_e3(T1), Ts1)
    Φ_pref = lam_e3 * cr.mass_lam_ratio / (2.0 * cr.gplus)
    use_gauge = pval(-dm1) > 500.0
    σ_0 = if use_gauge
        η1_p = Float64(pval(-dm1 - ncs1 * α3 * cr.v_ub[1]))
        η1_p > 500.0 ? (η1_p - 500.0) : 0.0
    else
        0.0
    end
    Φ_base = use_gauge ? zero(S1) : (Φ_pref * exp(-dm1))
    Γ_1    = zero(S)
    nes_S  = _embed_v(S, nes1)

    pidx = 0
    @inbounds for i in 1:N
        Φ_i1 = if use_gauge
            arg_i = (dm1 + ncs1 * α3 * cr.v_ub[i]) + σ_0
            Φ_pref * cr.g[i] * (pval(arg_i) > 700.0 ? zero(S1) : exp(-arg_i))
        else
            Φ_base * cr.g[i] * _exp_neg_safe(ncs1 * α3 * cr.v_ub[i])
        end
        Φ_i = _embed_v(S, Φ_i1)
        Φ[i] = Φ_i
        R_i  = zero(S)
        α_i  = zero(S)
        for pan in cr.bf_panels[i]
            g = pan.g
            b = 6 * pidx
            pidx += 1
            r_p1 = blk.pan[b + 1]; a_sp1 = blk.pan[b + 2]; a_st1 = blk.pan[b + 3]
            if ng > 0
                rg  = r_sc_g[g]
                r_p = _embed_v(S, _lift_t(S1, r_p1, Ts1))
                R_i += rg * r_p
                α_i += Φ_i * (_embed_v(S, _lift_t(S1, a_sp1, Ts1)) + rg * _embed_v(S, _lift_t(S1, a_st1, Ts1)))
            else
                α_i += _embed_v(S, Φ_i1 * _lift_t(S1, a_sp1, Ts1))
            end
        end
        i == 1 && (Γ_1 = R_i)
        P[i, N + 1] += R_i
        P[N + 1, i] += nes_S * α_i

        if pval(nes1) > 0.0
            q_ne = _lift_t(S1, blk.qi[i], Ts1)
            P[i, N + 1] += _embed_v(S, nes1 * _lift_t(S1, blk.qiu[i], Ts1))
            P[N + 1, i] += _embed_v(S, nes1 * nes1 * q_ne * Φ_i1)
        end
    end

    if !isempty(cr.rec_tail)
        ngt = length(cr.tail_edges_erg) + 1
        α_tail_sp1   = zero(S1)
        α_tail_st_g1 = ws1.tg1
        α_rel_g1     = ws1.tg4
        fill!(α_tail_st_g1, zero(S1))
        fill!(α_rel_g1, zero(S1))
        pref_c = 8.0 * π / (C_LIGHT * C_LIGHT)
        @inbounds for (ish, sh) in enumerate(cr.rec_tail)
            w_ub_rel = _exp_neg_safe(ncs1 * α3 * max(sh.v_ub - cr.v_top, 0.0))
            gw_sh    = sh.g_tot * sh.w_shells
            if use_gauge
                arg_sh = (dm1 + ncs1 * α3 * sh.v_ub) + σ_0
                w_ub_g = pval(arg_sh) > 700.0 ? zero(S1) : exp(-arg_sh)
                (pval(w_ub_g) > 0.0 || (ng > 0 && pval(w_ub_rel) > 0.0)) || continue
                Φ_n = Φ_pref * gw_sh * w_ub_g
            else
                w_ub = _exp_neg_safe(ncs1 * α3 * sh.v_ub)
                (pval(w_ub) > 0.0 || (ng > 0 && pval(w_ub_rel) > 0.0)) || continue
                Φ_n = Φ_base * gw_sh * w_ub
            end
            c_sh   = pref_c * (sh.ν_th^3) * sh.sig_th
            gw_rel = gw_sh * w_ub_rel
            for g in 1:ngt
                ti = (ish - 1) * ngt + g
                blk.tv[ti] || continue
                b = 6 * (ti - 1)
                acc_sp1 = blk.tl[b + 1]
                α_tail_sp1 += Φ_n * (c_sh * _lift_t(S1, acc_sp1, Ts1))
                if ng > 0
                    acc_st1 = blk.tl[b + 2]; acc_ph1 = blk.tl[b + 3]
                    α_tail_st_g1[g] += Φ_n * (c_sh * _lift_t(S1, acc_st1, Ts1))
                    α_rel_g1[g]     += gw_rel * (c_sh * _lift_t(S1, acc_ph1, Ts1))
                end
            end
        end
        α_tail_sp = _embed_v(S, α_tail_sp1)
        α_st_rg = zero(S); α_rel_rg = zero(S)
        @inbounds for g in 1:ng
            α_st_rg  += r_sc_g[g] * _embed_v(S, α_tail_st_g1[g])
            α_rel_rg += r_sc_g[g] * _embed_v(S, α_rel_g1[g])
        end
        inv_gtop = 1.0 / cr.g_top
        @inbounds for idx in cr.top_indices
            wi = cr.g[idx] * inv_gtop
            P[N + 1, idx] += nes_S * wi * (α_tail_sp + α_st_rg)
            if ng > 0
                ex_top  = _embed_v(S, _exp_neg_safe(cr.χ[idx] / (K_BOLTZ * Ts1)))
                fac_inv = inv_gtop * ex_top
                P[idx, N + 1] += fac_inv * α_rel_rg
            end
        end
    end
    return (Γ_1, zero(S), σ_0)
end

function _fill_T_rates!(ws::_AtomWS{S}, cr::CRAtom, T1::T1T, Ts::S, nes::S, ncs::S, dm::S, α3::Float64,
                        r_sc_g::AbstractVector, need_opac::Bool = true) where {S,T1T}
    N = cr.N
    ng = cr.ng
    P = ws.P; Φ = ws.Φ; I_E_abs = ws.I_abs; I_E_st = ws.I_st; I_E_sp = ws.I_sp
    blk = _t_block(ws, cr, T1)

    if pval(nes) > 0.0
        _tb_coll!(blk, ws, cr, T1)
        @inbounds for (k, cl) in enumerate(cr.colls)
            w_ul = _exp_neg_safe(ncs * α3 * cl.dv_ub)
            if cl.kind == UInt8(3)
                q_up = pengelly_seaton_q(cl.Z, cl.ni, cl.nj, Ts, nes, cl.A_life)
                P[cl.l, cl.u] += nes * q_up * w_ul
                P[cl.u, cl.l] += nes * (q_up / cl.g_ratio)
            else
                P[cl.u, cl.l] += nes * _lift_t(S, blk.qd[k], Ts)
                P[cl.l, cl.u] += nes * _lift_t(S, blk.qu[k], Ts) * w_ul
            end
        end
        _tb_ion!(blk, ws, cr, T1)
    end

    lam_e3 = _lift_t(S, _lam_e3(T1), Ts)
    Φ_pref = lam_e3 * cr.mass_lam_ratio / (2.0 * cr.gplus)
    use_gauge = pval(-dm) > 500.0
    σ_0 = if use_gauge
        η1_p = Float64(pval(-dm - ncs * α3 * cr.v_ub[1]))
        η1_p > 500.0 ? (η1_p - 500.0) : 0.0
    else
        0.0
    end
    Φ_base = use_gauge ? zero(S) : (Φ_pref * exp(-dm))
    Γ_1    = zero(S)
    α_E_sp_tot = zero(S)

    pidx = 0
    @inbounds for i in 1:N
        Φ_i = if use_gauge
            arg_i = (dm + ncs * α3 * cr.v_ub[i]) + σ_0
            Φ_pref * cr.g[i] * (pval(arg_i) > 700.0 ? zero(S) : exp(-arg_i))
        else
            Φ_base * cr.g[i] * _exp_neg_safe(ncs * α3 * cr.v_ub[i])
        end
        Φ[i] = Φ_i
        R_i  = zero(S)
        α_i  = zero(S)
        for pan in cr.bf_panels[i]
            g = pan.g
            rg = ng > 0 ? r_sc_g[g] : zero(S)
            b = 6 * pidx
            pidx += 1
            r_p1 = blk.pan[b + 1]; a_sp1 = blk.pan[b + 2]; a_st1 = blk.pan[b + 3]
            if need_opac
                ie_a1 = blk.pan[b + 4]; ie_sp1 = blk.pan[b + 5]; ie_st1 = blk.pan[b + 6]
                e_sp_i = Φ_i * _lift_t(S, ie_sp1, Ts)
                α_E_sp_tot += e_sp_i
                if ng > 0
                    r_p = _lift_t(S, r_p1, Ts)
                    R_i += rg * r_p
                    α_i += Φ_i * (_lift_t(S, a_sp1, Ts) + rg * _lift_t(S, a_st1, Ts))
                    I_E_abs[i, g] += _lift_t(S, ie_a1, Ts)
                    I_E_sp[i, g]  += e_sp_i
                    I_E_st[i, g]  += Φ_i * _lift_t(S, ie_st1, Ts)
                else
                    α_i += Φ_i * _lift_t(S, a_sp1, Ts)
                end
            else
                if ng > 0
                    r_p = _lift_t(S, r_p1, Ts)
                    R_i += rg * r_p
                    α_i += Φ_i * (_lift_t(S, a_sp1, Ts) + rg * _lift_t(S, a_st1, Ts))
                else
                    α_i += Φ_i * _lift_t(S, a_sp1, Ts)
                end
            end
        end
        i == 1 && (Γ_1 = R_i)
        P[i, N + 1] += R_i
        P[N + 1, i] += nes * α_i

        if pval(nes) > 0.0
            q_ne = _lift_t(S, blk.qi[i], Ts)
            P[i, N + 1] += nes * _lift_t(S, blk.qiu[i], Ts)
            P[N + 1, i] += nes * nes * q_ne * Φ_i
        end
    end

    # Recombination cascade feed from Rydberg shells n > nmax (n = nmax+1 .. 500) into top resolved shell,
    # paired with its exact Milne detailed-balance inverse photoionization/stimulated term.
    # Each shell's continuum integral over w = hν/χ_n - 1 is split exactly at the radiation-group edges
    # (the same edges the resolved bound-free panels use; MG6 edges when ng == 0). Every piece is booked
    # to the group containing its hν, uses that group's radiation factor with the same occupation
    # convention as the resolved panels, n̄ = r_g exp(-(hν - E_lo,g)/kT) / (1 - exp(-hν/kT)), and is
    # integrated with the 8-point Gauss-Legendre rule in ξ' = w'/(w' + sc1), w' = w - w_lo,g
    # (for the first group w' = w: the original mapping). Piece limits are continuous in T.
    # (The T-only quadrature sums come from the cached `_TBlock`; see `_tb_pan_tail!`.)
    if !isempty(cr.rec_tail)
        ngt = length(cr.tail_edges_erg) + 1
        α_tail_sp = zero(S); ε_tail_sp = zero(S)
        α_tail_st_g = ws.tg1; ε_tail_sp_g = ws.tg2; ε_tail_st_g = ws.tg3
        # Relative (v_ub - v_top >= 0) sums cancel exp(-nc*α3*v_top) identically with zero dense-plasma overflow!
        α_rel_g = ws.tg4; ε_rel_g = ws.tg5
        fill!(α_tail_st_g, zero(S)); fill!(α_rel_g, zero(S))
        if need_opac
            fill!(ε_tail_sp_g, zero(S)); fill!(ε_tail_st_g, zero(S)); fill!(ε_rel_g, zero(S))
        end
        pref_c = 8.0 * π / (C_LIGHT * C_LIGHT)
        @inbounds for (ish, sh) in enumerate(cr.rec_tail)
            w_ub_rel = _exp_neg_safe(ncs * α3 * max(sh.v_ub - cr.v_top, 0.0))
            gw_sh    = sh.g_tot * sh.w_shells
            if use_gauge
                arg_sh = (dm + ncs * α3 * sh.v_ub) + σ_0
                w_ub_g = pval(arg_sh) > 700.0 ? zero(S) : exp(-arg_sh)
                (pval(w_ub_g) > 0.0 || (ng > 0 && pval(w_ub_rel) > 0.0)) || continue
                Φ_n = Φ_pref * gw_sh * w_ub_g
            else
                w_ub = _exp_neg_safe(ncs * α3 * sh.v_ub)
                (pval(w_ub) > 0.0 || (ng > 0 && pval(w_ub_rel) > 0.0)) || continue
                Φ_n = Φ_base * gw_sh * w_ub
            end
            c_sh   = pref_c * (sh.ν_th^3) * sh.sig_th
            gw_rel = gw_sh * w_ub_rel
            if need_opac
                for g in 1:ngt
                    ti = (ish - 1) * ngt + g
                    blk.tv[ti] || continue
                    b = 6 * (ti - 1)
                    acc_sp1 = blk.tl[b + 1]; acc_st1 = blk.tl[b + 2]; acc_ph1 = blk.tl[b + 3]
                    ece_sp1 = blk.tl[b + 4]; ece_st1 = blk.tl[b + 5]; ece_ph1 = blk.tl[b + 6]
                    a_sp_s = c_sh * _lift_t(S, acc_sp1, Ts)
                    e_sp_s = c_sh * _lift_t(S, ece_sp1, Ts)
                    pe_sp  = Φ_n * e_sp_s
                    α_tail_sp += Φ_n * a_sp_s
                    ε_tail_sp += pe_sp
                    if ng > 0
                        a_st_s = c_sh * _lift_t(S, acc_st1, Ts)
                        e_st_s = c_sh * _lift_t(S, ece_st1, Ts)
                        α_tail_st_g[g] += Φ_n * a_st_s
                        ε_tail_sp_g[g] += pe_sp
                        ε_tail_st_g[g] += Φ_n * e_st_s
                        α_rel_g[g] += gw_rel * (c_sh * _lift_t(S, acc_ph1, Ts))
                        ε_rel_g[g] += gw_rel * (c_sh * _lift_t(S, ece_ph1, Ts))
                    end
                end
            else
                for g in 1:ngt
                    ti = (ish - 1) * ngt + g
                    blk.tv[ti] || continue
                    b = 6 * (ti - 1)
                    acc_sp1 = blk.tl[b + 1]
                    α_tail_sp += Φ_n * (c_sh * _lift_t(S, acc_sp1, Ts))
                    if ng > 0
                        acc_st1 = blk.tl[b + 2]; acc_ph1 = blk.tl[b + 3]
                        α_tail_st_g[g] += Φ_n * (c_sh * _lift_t(S, acc_st1, Ts))
                        α_rel_g[g]     += gw_rel * (c_sh * _lift_t(S, acc_ph1, Ts))
                    end
                end
            end
        end
        α_E_sp_tot += ε_tail_sp
        α_st_rg = zero(S); α_rel_rg = zero(S)
        for g in 1:ng
            α_st_rg  += r_sc_g[g] * α_tail_st_g[g]
            α_rel_rg += r_sc_g[g] * α_rel_g[g]
        end
        inv_gtop = 1.0 / cr.g_top
        @inbounds for idx in cr.top_indices
            wi = cr.g[idx] * inv_gtop
            P[N + 1, idx] += nes * wi * (α_tail_sp + α_st_rg)
            if ng > 0
                ex_top = _exp_neg_safe(cr.χ[idx] / (K_BOLTZ * Ts))
                fac_inv = inv_gtop * ex_top
                P[idx, N + 1] += fac_inv * α_rel_rg
                if need_opac
                    for g in 1:ng
                        I_E_sp[idx, g]  += wi * ε_tail_sp_g[g]
                        I_E_st[idx, g]  += wi * ε_tail_st_g[g]
                        I_E_abs[idx, g] += fac_inv * ε_rel_g[g]
                    end
                end
            end
        end
    end
    return (Γ_1, α_E_sp_tot, σ_0)
end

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
end

@inline function Base.getproperty(cr::CRTripletSummary{S}, sym::Symbol) where {S}
    sym === :ng  && return getfield(cr, :ng)
    sym === :buf && return getfield(cr, :buf)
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

function _fill_bb_2ph_nested!(P::Matrix{S}, bl::Vector{S}, cr::CRAtom, Ts::S, inv_kT::S, inv_sT::S,
                              Ncol::S, ncs::S, α3::Float64,
                              r_sc_g::AbstractVector) where {Tag,V<:ForwardDiff.Dual,C,S<:ForwardDiff.Dual{Tag,V,C}}
    S1 = ForwardDiff.Dual{Tag,Float64,C}
    ng = cr.ng
    has_ncol = pval(Ncol) > 0.0
    vc_T    = _is_vconst(Ts)
    vc_nc   = _is_vconst(ncs)
    inv_kT1 = vc_T  ? (one(S1) / (K_BOLTZ * _strip_v(S1, Ts))) : zero(S1)
    ncs1    = vc_nc ? _strip_v(S1, ncs) : zero(S1)
    oS = one(S)
    @inbounds for (kl, ln) in enumerate(cr.lines)
        use_res = ln.is_res && has_ncol
        b = use_res ? _voigt_beta(Ncol * (ln.sigma0_T1 * inv_sT), ln.av_T1 * inv_sT) : oS
        bl[kl] = b
        pval(b) > 0.0 || continue
        if ng > 0
            g = ln.g_line
            e_om = if vc_T
                x1  = ln.ΔE * inv_kT1
                dx1 = (ln.ΔE - cr.lo_ev[g] * EV_ERG) * inv_kT1
                om1 = pval(x1) > 35.0 ? one(S1) : -expm1(-x1)
                _embed_v(S, _exp_neg_safe(dx1) / om1)
            else
                x  = ln.ΔE * inv_kT
                dx = (ln.ΔE - cr.lo_ev[g] * EV_ERG) * inv_kT
                om = pval(x) > 35.0 ? oS : -expm1(-x)
                _exp_neg_safe(dx) / om
            end
            nbar = r_sc_g[g] * e_om
            w_ul = vc_nc ? _embed_v(S, _exp_neg_safe(ncs1 * α3 * ln.dv_ub)) : _exp_neg_safe(ncs * α3 * ln.dv_ub)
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
                ex_dx2 = vc_T ? _embed_v(S, _exp_neg_safe((tp.ΔE - 2.0 * cr.lo_ev[g] * EV_ERG) * inv_kT1)) :
                                _exp_neg_safe((tp.ΔE - 2.0 * cr.lo_ev[g] * EV_ERG) * inv_kT)
                w_ul = vc_nc ? _embed_v(S, _exp_neg_safe(ncs1 * α3 * tp.dv_ub)) : _exp_neg_safe(ncs * α3 * tp.dv_ub)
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

function solve_atom_qss_summary!(dest_buf::Vector, dest_off::Int,
                                 cr::CRAtom, T, ne, n_bound, n_ion,
                                 E_g::AbstractVector, r_sc_g::AbstractVector, inv_norm_g::AbstractVector;
                                 N_col = zero(T), nc = zero(T), α3::Float64 = 1.0,
                                 dmu_nonub = zero(T), need_opac::Bool = true)
    return _solve_atom_qss_impl(Val(true), dest_buf, dest_off, cr, T, ne, n_bound, n_ion, E_g, r_sc_g, inv_norm_g,
                                N_col, nc, α3, dmu_nonub, need_opac)
end

function _solve_atom_qss_impl(::Val{Summary}, dest_buf, dest_off::Int,
                              cr::CRAtom, T, ne, n_bound, n_ion,
                              E_g::AbstractVector, r_sc_g::AbstractVector, inv_norm_g::AbstractVector,
                              N_col, nc, α3::Float64, dmu_nonub, need_opac::Bool) where {Summary}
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
                                           pval(Ncol), pval(ncs), α3, pval(dm), need_opac)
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
    bl = ws.bl
    length(bl) < length(cr.lines) && resize!(bl, length(cr.lines))
    is_nested_noopac = !need_opac && S <: ForwardDiff.Dual && ForwardDiff.valtype(S) <: ForwardDiff.Dual
    if is_nested_noopac
        _fill_bb_2ph_nested!(P, bl, cr, Ts, inv_kT, inv_sT, Ncol, ncs, α3, r_sc_g)
    else
        @inbounds for (kl, ln) in enumerate(cr.lines)
            b = (ln.is_res && has_ncol) ? _voigt_beta(Ncol * (ln.sigma0_T1 * inv_sT), ln.av_T1 * inv_sT) : one(S)
            bl[kl] = b
            pval(b) > 0.0 || continue
            bA = b * ln.Aul
            if ng > 0
                g  = ln.g_line
                x  = ln.ΔE * inv_kT
                dx = (ln.ΔE - cr.lo_ev[g] * EV_ERG) * inv_kT
                om = pval(x) > 35.0 ? one(S) : -expm1(-x)
                nbar = r_sc_g[g] * _exp_neg_safe(dx) / om
                w_ul = _exp_neg_safe(ncs * α3 * ln.dv_ub)
                P[ln.u, ln.l] += bA * (one(S) + nbar)
                P[ln.l, ln.u] += bA * ln.g_ratio * w_ul * nbar
            else
                P[ln.u, ln.l] += bA
            end
        end

        # 2. Two-photon decays (exact LTE reverse when ng > 0)
        @inbounds for tp in cr.twoph
            P[tp.u, tp.l] += tp.A2
            if ng > 0
                g = tp.g_mid
                dx2 = (tp.ΔE - 2.0 * cr.lo_ev[g] * EV_ERG) * inv_kT
                rg = r_sc_g[g]
                if pval(rg) > 0.0
                    w_ul = _exp_neg_safe(ncs * α3 * tp.dv_ub)
                    P[tp.l, tp.u] += tp.A2 * tp.g_ratio * w_ul * (rg * rg) * _exp_neg_safe(dx2)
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
    elseif S <: ForwardDiff.Dual && _hasder(Ts)
        _fill_T_rates!(ws, cr, _t_jet(S, pval(Ts)),
                       Ts, nes, ncs, dm, α3, r_sc_g, need_opac)
    else
        _fill_T_rates!(ws, cr, pval(Ts), Ts, nes, ncs, dm, α3, r_sc_g, need_opac)
    end

    # 5. Assemble & solve strictly diagonally dominant (N-1)×(N-1) excited-state M-matrix via exact IFT
    m = N - 1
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
    U = _solve_mmat_ift_ws(ws, A_exc, B_exc)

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
            b = bl[kl]   # identical expression and inputs as in the rate pass above
            pval(b) > 0.0 || continue
            bA = b * ln.Aul
            if ng > 0
                g  = ln.g_line
                x  = ln.ΔE / kT
                dx = (ln.ΔE - cr.lo_ev[g] * EV_ERG) / kT
                om = pval(x) > 35.0 ? one(S) : -expm1(-x)
                nbar = r_sc_g[g] * _exp_neg_safe(dx) / om
                w_ul = _exp_neg_safe(ncs * α3 * ln.dv_ub)
                dL = ln.ΔE * bA * (n_lev[ln.u] * (one(S) + nbar) - n_lev[ln.l] * ln.g_ratio * w_ul * nbar)
                Λ_bb_g[g] += dL
                Λ_bb_tot  += dL
            else
                Λ_bb_tot += ln.ΔE * bA * n_lev[ln.u]
            end
        end
        @inbounds for tp in cr.twoph
            if ng > 0
                g = tp.g_mid
                dx2 = (tp.ΔE - 2.0 * cr.lo_ev[g] * EV_ERG) / kT
                rg = r_sc_g[g]
                rev = pval(rg) > 0.0 ? (tp.g_ratio * _exp_neg_safe(ncs * α3 * tp.dv_ub) * (rg * rg) * _exp_neg_safe(dx2)) : zero(S)
                dL = tp.ΔE * tp.A2 * (n_lev[tp.u] - n_lev[tp.l] * rev)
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
                                  need_opac::Bool = true)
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
    solve_atom_qss_summary!(buf, 0, cr_H_m, T, ne, nH, nHp, E_g, r_sc_g, inv_norm_g;
                            N_col = nc_H, nc = nc, α3 = α3_H, dmu_nonub = dmu_H, need_opac = need_opac)
    nHep_1s = solve_atom_qss_summary!(buf, 2 * CR_ATOM_SUM_LEN, cr_He2_m, T, ne, nHep, nHepp, E_g, r_sc_g, inv_norm_g;
                                      N_col = nc_He2, nc = nc, α3 = α3_He, dmu_nonub = dmu_He2, need_opac = need_opac)
    solve_atom_qss_summary!(buf, CR_ATOM_SUM_LEN, cr_He1_m, T, ne, nHe, nHep_1s, E_g, r_sc_g, inv_norm_g;
                            N_col = nc_He1, nc = nc, α3 = α3_He, dmu_nonub = dmu_He1, need_opac = need_opac)
    return CRTripletSummary{S}(ng_eff, buf)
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

export voronov_pref, voronov_ion, voronov_hydrogenic_par, VORONOV97_H, VORONOV97_HE1, VORONOV97_HE2,
       Level, AtomModel, nlev, νline,
       hyd_f, hyd_f_approx, hyd_f_nl, hyd_A_nl, hyd_sigma_nl,
       johnson_exc, johnson_exc_noexp, johnson_ion, johnson_ion_noexp, pengelly_seaton_q,
       read_elvlc, read_scups, read_wgfa, chianti_ups, chianti_collapsed,
       build_hydrogenic_lres, build_he1,
       shell_line_emissivity,
       CRLine, CRTwoPhoton, CRColl, CRIon, CRBFPanel, CRTailShell, CRAtom,
       CRAtomResult, CRTripletResult, CRTripletThermo,
       CR_SUMMARY_NSH, CR_SUMMARY_MAXG, CR_ATOM_SUM_LEN, CR_TRIPLET_SUM_LEN,
       CRAtomSummary, CRTripletSummary, _alloc_cr_sum_buf,
       build_cr_atom, get_cr_atoms, solve_atom_qss, solve_atom_qss_summary!,
       solve_cr_triplet, solve_cr_triplet_summary, solve_cr_triplet_thermo

end # module ModelAtom
