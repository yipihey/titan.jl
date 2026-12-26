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
using ..DualIFT: _allfinite, _anynz, _hasder, _lu_small!, _ldiv_small!, _ldiv_small_cols!, _ift_factor, _ift_solve, _IFTBaseWS, IFTWorkspace, ift_solve!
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
        elseif t > nC
            # These aggregate shells use the same hydrogenic core,
            # binding energy and shell degeneracy as the Rydberg tail.
            # Keep the Seaton factor when moving a shell across nmax.
            n = Float64(nT[t])
            push!(σ, ν -> ν < νt ? 0.0 : KRAMERS_C / (n^5 * ν^3) * _gaunt_bf_seaton(n, 1, ν))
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

include("AtomTables.jl")
include("AtomRates.jl")
include("AtomSolve.jl")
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
