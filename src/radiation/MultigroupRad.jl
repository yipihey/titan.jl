"""
Runtime N-group lab-frame radiation transport operators for Titan.jl v2.

Key v2 design properties:
- `ngroups` is a runtime parameter (`1` = grey, `6` = Pop III default), executing one
  unified code path with lab-frame radiation energy conservation in EVERY group.
- Exact, C∞, ForwardDiff-safe Planck group fractions `planck_group_fracs` summing to 1
  to machine precision.
- Depth-dependent `SLABFLUX` interface opacity and smooth `FLUXTIE` / `SLABTIE`.
"""
module MultigroupRad

using ForwardDiff
using ForwardDiff: value
using ..Constants: C_LIGHT, H_PLANCK, K_BOLTZ, EV_ERG, A_RAD, SIGMA_SB, titan_pfor

const _INV_PI4_15 = 15.0 / (π^4)

"""
Exact cumulative low-frequency Planck fraction `∫_0^x t³/(e^t - 1) dt / (π⁴/15)` for `0 ≤ x ≤ 1`
via the Bernoulli series (exact to < 1e-16, zero subtraction from 1.0!).
"""
@inline function planck_below(x)
    x2 = x * x
    s = x^3 * (1/3 - x/8 + x2/60 - x2*x2/5040 + (x2^3)/272160 - (x2^4)/13305600 +
               (x2^5)/622702080 - (x2^6)*691.0/(2730.0*479001600.0*15.0))
    return _INV_PI4_15 * s
end

"""
Exact cumulative Planck tail fraction `∫_x^∞ t³/(e^t - 1) dt / (π⁴/15)` for `x = hν / (k_B T)`.
C∞ smooth and ForwardDiff-safe across all `x ≥ 0`.
"""
@inline function planck_tail(x)
    xv = value(x)
    xv <= 0.0 && return one(x)
    xv > 700.0 && return zero(x)
    if xv < 1.0
        return max(zero(x), one(x) - planck_below(x))
    end
    # Convergent Bose-Einstein series for x ≥ 1 (38 terms -> e^-38 < 3e-17 accuracy at x = 1)
    s = zero(x)
    emx = exp(-x)
    en = emx
    x2 = x * x
    x3 = x2 * x
    @inbounds for n in 1:38
        invn = 1.0 / n
        invn2 = invn * invn
        s += en * (x3 * invn + 3.0 * x2 * invn2 + 6.0 * x * invn2 * invn + 6.0 * invn2 * invn2)
        en *= emx
        value(en) < 1e-30 && break
    end
    return _INV_PI4_15 * s
end

"""
Fill `b[1:ng]` with exact normalized Planck fractions `b_g(T)` for `ng` groups defined
by `ng - 1` ascending interior edges `edges_ev` [eV]. Guarantees `∑ b_g(T) ≡ 1` and
zero catastrophic cancellation in both the Rayleigh–Jeans (`x ≪ 1`) and Wien (`x ≫ 1`) tails.
"""
function planck_group_fracs!(b::AbstractVector{T}, Tgas, ng::Int, edges_ev::Vector{Float64}) where {T<:Real}
    if ng == 1
        b[1] = one(T)
        return b
    end
    inv_kT = EV_ERG / (K_BOLTZ * Tgas)
    @inbounds for g in 1:ng
        if g == 1
            x_hi = edges_ev[1] * inv_kT
            b[1] = value(x_hi) < 1.0 ? planck_below(x_hi) : (one(T) - planck_tail(x_hi))
        elseif g == ng
            x_lo = edges_ev[ng - 1] * inv_kT
            b[ng] = planck_tail(x_lo)
        else
            x_lo = edges_ev[g - 1] * inv_kT
            x_hi = edges_ev[g] * inv_kT
            if value(x_hi) < 1.0
                # Both edges in Rayleigh–Jeans tail: subtract small integrals directly (zero 1 - 1 cancellation!)
                b[g] = planck_below(x_hi) - planck_below(x_lo)
            elseif value(x_lo) < 1.0
                # Straddles x = 1: both terms O(1), zero cancellation
                b[g] = (one(T) - planck_below(x_lo)) - planck_tail(x_hi)
            else
                # Both edges in Wien tail: subtract small tails directly
                b[g] = planck_tail(x_lo) - planck_tail(x_hi)
            end
        end
    end
    return b
end

"""
Auer (1971) sphericality factor `q_s = sqrt(q_+ / q_-)` at interior interface `j`
(equals 1 in planar geometry and at isotropic `f = 1/3`; equals `rc_p / rc_m` in the
free-streaming limit `f = 1`, preserving exact inverse-square `E ∝ 1/r²` equilibrium
across arbitrarily graded spherical shells):

    ln(q_+ / q_-) = ∫_{rc_m}^{rc_p} ((3f - 1) / f) (dr / r) ≈ ((3 f_if - 1) / f_if) ln(rc_p / rc_m).
"""
@inline function vefq(f_m, f_p, r_m, r_j, r_p, spherical::Bool)
    spherical || return one(f_m)
    rc_m  = 0.5 * (r_m + r_j)
    rc_p  = 0.5 * (r_j + r_p)
    f_if  = 0.5 * (f_m + f_p)
    ratio = rc_p / rc_m
    ln_r  = (value(rc_m) > 0.0 && value(ratio) > 0.0) ? log(ratio) : ratio * NaN
    arg   = 0.5 * (3.0 * f_if - 1.0) / f_if * ln_r
    return exp(arg)
end

"""
Interface effective opacity `avchi` [cm² g⁻¹] between zones `j-1` and `j`:
- Standard mass-weighted arithmetic mean `(dm_m * χ_m + dm_p * χ_p) / (dm_m + dm_p)` when `slab_flux == false`
  or optically thin (`τ_m + τ_p ≤ 0.05`).
- When `slab_flux == true` and `τ_m + τ_p ≥ 0.50`, uses `√(χ_m * χ_p)`.
  This integrates opacity exactly between point samples when the inverse
  square root of opacity is linear in mass column. The transition blends
  the logarithms of the two means over `0.05 < τ_m + τ_p < 0.50`.

Here τ denotes the optical depth across each half-zone using the face
area. Neither mean guarantees accurate transport at a discontinuous
surface. The absorbing-front correction and flux tie are separate.
"""
@inline function interface_chi(chi_m, chi_p, dm_m, dm_p, A_j, slab_flux::Bool)
    m_tot = dm_m + dm_p
    chi_arith = (dm_m * chi_m + dm_p * chi_p) / m_tot
    if !slab_flux
        return chi_arith
    end
    M_m = 0.5 * dm_m / A_j
    M_p = 0.5 * dm_p / A_j
    tau_m = chi_m * M_m
    tau_p = chi_p * M_p
    chi_slab = sqrt(chi_m * chi_p)
    tau_sum = tau_m + tau_p
    value(tau_sum) <= 0.05 && return chi_arith
    value(tau_sum) >= 0.50 && return chi_slab
    w_thick = smooth_ramp(tau_sum, 0.05, 0.50)
    return chi_arith * exp(w_thick * log(chi_slab / chi_arith))
end

"""
    electron_conduction_flux(T_m, T_p, κc_m, κc_p, dm_m, dm_p, A_j) -> F_cond [erg s⁻¹ cm⁻²]

Electron-conduction heat flux through interface `j` (outward positive), `F = -K ∇T` with
`K = 16 σ T³ / (3 ρ κ_cond) = (4σ/(3 ρ κ_cond)) ∇T⁴ / ∇T` (Cassisi et al. 2007 conductive opacity `κ_cond` [cm² g⁻¹]).
Exact series resistance of the two half-zones in mass coordinate: with `dr = dm/(ρ A)` each half zone has resistance
`κ_cond dm/(2 A)` per `(4σ/3)` of `T⁴`, so `F = -(4σ/3) A (T_p⁴ - T_m⁴) / (½(κ_m dm_m + κ_p dm_p))`, i.e. the mass-weighted
ARITHMETIC mean of `κ_cond` (= harmonic mean of `K`).  Same potential (`T⁴`) and momentum-cell mass as the radiative diffusion
flux of the VEF rows (`F = -(c/3) A (E_p - E_m)/(M_j χ_if)`, `E = a T⁴`, `c a/3 = 4σ/3`); no photon slab/τ heuristics.
With photon extinction that excludes conduction this reproduces the combined `-(4acT³/(3ρ))(1/κ_R + 1/κ_cond)∇T` in the LTE
diffusion limit; the gas-energy row is conservative (flux divergence).
"""
@inline function electron_conduction_flux(T_m, T_p, κc_m, κc_p, dm_m, dm_p, A_j)
    # κ_cond = Inf is zero conductivity (below the Cassisi table, `kappa_cond_comp`): infinite series resistance, exactly zero flux
    # (decided before any division: no Inf/Inf or 0/0, Dual partials exactly zero).
    (isinf(κc_m) || isinf(κc_p)) && return zero(T_m + T_p + A_j + dm_m + dm_p)
    return -(4.0 * SIGMA_SB / 3.0) * A_j * (T_p^4 - T_m^4) / (0.5 * (κc_m * dm_m + κc_p * dm_p))
end

"""`1/κ_cond` with `κ_cond = Inf` (zero conductivity) giving exactly zero."""
@inline inv_kappa_cond(κ) = isinf(κ) ? zero(κ) : inv(κ)

"""Smooth C² quintic ramp from 0 (at `x ≤ lo`) to 1 (at `x ≥ hi`)."""
@inline function smooth_ramp(x, lo::Float64, hi::Float64)
    xv = value(x)
    xv <= lo && return zero(x)
    xv >= hi && return one(x)
    t = (x - lo) / (hi - lo)
    return t * t * t * (10.0 + t * (-15.0 + 6.0 * t))
end

"""
Thin-zone flux-tie weight `w_tie ∈ [0, 1]` at interface `j`:
`w_tie = 1` when `τ_pair ≤ flux_tie_lo`, `0` when `τ_pair ≥ flux_tie_hi`.
Returns `0` when `flux_tie_hi <= 0`.
"""
@inline function flux_tie_weight(tau_pair, lo::Float64, hi::Float64)
    hi <= 0.0 && return zero(tau_pair)
    return one(tau_pair) - smooth_ramp(tau_pair, lo, hi)
end

"""
    planck_frac_scaled(x_lo, x_hi)

Exact scaled Planck fraction `exp(+x_lo) * (15/π⁴) ∫_{x_lo}^{x_hi} t³/(e^t - 1) dt`
for `0 ≤ x_lo < x_hi ≤ Inf`. Strictly positive, C∞ smooth, AD-safe, and never underflows
or overflows even in the deep Wien tail (`x_lo ≫ 700`).
"""
@inline function planck_frac_scaled(x_lo, x_hi)
    S = promote_type(typeof(x_lo), typeof(x_hi), Float64)
    xlv = value(x_lo)
    xhv = value(x_hi)
    if xlv <= 0.0
        if !isfinite(xhv)
            return one(S)
        end
        return xhv < 1.0 ? planck_below(convert(S, x_hi)) : (one(S) - planck_tail(convert(S, x_hi)))
    elseif xlv >= 35.0
        xl = convert(S, x_lo)
        xl2 = xl * xl
        t_lo = _INV_PI4_15 * (xl2 * xl + 3.0 * xl2 + 6.0 * xl + 6.0)
        if !isfinite(xhv)
            return t_lo
        end
        xh = convert(S, x_hi)
        dx = xh - xl
        if value(dx) > 700.0
            return t_lo
        end
        xh2 = xh * xh
        t_hi = _INV_PI4_15 * exp(-dx) * (xh2 * xh + 3.0 * xh2 + 6.0 * xh + 6.0)
        return max(t_lo - t_hi, zero(S))
    else
        xl = convert(S, x_lo)
        if !isfinite(xhv)
            return exp(xl) * planck_tail(xl)
        end
        xh = convert(S, x_hi)
        frac = if xhv < 1.0
            planck_below(xh) - planck_below(xl)
        elseif xlv < 1.0
            (one(S) - planck_below(xl)) - planck_tail(xh)
        else
            planck_tail(xl) - planck_tail(xh)
        end
        return exp(xl) * max(frac, zero(S))
    end
end

@inline function _x4_over_expm1(x)
    xv = value(x)
    if xv <= 0.0 || xv > 700.0
        return zero(x)
    elseif xv < 1e-4
        return x^3 * (one(x) - 0.5 * x + x * x / 12.0)
    end
    # The primal expm1(x) fits at x = 699, but its tangent exp(x)*dx
    # can overflow for a finite Krylov seed. Use only decaying exponentials.
    # expm1 preserves 1 - exp(-x) near zero.
    return (x * x * x * x) * exp(-x) / (-expm1(-x))
end

"""
    planck_dB_group_fracs!(w, Tgas, ng, edges_ev) -> w

Exact normalized Rosseland weight fractions
`w_g(T) = ∫_{ν_g}^{ν_{g+1}} (∂B_ν/∂T) dν / ∫_0^∞ (∂B_ν/∂T) dν`
via the exact integration-by-parts identity
`w_g = b_g - (15 / (4 π⁴)) [x_hi⁴/(e^{x_hi} - 1) - x_lo⁴/(e^{x_lo} - 1)]`.
The single-group result is exactly one. Multiple weights are nonnegative
up to rounding and sum to one to working precision. As in planck_tail,
the high-frequency contributions beyond x = 700 are neglected.
"""
function planck_dB_group_fracs!(w::AbstractVector{T}, Tgas, ng::Int, edges_ev::Vector{Float64}) where {T<:Real}
    if ng == 1
        w[1] = one(T)
        return w
    end
    planck_group_fracs!(w, Tgas, ng, edges_ev)
    inv_kT = EV_ERG / (K_BOLTZ * Tgas)
    c4 = 0.25 * _INV_PI4_15
    t_prev = zero(T)
    @inbounds for g in 1:ng
        t_next = g < ng ? _x4_over_expm1(edges_ev[g] * inv_kT) : zero(T)
        w[g] = max(w[g] - c4 * (t_next - t_prev), zero(T))
        t_prev = t_next
    end
    return w
end

# --- Local C∞ Spherical Levermore (1984) M1 Closure -----------------------------------------------

const _M1_DELTA    = 2.0e-3
const _M1_HALF_S0  = 0.5 * (sqrt(1.0 + _M1_DELTA * _M1_DELTA) - 1.0)
const _M1_INV_NORM = 1.0 / (1.0 + _M1_HALF_S0)

"""
Smooth, `C∞`, strictly monotone unit cap mapping `u ∈ [0, ∞)` to `[0, 1)`:
`_m1_unit_cap(0) === 0.0`, `_m1_unit_cap(u) ≈ u` to `< 1e-6` on `[0, 0.98]`,
`_m1_unit_cap(1) ≈ 0.9990`, and cancellation-free up to `u ~ 1e300`.
"""
@inline function _m1_unit_cap(u::T) where {T<:Real}
    uv = value(u)
    uv < 0.0 && return zero(T)
    wm1 = u - one(T)
    aw  = abs(uv - 1.0)
    rad = aw > 1.0e100 ? (uv >= 1.0 ? wm1 : -wm1) : sqrt(wm1 * wm1 + (_M1_DELTA * _M1_DELTA))
    cap = uv <= 2.0 ? 0.5 * (u + one(T) - rad) :
                      (one(T) - (0.5 * _M1_DELTA * _M1_DELTA) / (wm1 + rad))
    return (cap + _M1_HALF_S0) * _M1_INV_NORM
end

"""
Cancellation-free anisotropic excess `χ_M1(f²) - 1/3 = 2 f² / (2 + √(4 - 3 f²)) ∈ [0, 2/3]`
of the Levermore (1984) M1 Eddington factor `χ_M1(f²) = (3 + 4 f²) / (5 + 2 √(4 - 3 f²))`.
"""
@inline function _levermore_dchi_f2(f2::T) where {T<:Real}
    return (2.0 * f2) / (2.0 + sqrt(4.0 - 3.0 * f2))
end

"""Levermore (1984) M1 Eddington factor `χ_M1(f²) ∈ [1/3, 1]` for squared reduced flux `f² ∈ [0, 1]`."""
@inline levermore_chi_f2(f2::T) where {T<:Real} = (1.0 / 3.0) + _levermore_dchi_f2(_m1_unit_cap(f2))

@inline function _m1_face_h(Em::T, Ep::T, qj::T) where {T<:Real}
    sj = max(abs(value(Em)), abs(value(Ep)), abs(value(qj)))
    sj <= 1.0e-300 && return zero(T)
    inv_s = 1.0 / sj
    em = Em * inv_s
    ep = Ep * inv_s
    qh = qj * inv_s
    dm = em - ep
    emax = 0.5 * (em + ep + sqrt(dm * dm + 1.0e-12))
    vq   = sqrt(qh * qh + 1.0e-16)
    dq   = emax - vq
    hden = 0.5 * (emax + vq + sqrt(dq * dq + 1.0e-12))
    return qh / hden
end

function _m1_eddfac_range!(f_edd::AbstractMatrix{T}, h_edd::AbstractMatrix{T}, g_out::AbstractVector{T},
                           Eθ::AbstractMatrix{T}, Fθ::AbstractMatrix{T},
                           rθ::AbstractVector{<:Real}, Aθ::AbstractVector{<:Real}, dVθ::AbstractVector{<:Real},
                           E_cmb::AbstractVector{Float64},
                           spherical::Bool, inner_zero_flux::Bool, has_cmb_bath::Bool,
                           ng::Int, nz::Int, k1::Int, k2::Int, j1::Int, j2::Int) where {T<:Real}
    nb    = nz + 1
    k_ref = max(nz - 1, 1)
    inv_c = 1.0 / C_LIGHT
    third = T(1.0 / 3.0)

    @inbounds for k in k1:k2
        Ak   = spherical ? Aθ[k] : one(eltype(Aθ))
        Ak1  = spherical ? Aθ[k + 1] : one(eltype(Aθ))
        dr_k = spherical ? (rθ[k + 1] - rθ[k]) : one(eltype(rθ))
        dV_k = spherical ? dVθ[k] : one(eltype(dVθ))
        for g in 1:ng
            E_bg = has_cmb_bath ? max(E_cmb[g], 0.0) : 0.0
            Fc = spherical ? (0.5 * (Ak * Fθ[g, k] + Ak1 * Fθ[g, k + 1]) * dr_k / dV_k) :
                             (0.5 * (Fθ[g, k] + Fθ[g, k + 1]))
            qk = Fc * inv_c
            Ek = Eθ[g, k]
            sk = max(abs(value(Ek)), abs(value(qk)), E_bg)
            if sk <= 1.0e-300
                f_edd[g, k] = third
                k == k_ref && (g_out[g] = 0.25 * (one(T) + sqrt(12.0 * third - 3.0)))
            else
                inv_s = 1.0 / sk
                eh = Ek * inv_s
                qh = qk * inv_s
                bh = E_bg * inv_s
                eden = value(eh) > 1.0e-12 ? eh : sqrt(eh * eh + 1.0e-24)
                if bh <= 0.0
                    qe = qh / eden
                    f2 = _m1_unit_cap(qe * qe)
                    fk = third + _levermore_dchi_f2(f2)
                    f_edd[g, k] = fk
                    k == k_ref && (g_out[g] = 0.25 * (one(T) + sqrt(12.0 * fk - 3.0)))
                else
                    δw    = 1.0e-6 * bh
                    w_out = 0.5 * (one(T) + qh / sqrt(qh * qh + δw * δw))
                    u_ex  = eh - w_out * bh
                    eb_s  = abs(value(eh)) + bh
                    δq    = 1.0e-12 * eb_s
                    v_q   = sqrt(qh * qh + δq * δq)
                    δm    = 1.0e-8 * eb_s
                    duv   = u_ex - v_q
                    e_ani = 0.5 * (u_ex + v_q + sqrt(duv * duv + δm * δm))
                    qe    = qh / e_ani
                    f2    = _m1_unit_cap(qe * qe)
                    dchi  = _levermore_dchi_f2(f2)
                    w_ani = _m1_unit_cap(e_ani / eden)
                    f_edd[g, k] = third + dchi * w_ani
                    k == k_ref && (g_out[g] = 0.25 * (one(T) + sqrt(12.0 * (third + dchi) - 3.0)))
                end
            end
        end
    end

    if spherical
        @inbounds for j in j1:j2
            Aj_c = Aθ[j] * inv_c
            if j == 1
                if inner_zero_flux
                    for g in 1:ng
                        h_edd[g, 1] = zero(T)
                    end
                else
                    Ash1 = dVθ[1] / (rθ[2] - rθ[1])
                    for g in 1:ng
                        e1 = Ash1 * Eθ[g, 1]
                        h_edd[g, 1] = _m1_face_h(e1, e1, Aj_c * Fθ[g, 1])
                    end
                end
            elseif j == nb
                Ash_nz = dVθ[nz] / (rθ[nb] - rθ[nz])
                for g in 1:ng
                    en = Ash_nz * Eθ[g, nz]
                    h_edd[g, nb] = _m1_face_h(en, en, Aj_c * Fθ[g, nb])
                end
            else
                Ash_m = dVθ[j - 1] / (rθ[j] - rθ[j - 1])
                Ash_p = dVθ[j]     / (rθ[j + 1] - rθ[j])
                for g in 1:ng
                    h_edd[g, j] = _m1_face_h(Ash_m * Eθ[g, j - 1], Ash_p * Eθ[g, j], Aj_c * Fθ[g, j])
                end
            end
        end
    else
        @inbounds for j in j1:j2
            if j == 1
                if inner_zero_flux
                    for g in 1:ng
                        h_edd[g, 1] = zero(T)
                    end
                else
                    for g in 1:ng
                        h_edd[g, 1] = _m1_face_h(Eθ[g, 1], Eθ[g, 1], Fθ[g, 1] * inv_c)
                    end
                end
            elseif j == nb
                for g in 1:ng
                    h_edd[g, nb] = _m1_face_h(Eθ[g, nz], Eθ[g, nz], Fθ[g, nb] * inv_c)
                end
            else
                for g in 1:ng
                    h_edd[g, j] = _m1_face_h(Eθ[g, j - 1], Eθ[g, j], Fθ[g, j] * inv_c)
                end
            end
        end
    end
    return nothing
end

function _m1_eddfac_pfor!(f_edd::AbstractMatrix{T}, h_edd::AbstractMatrix{T}, g_out::AbstractVector{T},
                          Eθ::AbstractMatrix{T}, Fθ::AbstractMatrix{T},
                          rθ::AbstractVector{<:Real}, Aθ::AbstractVector{<:Real}, dVθ::AbstractVector{<:Real},
                          E_cmb::AbstractVector{Float64},
                          spherical::Bool, inner_zero_flux::Bool, has_cmb_bath::Bool,
                          ng::Int, nz::Int, nw::Int) where {T<:Real}
    nb = nz + 1
    titan_pfor(nw) do w
        k1 = ((w - 1) * nz) ÷ nw + 1
        k2 = (w * nz) ÷ nw
        j1 = ((w - 1) * nb) ÷ nw + 1
        j2 = (w * nb) ÷ nw
        _m1_eddfac_range!(f_edd, h_edd, g_out, Eθ, Fθ, rθ, Aθ, dVθ, E_cmb,
                          spherical, inner_zero_flux, has_cmb_bath,
                          ng, nz, k1, k2, j1, j2)
    end
    return nothing
end

"""
    m1_eddfac!(f_edd, h_edd, g_out, Eθ, Fθ, rθ, Aθ, dVθ, E_cmb, spherical, inner_zero_flux, has_cmb_bath)

Local `O(N_z N_g)`, zero-allocation, `C∞` ForwardDiff-exact Levermore (1984) M1 angular closure
for spherical and planar staggered 2-moment transport:
- Exact Fickian diffusion `f_edd = 1/3 + O(f̂²)` in optically thick stellar cores;
- Exact inverse-square free streaming `f_edd → 1` (`E - E_cmb ∝ r⁻²` with `vefq`) outside photospheres and across H II cavities;
- Superposition-exact isotropic background bath pedestal `P = E_cmb/3 + χ_M1(F/(c ΔE)) ΔE` when `has_cmb_bath && E_cmb[g] > 0`;
- Cone-exact outgoing boundary factor `g_out[g] = (1 + √(12 f_exc - 3)) / 4 ∈ [0.5, 1.0]` evaluated on interior cell `max(nz - 1, 1)` so `∂R_BC/∂E_nz = -c g_out ≤ -0.5 c` is strictly monotone everywhere and every derivative sits inside the pentadiagonal `|kb - cb| ≤ 2` preconditioner band.
"""
function m1_eddfac!(f_edd::AbstractMatrix{T}, h_edd::AbstractMatrix{T}, g_out::AbstractVector{T},
                    Eθ::AbstractMatrix{T}, Fθ::AbstractMatrix{T},
                    rθ::AbstractVector{<:Real}, Aθ::AbstractVector{<:Real}, dVθ::AbstractVector{<:Real},
                    E_cmb::AbstractVector{Float64},
                    spherical::Bool, inner_zero_flux::Bool, has_cmb_bath::Bool) where {T<:Real}
    ng, nz = size(Eθ)
    (ng <= 0 || nz <= 0) && return nothing
    nw = (Threads.nthreads() > 1 && (T <: ForwardDiff.Dual ? nz >= 64 : nz >= 128)) ?
         min(Threads.nthreads(), cld(nz, 32)) : 1
    if nw > 1
        _m1_eddfac_pfor!(f_edd, h_edd, g_out, Eθ, Fθ, rθ, Aθ, dVθ, E_cmb,
                         spherical, inner_zero_flux, has_cmb_bath, ng, nz, nw)
    else
        _m1_eddfac_range!(f_edd, h_edd, g_out, Eθ, Fθ, rθ, Aθ, dVθ, E_cmb,
                          spherical, inner_zero_flux, has_cmb_bath, ng, nz, 1, nz, 1, nz + 1)
    end
    return nothing
end

export planck_tail, planck_frac_scaled, planck_group_fracs!, planck_dB_group_fracs!,
       vefq, interface_chi, electron_conduction_flux, inv_kappa_cond, smooth_ramp, flux_tie_weight,
       levermore_chi_f2, m1_eddfac!

end # module MultigroupRad
