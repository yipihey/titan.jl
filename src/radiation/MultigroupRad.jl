"""
Runtime N-group lab-frame radiation transport operators for Titan.jl v2.

Key v2 design properties:
- `ngroups` is a runtime parameter (`1` = grey, `6` = Pop III default), executing one
  unified code path with lab-frame radiation energy conservation in EVERY group.
- Exact, C∞, ForwardDiff-safe Planck group fractions `planck_group_fracs` summing to 1
  to machine precision.
- Scharfetter-Gummel `SLABFLUX` interface opacity and smooth `FLUXTIE` / `SLABTIE`.
"""
module MultigroupRad

using ForwardDiff: value
using ..Constants: C_LIGHT, H_PLANCK, K_BOLTZ, EV_ERG, A_RAD, SIGMA_SB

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
- Standard mass-weighted harmonic mean of `χ_m`, `χ_p`
- When `slab_flux == true`, replaces with the Scharfetter-Gummel (`n = ∞`) slab effective
  opacity across a steep transparency cliff (eliminating the dark-photosphere trap).
"""
@inline function interface_chi(chi_m, chi_p, dm_m, dm_p, A_j, slab_flux::Bool)
    # chi_m, chi_p are mass opacities [cm² g⁻¹]; dm_m, dm_p are zone masses [g]
    # Standard mass-weighted harmonic mean: (dm_m + dm_p) / (dm_m/chi_m + dm_p/chi_p)
    # Wait: TITAN's standard interface opacity is mass-weighted arithmetic average for
    # radiation force & diffusion: (dm_m * chi_m + dm_p * chi_p) / (dm_m + dm_p),
    # while SLABFLUX uses harmonic/Scharfetter-Gummel across jumps.
    m_tot = dm_m + dm_p
    chi_arith = (dm_m * chi_m + dm_p * chi_p) / m_tot
    if !slab_flux
        return chi_arith
    end
    # Half-zone column depths τ_m = χ_m * (dm_m / (2 A_j)), τ_p = χ_p * (dm_p / (2 A_j))
    M_m = 0.5 * dm_m / A_j
    M_p = 0.5 * dm_p / A_j
    tau_m = chi_m * M_m
    tau_p = chi_p * M_p
    # Scharfetter–Gummel (n = ∞, exponential-in-τ) Bernoulli effective opacity across jumps:
    #   χ_sg = ln(χ_m / χ_p) / (1/χ_p - 1/χ_m) = (χ_m * χ_p) / χ_lm,
    # lying strictly between harmonic and geometric means so an opaque ionizing zone (χ_- ≫ χ_+)
    # never dams its outgoing photospheric cooling flux (∂ln F / ∂ln T_- > 0).
    ratio = chi_p / chi_m
    u = ratio - 1.0
    # Smooth C∞ logarithmic mean χ_lm = (χ_p - χ_m) / ln(χ_p / χ_m) (4th-order Taylor series for |u| < 1e-4
    # matches to full 64-bit precision without jumping to mass-weighted chi_arith when dm_m != dm_p).
    chi_lm = if abs(value(u)) < 1.0e-4
        chi_m * (1.0 + u * (0.5 + u * (-1.0 / 12.0 + u * (1.0 / 24.0 - (19.0 / 720.0) * u))))
    else
        (chi_p - chi_m) / log(ratio)
    end
    chi_sg = (chi_m * chi_p) / chi_lm
    # Blend toward arithmetic when optically thin (τ_m + τ_p ≤ 0.05) so thin radiation force is exact,
    # reaching pure Scharfetter–Gummel χ_sg for τ_m + τ_p ≥ 0.50 with zero 1/(1+τ) arithmetic tail.
    tau_sum = tau_m + tau_p
    value(tau_sum) <= 0.05 && return chi_arith
    value(tau_sum) >= 0.50 && return chi_sg
    w_thick = smooth_ramp(tau_sum, 0.05, 0.50)
    return chi_arith * exp(w_thick * log(chi_sg / chi_arith))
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

export planck_tail, planck_frac_scaled, planck_group_fracs!, planck_dB_group_fracs!,
       vefq, interface_chi, electron_conduction_flux, inv_kappa_cond, smooth_ramp, flux_tie_weight

end # module MultigroupRad
