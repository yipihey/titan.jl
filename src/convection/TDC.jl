"""
Time-Dependent Convection (TDC) module for Titan.jl v2.

Pure, stateless, number-type-generic functions (Float64 and arbitrarily nested
`ForwardDiff.Dual`). Key v2 design properties:
- Uses Titan.jl v2 outward-positive mass flux `dmdt = +A u_rel ρ` sign convention.
- Replaces the non-smooth `w = 0, F = 0` kink in the Fischer–Burmeister complementarity
  function with the C∞ regularized form:
      φ_ε(w, F) = w + F - √(w² + F² + ε²),   ε = fb_eps * c_s,
  eliminating Newton limit cycles at marginal convective core onset (`s5_zams15`).
- Exact Henyey–Vardya–Bodenheimer (1965) thick/thin radiative eddy losses (`tdc_ay`).
- Smooth C∞ Lighthill (1952) / Proudman (1952, Proc. R. Soc. A 214, 119, Eq. 4.11) quadrupole
  acoustic & transonic shock dissipation `(1 + α_lp M_T⁶)` in `tdc_local`, using the isothermal
  gas sound speed `c_{T,gas}² = P_gas / ρ` in the radiative-slip limit (Mihalas & Mihalas 1984 §102).
- Exact telescoping turbulent-gas energy exchange (`tdc_exchange` + `tdc_gas_exchange`).
"""
module TDC

using ..Constants: A_RAD, C_LIGHT
using ..FermiDirac: pval

const AC_CGS   = A_RAD * C_LIGHT # 4 σ_SB [erg cm⁻² s⁻¹ K⁻⁴]
const HENYEY_Y = 1.0 / 3.0

@inline gamma1_inv(α, δ, nad) = α - δ * nad
@inline gamma1(α, δ, nad)     = inv(gamma1_inv(α, δ, nad))

"""
    blob_sup(ΔlnP, Δlnρ, Γ1_b, δ_b, ΔlnP_hs) -> (sup, δ_b)

Ledoux / blob buoyancy superadiabaticity across an interface (differences taken outwards:
zone `k-1 → k`). Unstable (`sup > 0`) when `Δlnρ - ΔlnP / Γ1_b > 0`.
"""
@inline blob_sup(ΔlnP, Δlnρ, Γ1_b, δ_b, ΔlnP_hs) =
    ((Δlnρ - ΔlnP / Γ1_b) / (δ_b * abs(ΔlnP_hs)), δ_b)

Base.@kwdef struct TDCPar{T<:Real}
    A_s::T = 1.0
    A_d::T = 1.0
    A_c::T = 1.0
    α_p::T = 2.0 / 3.0
    α_t::T = 0.01
    α_D::T = 1.0
    α_m::T = 0.0
    # Proudman (1952, Proc. R. Soc. A 214, 119, Eq. 4.16) isotropic Gaussian quadrupole acoustic/shock
    # dissipation α_P = 13.5 converted from 1D longitudinal RMS Mach number u'/c_{s,gas} (with Titan's
    # Kuhfuß e_turb = w² ⟹ P_turb = ρ u'² = (2/3) ρ w² ⟹ u'² = (2/3) w², and c_{s,gas}² = (5/3) P_gas/ρ)
    # to (w, c_{T,gas}² = P_gas/ρ): (13.5 / 2) * (2/3)^(3/2) * (2/5)^3 ≈ 0.23515.
    α_lp::T = 0.5 * 13.5 * (2.0 / 3.0)^1.5 * (2.0 / 5.0)^3
end

@inline _sqrtd(x) = pval(x) > 0.0 ? sqrt(x) : x * NaN

"""
    fb_smooth(w, F, ε) = w + F - √(w² + F² + ε²)

C∞ smoothed Fischer–Burmeister complementarity function (`ε > 0`).
Zero locus: `2 w F = ε²` with `w > 0, F > 0`, collapsing to exact `w ≥ 0, F ≥ 0, w F = 0`
as `ε → 0⁺` while remaining infinitely differentiable at the marginal onset `(w, F) = (0, 0)`.
Uses the cancellation-free rational form when `w + F > 0`.

Measured (s5_zams15, 100 zones, fixed dt): the `ε > 0` solution converges to the exact `ε = 0` discrete
solution (max|ΔT/T| = 3.6e-5, 1.5e-8, 1e-10 for ε = 1e-4, 1e-6, 1e-8; floor = Newton tolerance), and an
`ε = 1e-10` solution is a fixed point of the exact-FB Newton iteration. The solver does NOT use `ε > 0` as a
globalisation: the production TDC row is the exact `ε = 0` function, solved by semismooth Newton (its AD slope is an
element of the generalized Jacobian everywhere, `(1, 0)` on the active branch `w = 0, F ≥ 0`).
"""
@inline function fb_smooth(w, F, ε)
    s2 = w * w + F * F + ε * ε
    # exact corner (w, F) = (0, 0), ε = 0: the value is 0 either way; the AD slope is the active-set element (δw = 0
    # row; `w + F` would give (1, 1)), which is a generalized-Jacobian element of φ (Clarke set {(1-a, 1-b): a²+b² ≤ 1})
    # and is released as soon as the next iterate has F < 0 (slope (1, 2))
    pval(s2) == 0.0 && return w
    s = sqrt(s2)
    wpF = w + F
    if pval(wpF) > 0.0
        return (2.0 * w * F - ε * ε) / (wpF + s)
    end
    return wpF - s
end

"""Exact (ε = 0) Fischer–Burmeister complementarity function for reference/unit tests."""
@inline function fb(w, F)
    s2 = w * w + F * F
    pval(s2) == 0.0 && return w + F
    s = sqrt(s2)
    return pval(F) >= 0.0 ? w - w * w / (F + s) : w + F - s
end

"""
    tdc_ay(ℓ, g, δ, H_P, c_P, ρ, κ, T; y = HENYEY_Y) -> (a, U)

Convective velocity scale `a = ℓ √(g δ / (8 H_P))` [cm s⁻¹] and Henyey–Vardya–Bodenheimer
radiative loss parameter `U = a_rad c T³ κ ℓ / (c_P a (1 + y (κ ρ ℓ)²))`.
"""
@inline function tdc_ay(ℓ, g, δ, H_P, c_P, ρ, κ, T; y::Float64 = HENYEY_Y)
    a = ℓ * _sqrtd(g * δ / (8.0 * H_P))
    ω = κ * ρ * ℓ
    U = AC_CGS * T^3 * κ * ℓ / (c_P * a * (1.0 + y * ω * ω))
    return a, U
end

"""
    tdc_a0_u(ℓ, g, H_P, c_P_rad, ρ, κ, T; y = HENYEY_Y) -> (a0, U0)

δ-free buoyancy velocity scale `a0 = ℓ √(g / (8 H_P))` and radiative eddy loss factor
`U0 = a_rad c T³ κ ℓ / (c_P_rad a0 (1 + y (κ ρ ℓ)²))`. Satisfies the exact algebraic identities
`a0² (δ sup) == a² sup` and `a0 U0 == a U` for all `δ > 0`, while remaining C∞ smooth and free of
`√(δ ≤ 0)` NaNs or `1/δ` poles across non-LTE `δ ≤ 0` interfaces (and preserving `_sqrtd(g / (8 H_P)) = NaN`
rejection on unphysical negative-pressure trial states `H_P ≤ 0`).
"""
@inline function tdc_a0_u(ℓ, g, H_P, c_P_rad, ρ, κ, T; y::Float64 = HENYEY_Y)
    a0 = ℓ * _sqrtd(g / (8.0 * H_P))
    ω  = κ * ρ * ℓ
    U0 = AC_CGS * T^3 * κ * ℓ / (c_P_rad * a0 * (1.0 + y * ω * ω))
    return a0, U0
end

"""Optically thick (Kippenhahn–Weigert) limit of `tdc_ay`."""
@inline function tdc_ay_kw(ℓ, g, δ, H_P, c_P, ρ, κ, T)
    a = ℓ * _sqrtd(g * δ / (8.0 * H_P))
    U = 3.0 * AC_CGS * T^3 / (c_P * ρ * ρ * κ * ℓ * ℓ) * _sqrtd(8.0 * H_P / (g * δ))
    return a, U
end

@inline function tdc_local(w, a, U, sup, ℓ, par::TDCPar, inv_cs2 = zero(w))
    w2   = w * w
    m2   = w2 * inv_cs2
    drag = par.A_d * w2 * (1.0 + par.α_lp * (m2 * m2 * m2))
    return (par.A_s * a * a * (sup - 2.0 * U * w / a) - drag) / ℓ
end

"""
    tdc_flux(w, a, U, sup, ℓ, ρ, c_P, T, H_P, par)

Time-dependent convective enthalpy flux using the parcel thermal-balance temperature excess
`Δ∇(w) = (A_d w / (A_d w + 2 A_s U a)) sup` (Wuchterl & Feuchtinger 1998, A&A 340, 419, Eq. 12;
Paxton et al. 2018, ApJS 234, 34, Eq. 12–13): C¹ smooth across `w = 0`, algebraically identical to
steady-state MLT (`sup - 2 U w / a`) at `tdc_local == 0`, and bounded by radiative eddy damping
(`∝ 1/U`) out of equilibrium (`U ≫ 1`).
"""
@inline function tdc_flux(w, a, U, sup, ℓ, ρ, c_P, T, H_P, par::TDCPar)
    z = zero(w * a * U * sup * ℓ * ρ * c_P * T * H_P)
    pval(w) <= 0.0 && return z
    den = par.A_d * w + 2.0 * par.A_s * U * a
    pval(den) <= 0.0 && return z
    w_eff = (par.A_d * w * w) / den
    return par.A_c * ρ * c_P * T * (ℓ / (2.0 * H_P)) * w_eff * sup
end

@inline tdc_pturb(w1, w2, ρ, par::TDCPar) = par.α_p * ρ * 0.5 * (w1 * w1 + w2 * w2)

@inline tdc_dmix(w, ℓ, par::TDCPar) = (par.α_D / 3.0) * ℓ * w

@inline tdc_mlt_zeta(U, sup) = pval(sup) > 0.0 ? sup / (sqrt(U * U + sup) + U) : zero(sup + U)
@inline tdc_mlt_w(a, U, sup) = a * tdc_mlt_zeta(U, sup)
@inline kw_mlt_flux(ρ, c_P, T, g, δ, ℓ, H_P, U, sup) =
    ρ * c_P * T * sqrt(g * δ) * ℓ * ℓ * tdc_mlt_zeta(U, sup)^3 / (4.0 * sqrt(2.0) * H_P * sqrt(H_P))

"""
Staggered grid geometry for TDC (using Titan.jl v2 outward-positive `dmdt` convention!).
"""
struct TDCGeom{Vr,VA,Vm,Vmo,Vdm,VdV}
    nz::Int
    r::Vr       # interface radii (nz + 1)
    Az::VA      # zone-centre area (nz)
    mzn::Vm     # new zone masses ρ dV (nz)
    mzo::Vmo    # old zone masses (nz)
    dmdt::Vdm   # interface mass flux +A u_rel ρ (nz + 1, POSITIVE OUTWARD)
    dVdt::VdV   # zone volume rate of change (A_{k+1} u_{k+1} - A_k u_k) (nz)
end

struct TDCBack{Va,VU,Vsup,Vell,Vrho,Vellz,Vics2}
    a::Va          # interface (nz + 1)
    U::VU          # interface (nz + 1)
    sup::Vsup      # interface (nz + 1)
    ell::Vell      # interface (nz + 1)
    rhoz::Vrho     # zone (nz)
    ellz::Vellz    # zone (nz)
    inv_cs2::Vics2 # interface ρ_j / P_{gas,j} = 1 / c_{T,gas}² (nz + 1)
end

TDCBack(a, U, sup, ell, rhoz, ellz) =
    TDCBack(a, U, sup, ell, rhoz, ellz, zeros(eltype(a), length(a)))

"""
Upwinded face value of `w` at zone centre `k` between interfaces `k` (`wlo`) and `k+1` (`whi`).
With Titan.jl v2 outward-positive `Φ`: `Φ ≥ 0` flows from `k → k+1` so donor is `wlo`.
"""
@inline function tdc_facew(Φ, wlo, whi, cen::Float64 = 0.0)
    don = pval(Φ) >= 0.0 ? wlo : whi
    return cen == 0.0 ? don : (1.0 - cen) * don + cen * 0.5 * (wlo + whi)
end

"""
    tdc_F!(F, w, wo, G, B, dt, par; cen = 0.0)

Evaluate the TDC operator `F_k` [cm s⁻¹] on interior interfaces `k = 2 .. nz`
(`F[1] = w[1]`, `F[nz+1] = w[nz+1]`), using Titan.jl v2 outward-positive `dmdt`.
"""
function tdc_F!(F, w, wo, G::TDCGeom, B::TDCBack, dt::Float64, par::TDCPar; cen::Float64 = 0.0)
    nz = G.nz; r = G.r; dm = G.dmdt
    F[1] = w[1]
    F[nz + 1] = w[nz + 1]
    @inbounds for k in 2:nz
        mn  = 0.5 * (G.mzn[k - 1] + G.mzn[k])
        mo  = 0.5 * (G.mzo[k - 1] + G.mzo[k])
        Φh  = 0.5 * (dm[k] + dm[k + 1])
        Φl  = 0.5 * (dm[k - 1] + dm[k])
        wbh = tdc_facew(Φh, w[k],     w[k + 1], cen)
        wbl = tdc_facew(Φl, w[k - 1], w[k],     cen)
        # Outward-positive continuity: (mn - mo) + dt*(Φh - Φl) = 0
        adv = ((mn * w[k] - mo * wo[k]) + dt * (Φh * wbh - Φl * wbl) -
               w[k] * ((mn - mo) + dt * (Φh - Φl))) / mn
        gh  = (w[k + 1] - w[k]) / (r[k + 1] - r[k])
        gl  = (w[k] - w[k - 1]) / (r[k] - r[k - 1])
        gc  = (w[k + 1] - w[k - 1]) / (r[k + 1] - r[k - 1])
        Gh  = par.α_t * B.rhoz[k]     * B.ellz[k]     * 0.5 * (w[k] + w[k + 1]) * gh
        Gl  = par.α_t * B.rhoz[k - 1] * B.ellz[k - 1] * 0.5 * (w[k - 1] + w[k]) * gl
        dif = (G.Az[k] * Gh - G.Az[k - 1] * Gl) / mn + par.α_t * B.ell[k] * (gc * gc)
        F[k] = adv - dt * dif - dt * tdc_local(w[k], B.a[k], B.U[k], B.sup[k], B.ell[k], par, B.inv_cs2[k])
    end
    return F
end

"""Evaluate smoothed complementarity residual `φ_k = fb_smooth(w_k, F_k, eps_k)`."""
function tdc_rows!(φ, w, wo, G::TDCGeom, B::TDCBack, dt::Float64, par::TDCPar,
                   eps_vec::AbstractVector; cen::Float64 = 0.0)
    F = similar(φ)
    tdc_F!(F, w, wo, G, B, dt, par; cen)
    nz = G.nz
    φ[1] = w[1]
    φ[nz + 1] = w[nz + 1]
    @inbounds for k in 2:nz
        φ[k] = fb_smooth(w[k], F[k], eps_vec[k])
    end
    return φ
end

"""
    tdc_exchange(w, wo, G, B, dt, par; cen = 0.0, Ptc = nothing) -> (Q, parts)

Realised exchange `Q_k` [erg s⁻¹] from gas internal energy into turbulent kinetic energy
`e_turb = w²` per interface CV (`k = 1 .. nz + 1`). Telescopes identically:
    `Δt Σ_k Q_k = Δ(Σ_k M_k w_k²) + Δt Σ_j P_{t,j} dVdt_j`.
"""
function tdc_exchange(w, wo, G::TDCGeom, B::TDCBack, dt::Float64, par::TDCPar;
                      cen::Float64 = 0.0, Ptc = nothing)
    nz = G.nz; r = G.r; dm = G.dmdt
    T  = promote_type(eltype(w), eltype(wo), eltype(G.mzn), eltype(G.dVdt))
    Fe = zeros(T, nz)
    Fd = zeros(T, nz)
    Pt = zeros(T, nz)
    @inbounds for j in 1:nz
        Φ     = 0.5 * (dm[j] + dm[j + 1])
        wb    = tdc_facew(Φ, w[j], w[j + 1], cen)
        # Outward-positive turbulent energy flux Fe = +Φ wb²
        Fe[j] = Φ * wb * wb
        Fd[j] = -par.α_t * G.Az[j] * B.rhoz[j] * B.ellz[j] * 0.5 * (w[j] + w[j + 1]) *
                (w[j + 1] * w[j + 1] - w[j] * w[j]) / (r[j + 1] - r[j])
        Pt[j] = tdc_pturb(w[j], w[j + 1], B.rhoz[j], par)
    end
    Q    = zeros(T, nz + 1)
    dedt = zeros(T, nz + 1)
    pdv  = zeros(T, nz + 1)
    Pc   = Ptc === nothing ? Pt : Ptc
    @inbounds for k in 1:(nz + 1)
        mn = 0.5 * ((k > 1 ? G.mzn[k - 1] : zero(eltype(G.mzn))) + (k <= nz ? G.mzn[k] : zero(eltype(G.mzn))))
        mo = 0.5 * ((k > 1 ? G.mzo[k - 1] : zero(eltype(G.mzo))) + (k <= nz ? G.mzo[k] : zero(eltype(G.mzo))))
        dedt[k] = (mn * w[k] * w[k] - mo * wo[k] * wo[k]) / dt
        fhe = k <= nz ? (Fe[k] + Fd[k]) : zero(T)
        fle = k > 1   ? (Fe[k - 1] + Fd[k - 1]) : zero(T)
        pdv[k] = 0.5 * ((k > 1 ? Pc[k - 1] * G.dVdt[k - 1] : zero(T)) +
                        (k <= nz ? Pc[k] * G.dVdt[k] : zero(T)))
        Q[k] = dedt[k] + (fhe - fle) + pdv[k]
    end
    return Q, (Fe = Fe, Fd = Fd, Pt = Pt, dedt = dedt, pdv = pdv)
end

"""Distribute interface turbulent exchange `Q` to gas zones so `Σ_j gas_j = -Σ_k Q_k` identically."""
function tdc_gas_exchange(Q)
    nz = length(Q) - 1
    g = [-0.5 * (Q[j] + Q[j + 1]) for j in 1:nz]
    g[1]  -= 0.5 * Q[1]
    g[nz] -= 0.5 * Q[nz + 1]
    return g
end

"""Verify telescoping turbulent energy budget to round-off."""
function tdc_budget_check(Q, w, wo, G::TDCGeom, B::TDCBack, dt::Float64, par::TDCPar)
    nz = G.nz
    mn = [0.5 * ((k > 1 ? G.mzn[k - 1] : 0.0) + (k <= nz ? G.mzn[k] : 0.0)) for k in 1:(nz + 1)]
    mo = [0.5 * ((k > 1 ? G.mzo[k - 1] : 0.0) + (k <= nz ? G.mzo[k] : 0.0)) for k in 1:(nz + 1)]
    EN = sum(mn .* w .^ 2)
    Eo = sum(mo .* wo .^ 2)
    pdv = sum(tdc_pturb(w[j], w[j + 1], B.rhoz[j], par) * G.dVdt[j] for j in 1:nz)
    resid = dt * sum(Q) - (EN - Eo) - dt * pdv
    return resid, EN + Eo + dt * sum(abs, Q)
end

export AC_CGS, HENYEY_Y, gamma1_inv, gamma1, blob_sup,
       TDCPar, TDCGeom, TDCBack, fb, fb_smooth,
       tdc_ay, tdc_a0_u, tdc_ay_kw, tdc_local, tdc_flux, tdc_pturb, tdc_dmix,
       tdc_mlt_zeta, tdc_mlt_w, kw_mlt_flux, tdc_facew,
       tdc_F!, tdc_rows!, tdc_exchange, tdc_gas_exchange, tdc_budget_check

end # module TDC
