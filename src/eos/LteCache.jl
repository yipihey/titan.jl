"""
Self-generated C² bicubic B-spline LTE table cache built directly from `FreeEnergyEOS.eos_lte`.

Design invariants:
- `u_off` is computed per table as `max(u_offset(X), -minimum(e_grid) + 1e12)` and stored in
  the HDF5 attributes so `e + u_off > 0` strictly across the entire table with zero floor clamps.
- `lte_eos` and `lte_eos_table_derivs` use the exact same C² smootherstep transition into
  analytic `FreeEnergyEOS.eos_full_ion` above `log10(T) ∈ [6.3, 6.6]` or `log10(ρ) ∈ [1.5, 2.0]`
  and exact ideal-gas `p ∝ ρ` continuation below `tab.lρ0`, with zero nested ForwardDiff.
"""
module LteCache

using LinearAlgebra
using ForwardDiff
using HDF5
using ..Constants: M_H, M_HE
using ..FermiDirac: pval
using ..FreeEnergyEOS: u_offset, equilibrate, _pes_from_z, eos_full_ion, eos_full_ion_nuc,
                       DEFAULT_HSPAR, HSPar

function _bspline1d_prefilter(y::AbstractVector{Float64})
    n = length(y)
    c = zeros(Float64, n + 2)
    if n == 1
        c .= y[1]; return c
    elseif n == 2
        c[2] = y[1]; c[3] = y[2]; c[1] = 2.0 * c[2] - c[3]; c[4] = 2.0 * c[3] - c[2]; return c
    end
    m = n - 2
    dl = ones(Float64, m - 1); d = fill(4.0, m); du = ones(Float64, m - 1)
    rhs = [6.0 * y[i] for i in 2:(n - 1)]
    rhs[1] -= y[1]; rhs[end] -= y[n]
    sol = Tridiagonal(dl, d, du) \ rhs
    c[2] = y[1]; c[n + 1] = y[n]
    @inbounds for i in 1:m; c[i + 2] = sol[i]; end
    c[1] = 2.0 * c[2] - c[3]
    c[n + 2] = 2.0 * c[n + 1] - c[n]
    return c
end

function _bspline2d_prefilter(A::Matrix{Float64})
    n, m = size(A)
    tmp = zeros(Float64, n + 2, m)
    for j in 1:m
        tmp[:, j] .= _bspline1d_prefilter(view(A, :, j))
    end
    C = zeros(Float64, n + 2, m + 2)
    for i in 1:(n + 2)
        C[i, :] .= _bspline1d_prefilter(view(tmp, i, :))
    end
    return C
end

@inline function _bs3(c0, c1, c2, c3, t)
    om = 1.0 - t; t2 = t * t; t3 = t2 * t
    return ((om * om * om) * c0 + (3.0 * t3 - 6.0 * t2 + 4.0) * c1 +
            (-3.0 * t3 + 3.0 * t2 + 3.0 * t + 1.0) * c2 + t3 * c3) / 6.0
end

@inline function bspline2d(C::Matrix{Float64}, x, y)
    n = size(C, 1) - 2; m = size(C, 2) - 2
    xc = clamp(x, 1.0, Float64(n)); yc = clamp(y, 1.0, Float64(m))
    i = clamp(floor(Int, pval(xc)), 1, n - 1); tx = xc - i
    j = clamp(floor(Int, pval(yc)), 1, m - 1); ty = yc - j
    @inbounds begin
        r0 = _bs3(C[i,     j], C[i,     j + 1], C[i,     j + 2], C[i,     j + 3], ty)
        r1 = _bs3(C[i + 1, j], C[i + 1, j + 1], C[i + 1, j + 2], C[i + 1, j + 3], ty)
        r2 = _bs3(C[i + 2, j], C[i + 2, j + 1], C[i + 2, j + 2], C[i + 2, j + 3], ty)
        r3 = _bs3(C[i + 3, j], C[i + 3, j + 1], C[i + 3, j + 2], C[i + 3, j + 3], ty)
    end
    return _bs3(r0, r1, r2, r3, tx)
end

struct LTETable
    X::Float64
    Y::Float64
    Z::Float64
    u_off::Float64
    lρ0::Float64; dlρ::Float64; nρ::Int
    lT0::Float64; dlT::Float64; nT::Int
    c_lp::Matrix{Float64}
    c_lus::Matrix{Float64}
    c_fH2::Matrix{Float64}
    c_xHp::Matrix{Float64}
    c_zHe1::Matrix{Float64}
    c_zHe2::Matrix{Float64}
end

"""
    build_lte_table(; X=0.75, Y=0.25, Z=0.0, lρ0=-20.0, lρ1=2.0, dlρ=0.1, lT0=1.5, lT1=6.6, dlT=0.05)

Build an immutable C² bicubic B-spline LTE table directly from `FreeEnergyEOS.equilibrate`.
Fails loudly if any `(ρ, T)` grid node fails to converge (`!eq.ok`).
"""
function build_lte_table(; X::Float64 = 0.75, Y::Float64 = 0.25, Z::Float64 = 0.0,
                         lρ0::Float64 = -20.0, lρ1::Float64 = 2.0, dlρ::Float64 = 0.1,
                         lT0::Float64 = 1.5, lT1::Float64 = 6.6, dlT::Float64 = 0.05,
                         par::HSPar = DEFAULT_HSPAR)
    nρ = round(Int, (lρ1 - lρ0) / dlρ) + 1
    nT = round(Int, (lT1 - lT0) / dlT) + 1
    lp   = zeros(Float64, nρ, nT)
    eraw = zeros(Float64, nρ, nT)
    fH2  = zeros(Float64, nρ, nT)
    xHp  = zeros(Float64, nρ, nT)
    zHe1 = zeros(Float64, nρ, nT)
    zHe2 = zeros(Float64, nρ, nT)

    Threads.@threads for j in 1:nT
        T = 10.0^(lT0 + (j - 1) * dlT)
        z_prev = nothing
        for i in 1:nρ
            ρ = 10.0^(lρ0 + (i - 1) * dlρ)
            eq = (ρ > 0.2 && T < 2e5) ? equilibrate(ρ, T; X, Y, Z, par) :
                                        equilibrate(ρ, T; X, Y, Z, z0 = z_prev, par)
            if !eq.ok
                eq = equilibrate(ρ, T; X, Y, Z, par)
            end
            eq.ok || error("LteCache.build_lte_table: FreeEnergyEOS.equilibrate failed to converge at " *
                           "ρ=$ρ, T=$T (X=$X, Y=$Y, Z=$Z, rnorm=$(eq.rnorm))")
            z_prev = eq.z
            p_, e_, _ = _pes_from_z(ρ, T, eq.z, X, Y, Z; par)
            nH_tot = ρ * X / M_H
            lp[i, j]   = log10(p_)
            eraw[i, j] = e_
            fH2[i, j]  = nH_tot > 0.0 ? 2.0 * eq.nH2 / nH_tot : 0.0
            xHp[i, j]  = nH_tot > 0.0 ? eq.nHp / nH_tot : 0.0
            zHe1[i, j] = nH_tot > 0.0 ? eq.nHep / nH_tot : 0.0
            zHe2[i, j] = nH_tot > 0.0 ? eq.nHepp / nH_tot : 0.0
        end
    end

    # Choose energy shift strictly above -minimum(eraw) so log10(e + u_off) is strictly positive
    u_off = max(u_offset(X), -minimum(eraw) + 1.0e12)
    lus   = log10.(eraw .+ u_off)

    return LTETable(
        X, Y, Z, u_off,
        lρ0, dlρ, nρ, lT0, dlT, nT,
        _bspline2d_prefilter(lp),
        _bspline2d_prefilter(lus),
        _bspline2d_prefilter(fH2),
        _bspline2d_prefilter(xHp),
        _bspline2d_prefilter(zHe1),
        _bspline2d_prefilter(zHe2),
    )
end

@inline _gx(t::LTETable, lρ) = (lρ - t.lρ0) / t.dlρ + 1.0
@inline _gy(t::LTETable, lT) = (lT - t.lT0) / t.dlT + 1.0

@inline function _smoother5_val_deriv(x)
    xv = pval(x)
    if xv <= 0.0
        return zero(x), zero(x)
    elseif xv >= 1.0
        return one(x), zero(x)
    end
    x2 = x * x
    v  = x2 * x * (10.0 - 15.0 * x + 6.0 * x2)
    d  = 30.0 * x2 * (1.0 - x) * (1.0 - x)
    return v, d
end

@inline _smoother5(x) = _smoother5_val_deriv(x)[1]

"""
    lte_eos(tab::LTETable, ρ, T) -> (u, p)

Evaluate C² B-spline LTE `(u [erg g⁻¹], p [dyn cm⁻²])`, transitioning smoothly into analytic
`FreeEnergyEOS.eos_full_ion` across `log10(T) ∈ [6.3, 6.6]` or `log10(ρ) ∈ [1.5, 2.0]` (where
`equilibrate` is Mott pressure-ionized and agrees with `eos_full_ion` to `< 10⁻⁸` at `log10(ρ)=2`).
"""
function lte_eos(tab::LTETable, ρ, T)
    lT  = log10(T)
    lρ  = log10(ρ)
    lTv = pval(lT)
    lρv = pval(lρ)
    if lTv >= 6.6 || lρv >= 2.0
        return eos_full_ion(ρ, T, tab.X, tab.Y, tab.Z)
    end
    x = _gx(tab, lρ); y = _gy(tab, lT)
    u_tab = 10.0^bspline2d(tab.c_lus, x, y) - tab.u_off
    lp_val = bspline2d(tab.c_lp, x, y)
    if lρv < tab.lρ0
        lp_val += (lρ - tab.lρ0)
    end
    p_tab = 10.0^lp_val
    if lTv <= 6.3 && lρv <= 1.5
        return u_tab, p_tab
    end
    wT = _smoother5((lT - 6.3) / 0.3)
    wρ = _smoother5((lρ - 1.5) / 0.5)
    w  = 1.0 - (1.0 - wT) * (1.0 - wρ)
    u_fi, p_fi = eos_full_ion(ρ, T, tab.X, tab.Y, tab.Z)
    return (1.0 - w) * u_tab + w * u_fi, (1.0 - w) * p_tab + w * p_fi
end

"""
    lte_eos_nuc(tab::LTETable, ρ, T, Y_nuc, Z_nuc, A_nuc) -> (u, p)

Single-transition C² B-spline LTE EOS for nuclear-composition states: uses the exact same
`[6.3, 6.6]` / `[1.5, 2.0]` smootherstep window ONCE (never double-blended!) to transition
from the B-spline table directly into `eos_full_ion_nuc(ρ, T, Y_nuc, Z_nuc, A_nuc)`.
"""
function lte_eos_nuc(tab::LTETable, ρ, T, Y_nuc::AbstractVector,
                     Z_nuc::AbstractVector{Float64}, A_nuc::AbstractVector{Float64})
    lT  = log10(T)
    lρ  = log10(ρ)
    lTv = pval(lT)
    lρv = pval(lρ)
    if lTv >= 6.6 || lρv >= 2.0
        return eos_full_ion_nuc(ρ, T, Y_nuc, Z_nuc, A_nuc)
    end
    x = _gx(tab, lρ); y = _gy(tab, lT)
    u_tab = 10.0^bspline2d(tab.c_lus, x, y) - tab.u_off
    lp_val = bspline2d(tab.c_lp, x, y)
    if lρv < tab.lρ0
        lp_val += (lρ - tab.lρ0)
    end
    p_tab = 10.0^lp_val
    if lTv <= 6.3 && lρv <= 1.5
        return u_tab, p_tab
    end
    wT = _smoother5((lT - 6.3) / 0.3)
    wρ = _smoother5((lρ - 1.5) / 0.5)
    w  = 1.0 - (1.0 - wT) * (1.0 - wρ)
    u_fi, p_fi = eos_full_ion_nuc(ρ, T, Y_nuc, Z_nuc, A_nuc)
    return (1.0 - w) * u_tab + w * u_fi, (1.0 - w) * p_tab + w * p_fi
end

@inline function _bs3_d(c0, c1, c2, c3, t)
    om = 1.0 - t; t2 = t * t; t3 = t2 * t
    v = ((om * om * om) * c0 + (3.0 * t3 - 6.0 * t2 + 4.0) * c1 +
         (-3.0 * t3 + 3.0 * t2 + 3.0 * t + 1.0) * c2 + t3 * c3) / 6.0
    d = (-0.5 * om * om) * c0 + (1.5 * t2 - 2.0 * t) * c1 +
        (-1.5 * t2 + t + 0.5) * c2 + (0.5 * t2) * c3
    return v, d
end

"""Evaluate 2D C² cubic B-spline value and exact partial derivatives `(v, dv_dx, dv_dy)` (zero nested AD)."""
@inline function bspline2d_val_grad(C::Matrix{Float64}, x, y)
    n = size(C, 1) - 2; m = size(C, 2) - 2
    xv = pval(x); yv = pval(y)
    in_x = 1.0 <= xv <= Float64(n)
    in_y = 1.0 <= yv <= Float64(m)
    xc = clamp(x, 1.0, Float64(n)); yc = clamp(y, 1.0, Float64(m))
    i = clamp(floor(Int, pval(xc)), 1, n - 1); tx = xc - i
    j = clamp(floor(Int, pval(yc)), 1, m - 1); ty = yc - j
    @inbounds begin
        r0, dr0 = _bs3_d(C[i,     j], C[i,     j + 1], C[i,     j + 2], C[i,     j + 3], ty)
        r1, dr1 = _bs3_d(C[i + 1, j], C[i + 1, j + 1], C[i + 1, j + 2], C[i + 1, j + 3], ty)
        r2, dr2 = _bs3_d(C[i + 2, j], C[i + 2, j + 1], C[i + 2, j + 2], C[i + 2, j + 3], ty)
        r3, dr3 = _bs3_d(C[i + 3, j], C[i + 3, j + 1], C[i + 3, j + 2], C[i + 3, j + 3], ty)
    end
    v, dv_dx = _bs3_d(r0, r1, r2, r3, tx)
    dv_dy    = _bs3(dr0, dr1, dr2, dr3, tx)
    return v, (in_x ? dv_dx : zero(dv_dx)), (in_y ? dv_dy : zero(dv_dy))
end

struct _FullIonMap
    X::Float64
    Y::Float64
    Z::Float64
end
@inline function (m::_FullIonMap)(z::AbstractVector)
    u, p = eos_full_ion(z[1], z[2], m.X, m.Y, m.Z)
    return [u, p]
end

function _eos_full_ion_derivs(ρ::D, T::D, X::Float64, Y::Float64, Z::Float64) where {D<:Real}
    m = _FullIonMap(X, Y, Z)
    v = Float64[pval(ρ), pval(T)]
    cfg = ForwardDiff.JacobianConfig(m, v, ForwardDiff.Chunk{2}())
    J0 = ForwardDiff.jacobian(m, v, cfg) # 2×2: [du/dρ du/dT; dp/dρ dp/dT]
    if !(D <: ForwardDiff.Dual)
        u0, p0 = eos_full_ion(v[1], v[2], X, Y, Z)
        return (u0, p0, J0[1, 1], J0[1, 2], J0[2, 1], J0[2, 2])
    end
    # 1-level outer Dual lift: (u, p) via native 1-level eos_full_ion,
    # directional derivatives of J0 via central FD (h=1e-6) along active outer lanes
    u_D, p_D = eos_full_ion(ρ, T, X, Y, Z)
    C = ForwardDiff.npartials(D)
    Pρ = ForwardDiff.partials(ρ); PT = ForwardDiff.partials(T)
    dJ = zeros(Float64, 2, 2, C)
    @inbounds for c in 1:C
        p1 = Pρ[c]; p2 = PT[c]
        rn = max(abs(p1) / max(abs(v[1]), 1e-30), abs(p2) / max(abs(v[2]), 1e-30))
        rn == 0.0 && continue
        h = 1.0e-6 / rn
        Jp = ForwardDiff.jacobian(m, Float64[v[1] + h * p1, v[2] + h * p2], cfg)
        Jm = ForwardDiff.jacobian(m, Float64[v[1] - h * p1, v[2] - h * p2], cfg)
        inv2h = 0.5 / h
        for j in 1:2, i in 1:2
            dJ[i, j, c] = (Jp[i, j] - Jm[i, j]) * inv2h
        end
    end
    @inline liftJ(i, j) = D(J0[i, j], ForwardDiff.Partials(ntuple(c -> @inbounds(dJ[i, j, c]), Val(C))))
    return (u_D, p_D, liftJ(1, 1), liftJ(1, 2), liftJ(2, 1), liftJ(2, 2))
end

"""
    lte_eos_table_derivs(tab::LTETable, ρ, T) -> (u, p, du_dρ, du_dT, dp_dρ, dp_dT)

Analytical value and first derivatives matching `lte_eos(tab, ρ, T)` identically
across the entire `(ρ, T)` domain (table interior, low-ρ ideal continuation, smooth C²
transition `[6.3, 6.6]` / `[1.5, 2.0]`, and high-T/ρ `eos_full_ion`) with zero nested ForwardDiff.
"""
function lte_eos_table_derivs(tab::LTETable, ρ, T)
    lρ  = log10(ρ); lT = log10(T)
    lρv = pval(lρ); lTv = pval(lT)
    if lTv >= 6.6 || lρv >= 2.0
        return _eos_full_ion_derivs(ρ, T, tab.X, tab.Y, tab.Z)
    end
    x  = _gx(tab, lρ); y = _gy(tab, lT)
    lus, dlus_dx, dlus_dy = bspline2d_val_grad(tab.c_lus, x, y)
    lp,  dlp_dx,  dlp_dy  = bspline2d_val_grad(tab.c_lp,  x, y)
    if lρv < tab.lρ0
        lp     += (lρ - tab.lρ0)
        dlp_dx  = tab.dlρ * one(dlp_dx) # exact ideal-gas d(log10 P)/d(log10 ρ) = 1
    end
    us = 10.0^lus
    u_t = us - tab.u_off
    p_t = 10.0^lp
    du_t_dρ = us * dlus_dx / (tab.dlρ * ρ)
    du_t_dT = us * dlus_dy / (tab.dlT * T)
    dp_t_dρ = p_t * dlp_dx / (tab.dlρ * ρ)
    dp_t_dT = p_t * dlp_dy / (tab.dlT * T)
    if lTv <= 6.3 && lρv <= 1.5
        return (u_t, p_t, du_t_dρ, du_t_dT, dp_t_dρ, dp_t_dT)
    end
    u_f, p_f, du_f_dρ, du_f_dT, dp_f_dρ, dp_f_dT = _eos_full_ion_derivs(ρ, T, tab.X, tab.Y, tab.Z)
    wT, dwT_ds = _smoother5_val_deriv((lT - 6.3) / 0.3)
    wρ, dwρ_ds = _smoother5_val_deriv((lρ - 1.5) / 0.5)
    inv_ln10 = 1.0 / log(10.0)
    dw_dT = (1.0 - wρ) * dwT_ds * (inv_ln10 / (0.3 * T))
    dw_dρ = (1.0 - wT) * dwρ_ds * (inv_ln10 / (0.5 * ρ))
    w  = 1.0 - (1.0 - wT) * (1.0 - wρ)
    om = 1.0 - w
    u  = om * u_t + w * u_f
    p  = om * p_t + w * p_f
    du_dρ = om * du_t_dρ + w * du_f_dρ + dw_dρ * (u_f - u_t)
    du_dT = om * du_t_dT + w * du_f_dT + dw_dT * (u_f - u_t)
    dp_dρ = om * dp_t_dρ + w * dp_f_dρ + dw_dρ * (p_f - p_t)
    dp_dT = om * dp_t_dT + w * dp_f_dT + dw_dT * (p_f - p_t)
    return (u, p, du_dρ, du_dT, dp_dρ, dp_dT)
end

struct _FullIonNucMap
    Y_f::Vector{Float64}
    Z_nuc::Vector{Float64}
    A_nuc::Vector{Float64}
end
@inline function (m::_FullIonNucMap)(z::AbstractVector)
    u, p = eos_full_ion_nuc(z[1], z[2], m.Y_f, m.Z_nuc, m.A_nuc)
    return [u, p]
end

"""
    eos_full_ion_nuc_derivs(ρ, T, Y_nuc, Z_nuc, A_nuc) -> (u, p, du_dρ, du_dT, dp_dρ, dp_dT)

Exact value and first `(ρ, T)` derivatives matching `eos_full_ion_nuc` (including PC00/KSDT14
Coulomb and relativistic `e±` pairs), with 1-level outer `ForwardDiff.Dual` lift (central FD
`h = 1e-6` along active outer lanes for `(ρ, T, Y_nuc)` — zero nested Duals).
"""
function eos_full_ion_nuc_derivs(ρ::D, T::D, Y_nuc::AbstractVector,
                                 Z_nuc::Vector{Float64}, A_nuc::Vector{Float64}) where {D<:Real}
    ny  = length(Y_nuc)
    Y_f = Float64[pval(Y_nuc[i]) for i in 1:ny]
    m0  = _FullIonNucMap(Y_f, Z_nuc, A_nuc)
    v   = Float64[pval(ρ), pval(T)]
    cfg = ForwardDiff.JacobianConfig(m0, v, ForwardDiff.Chunk{2}())
    J0  = ForwardDiff.jacobian(m0, v, cfg)
    if !(D <: ForwardDiff.Dual)
        u0, p0 = eos_full_ion_nuc(v[1], v[2], Y_f, Z_nuc, A_nuc)
        return (u0, p0, J0[1, 1], J0[1, 2], J0[2, 1], J0[2, 2])
    end
    u_D, p_D = eos_full_ion_nuc(ρ, T, Y_nuc, Z_nuc, A_nuc)
    C = ForwardDiff.npartials(D)
    Pρ = ForwardDiff.partials(ρ); PT = ForwardDiff.partials(T)
    has_y_dual = eltype(Y_nuc) <: ForwardDiff.Dual
    dJ = zeros(Float64, 2, 2, C)
    Yp = has_y_dual ? similar(Y_f) : Y_f
    Ym = has_y_dual ? similar(Y_f) : Y_f
    @inbounds for c in 1:C
        p1 = Pρ[c]; p2 = PT[c]
        rn = max(abs(p1) / max(abs(v[1]), 1e-30), abs(p2) / max(abs(v[2]), 1e-30))
        if has_y_dual
            for i in 1:ny
                pi = ForwardDiff.partials(Y_nuc[i])[c]
                pi == 0.0 && continue
                rn = max(rn, abs(pi) / max(abs(Y_f[i]), 1e-12))
            end
        end
        rn == 0.0 && continue
        h = 1.0e-6 / rn
        if has_y_dual
            for i in 1:ny
                dy = h * ForwardDiff.partials(Y_nuc[i])[c]
                Yp[i] = max(Y_f[i] + dy, 0.0)
                Ym[i] = max(Y_f[i] - dy, 0.0)
            end
            Jp = ForwardDiff.jacobian(_FullIonNucMap(Yp, Z_nuc, A_nuc), Float64[v[1] + h * p1, v[2] + h * p2], cfg)
            Jm = ForwardDiff.jacobian(_FullIonNucMap(Ym, Z_nuc, A_nuc), Float64[v[1] - h * p1, v[2] - h * p2], cfg)
        else
            Jp = ForwardDiff.jacobian(m0, Float64[v[1] + h * p1, v[2] + h * p2], cfg)
            Jm = ForwardDiff.jacobian(m0, Float64[v[1] - h * p1, v[2] - h * p2], cfg)
        end
        inv2h = 0.5 / h
        for j in 1:2, i in 1:2
            dJ[i, j, c] = (Jp[i, j] - Jm[i, j]) * inv2h
        end
    end
    @inline liftJ(i, j) = D(J0[i, j], ForwardDiff.Partials(ntuple(c -> @inbounds(dJ[i, j, c]), Val(C))))
    return (u_D, p_D, liftJ(1, 1), liftJ(1, 2), liftJ(2, 1), liftJ(2, 2))
end

"""
    lte_eos_nuc_table_derivs(tab, ρ, T, Y_nuc, Z_nuc, A_nuc) -> (u, p, du_dρ, du_dT, dp_dρ, dp_dT)

Value and first `(ρ, T)` derivatives matching `lte_eos_nuc` identically across the table interior,
smooth `[6.3, 6.6]` / `[1.5, 2.0]` transition, and high-T/ρ `eos_full_ion_nuc`.
"""
function lte_eos_nuc_table_derivs(tab::LTETable, ρ, T, Y_nuc::AbstractVector,
                                  Z_nuc::Vector{Float64}, A_nuc::Vector{Float64})
    lρ  = log10(ρ); lT = log10(T)
    lρv = pval(lρ); lTv = pval(lT)
    if lTv >= 6.6 || lρv >= 2.0
        return eos_full_ion_nuc_derivs(ρ, T, Y_nuc, Z_nuc, A_nuc)
    end
    x  = _gx(tab, lρ); y = _gy(tab, lT)
    lus, dlus_dx, dlus_dy = bspline2d_val_grad(tab.c_lus, x, y)
    lp,  dlp_dx,  dlp_dy  = bspline2d_val_grad(tab.c_lp,  x, y)
    if lρv < tab.lρ0
        lp     += (lρ - tab.lρ0)
        dlp_dx  = tab.dlρ * one(dlp_dx)
    end
    us = 10.0^lus
    u_t = us - tab.u_off
    p_t = 10.0^lp
    du_t_dρ = us * dlus_dx / (tab.dlρ * ρ)
    du_t_dT = us * dlus_dy / (tab.dlT * T)
    dp_t_dρ = p_t * dlp_dx / (tab.dlρ * ρ)
    dp_t_dT = p_t * dlp_dy / (tab.dlT * T)
    if lTv <= 6.3 && lρv <= 1.5
        return (u_t, p_t, du_t_dρ, du_t_dT, dp_t_dρ, dp_t_dT)
    end
    u_f, p_f, du_f_dρ, du_f_dT, dp_f_dρ, dp_f_dT = eos_full_ion_nuc_derivs(ρ, T, Y_nuc, Z_nuc, A_nuc)
    wT, dwT_ds = _smoother5_val_deriv((lT - 6.3) / 0.3)
    wρ, dwρ_ds = _smoother5_val_deriv((lρ - 1.5) / 0.5)
    inv_ln10 = 1.0 / log(10.0)
    dw_dT = (1.0 - wρ) * dwT_ds * (inv_ln10 / (0.3 * T))
    dw_dρ = (1.0 - wT) * dwρ_ds * (inv_ln10 / (0.5 * ρ))
    w  = 1.0 - (1.0 - wT) * (1.0 - wρ)
    om = 1.0 - w
    u  = om * u_t + w * u_f
    p  = om * p_t + w * p_f
    du_dρ = om * du_t_dρ + w * du_f_dρ + dw_dρ * (u_f - u_t)
    du_dT = om * du_t_dT + w * du_f_dT + dw_dT * (u_f - u_t)
    dp_dρ = om * dp_t_dρ + w * dp_f_dρ + dw_dρ * (p_f - p_t)
    dp_dT = om * dp_t_dT + w * dp_f_dT + dw_dT * (p_f - p_t)
    return (u, p, du_dρ, du_dT, dp_dρ, dp_dT)
end

"""LTE composition `(xHp, xH2, nHep/nH, nHepp/nH)` from `tab::LTETable`."""
function lte_composition(tab::LTETable, ρ, T)
    lT = log10(T); lρ = log10(ρ)
    yHe = tab.X > 0.0 ? (tab.Y / M_HE) / (tab.X / M_H) : 0.0
    if pval(lT) >= 6.6
        o = one(ρ * T); z = zero(ρ * T)
        return (tab.X > 0.0 ? o : z, z, z, yHe * o)
    end
    x = _gx(tab, lρ); y = _gy(tab, lT)
    xp = clamp(bspline2d(tab.c_xHp, x, y), zero(ρ * T), one(ρ * T))
    f2 = clamp(bspline2d(tab.c_fH2, x, y), zero(ρ * T), one(ρ * T))
    z1 = clamp(bspline2d(tab.c_zHe1, x, y), zero(ρ * T), yHe * one(ρ * T))
    z2 = clamp(bspline2d(tab.c_zHe2, x, y), zero(ρ * T), yHe * one(ρ * T))
    return (xp, 0.5 * f2, z1, z2)
end

# Thread-safe memoization + physics-versioned HDF5 cache in data/ (zero ENV!)
const _LTE_CACHE     = Dict{Tuple{Int,Int,Int},LTETable}()
const _LTE_LOCK      = ReentrantLock()
const _DATA_DIR      = normpath(joinpath(@__DIR__, "..", "..", "data"))
const _LTE_CACHE_VER = "v4_chianti_dr10_dt05"

function _lte_cache_file(key::Tuple{Int,Int,Int})
    return joinpath(_DATA_DIR, "fe_lte_X$(key[1])_Y$(key[2])_Z$(key[3])_$(_LTE_CACHE_VER).h5")
end

function _save_lte_h5(path::String, t::LTETable)
    mkpath(dirname(path))
    tmp = path * ".tmp.$(getpid())"
    try
        h5open(tmp, "w") do f
            attrs(f)["version"] = _LTE_CACHE_VER
            attrs(f)["X"] = t.X; attrs(f)["Y"] = t.Y; attrs(f)["Z"] = t.Z
            attrs(f)["u_off"] = t.u_off
            attrs(f)["lrho0"] = t.lρ0; attrs(f)["dlrho"] = t.dlρ; attrs(f)["nrho"] = t.nρ
            attrs(f)["lT0"]   = t.lT0; attrs(f)["dlT"]   = t.dlT; attrs(f)["nT"]   = t.nT
            f["c_lp"]   = t.c_lp
            f["c_lus"]  = t.c_lus
            f["c_fH2"]  = t.c_fH2
            f["c_xHp"]  = t.c_xHp
            f["c_zHe1"] = t.c_zHe1
            f["c_zHe2"] = t.c_zHe2
        end
        mv(tmp, path; force = true)
    catch err
        isfile(tmp) && rm(tmp; force = true)
        @warn "LteCache: failed to write HDF5 cache file $path" exception = err
        rethrow(err)
    end
end

function _load_lte_h5(path::String)
    return h5open(path, "r") do f
        a = attrs(f)
        if !haskey(a, "version") || String(a["version"]) != _LTE_CACHE_VER
            error("LteCache: stale cache version in $path")
        end
        LTETable(
            Float64(a["X"]),
            Float64(a["Y"]),
            Float64(a["Z"]),
            Float64(a["u_off"]),
            Float64(a["lrho0"]),
            Float64(a["dlrho"]),
            Int(a["nrho"]),
            Float64(a["lT0"]),
            Float64(a["dlT"]),
            Int(a["nT"]),
            read(f["c_lp"]),
            read(f["c_lus"]),
            read(f["c_fH2"]),
            read(f["c_xHp"]),
            read(f["c_zHe1"]),
            read(f["c_zHe2"]),
        )
    end
end

"""Return (loading from `data/` or building once if needed) the immutable `LTETable` for `(X, Y, Z)`."""
function get_lte_table(X::Float64, Y::Float64, Z::Float64 = 0.0)
    key = (round(Int, 1e6 * X), round(Int, 1e6 * Y), round(Int, 1e6 * Z))
    lock(_LTE_LOCK) do
        tab = get(_LTE_CACHE, key, nothing)
        if tab === nothing
            path = _lte_cache_file(key)
            tab = if isfile(path)
                try
                    _load_lte_h5(path)
                catch err
                    @warn "LteCache: rebuilding unreadable/stale cache $path" exception = err
                    tb = build_lte_table(; X, Y, Z)
                    _save_lte_h5(path, tb)
                    tb
                end
            else
                tb = build_lte_table(; X, Y, Z)
                _save_lte_h5(path, tb)
                tb
            end
            _LTE_CACHE[key] = tab
        end
        return tab
    end
end

export LTETable, build_lte_table, bspline2d, bspline2d_val_grad,
       lte_eos, lte_eos_nuc, lte_eos_table_derivs, eos_full_ion_nuc_derivs,
       lte_eos_nuc_table_derivs, lte_composition, get_lte_table

end # module LteCache
