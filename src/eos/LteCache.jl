"""
Self-generated C² bicubic B-spline primordial (`Z = 0`) LTE table cache built directly from
`FreeEnergyEOS.eos_lte`.

Design invariants:
- Strictly primordial (`Z = 0`): fails loudly if `Z != 0` (metal-bearing compositions must
  call `FreeEnergyEOS.eos_lte` or `FreeEnergyEOS.eos_lte_nuc` directly).
- `u_off` is computed per table as `max(u_offset(X), -minimum(e_grid) + 1e12)` and stored in
  the HDF5 attributes so `e + u_off > 0` strictly across the entire table with zero floor clamps.
- `lte_eos` uses a C² smootherstep transition into analytic `FreeEnergyEOS.eos_full_ion`
  above `log10(T) ∈ [6.3, 6.6]` or `log10(ρ) ∈ [1.5, 2.0]` and exact ideal-gas `p ∝ ρ`
  continuation below `tab.lρ0`; all thermodynamic derivatives differentiate `eval_eos` directly.
"""
module LteCache

using LinearAlgebra
using HDF5
using ..Constants: M_H, M_HE
using ..FermiDirac: pval
using ..FreeEnergyEOS: u_offset, equilibrate, _pes_from_z, eos_full_ion, eos_lte_up,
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
    Z == 0.0 || error("LteCache.build_lte_table is restricted to primordial Z=0; use FreeEnergyEOS.eos_lte or eos_lte_nuc for metals (Z=$Z)")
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

@inline function _eos_hi_rho(ρ, T, lT, lTv, X::Float64, Y::Float64, Z::Float64)
    # Above log10(ρ) = 1.5, eos_full_ion matches direct eos_lte to < 2.6e-8 for T >= 1e6 K (lT >= 6.0)
    # and < 5e-9 for lT >= 6.3, whereas cold dense gas (T <= 1e5 K) retains partial He⁺ ionization.
    # Transition C²-smoothly from exact eos_lte_up (lT <= 6.0) to analytic eos_full_ion (lT >= 6.3).
    if lTv >= 6.3
        return eos_full_ion(ρ, T, X, Y, Z)
    elseif lTv <= 6.0
        return eos_lte_up(ρ, T, X, Y, Z)
    end
    w = _smoother5((lT - 6.0) / 0.3)
    u_l, p_l = eos_lte_up(ρ, T, X, Y, Z)
    u_f, p_f = eos_full_ion(ρ, T, X, Y, Z)
    return (1.0 - w) * u_l + w * u_f, (1.0 - w) * p_l + w * p_f
end

"""
    lte_eos(tab::LTETable, ρ, T) -> (u, p)

Evaluate C² B-spline LTE `(u [erg g⁻¹], p [dyn cm⁻²])` with C² smootherstep transitions off the
table domain:
- High temperature (`log10(T) ∈ [6.3, 6.6]`): transitions into analytic `FreeEnergyEOS.eos_full_ion`
  (matches direct `eos_lte` to `< 10⁻⁸` at all densities).
- High density (`log10(ρ) ∈ [1.5, 2.0]`): transitions into exact direct `FreeEnergyEOS.eos_lte_up`
  for cold/warm gas (`log10(T) ≤ 6.0`, eliminating the former 3–13% He⁺/He⁺⁺ blend error at
  `T ≤ 10⁵ K`) and into `eos_full_ion` across `log10(T) ∈ [6.0, 6.3]` (where both agree to `< 2.6×10⁻⁸`).
- Low density (`log10(ρ) < tab.lρ0`): exact ideal-gas `p ∝ ρ` continuation.
"""
function lte_eos(tab::LTETable, ρ, T)
    lT  = log10(T)
    lρ  = log10(ρ)
    lTv = pval(lT)
    lρv = pval(lρ)
    if lTv >= 6.6
        return eos_full_ion(ρ, T, tab.X, tab.Y, tab.Z)
    end
    if lρv >= 2.0
        return _eos_hi_rho(ρ, T, lT, lTv, tab.X, tab.Y, tab.Z)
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
    u_m = u_tab
    p_m = p_tab
    if lρv > 1.5
        wρ = _smoother5((lρ - 1.5) / 0.5)
        u_hr, p_hr = _eos_hi_rho(ρ, T, lT, lTv, tab.X, tab.Y, tab.Z)
        u_m = (1.0 - wρ) * u_tab + wρ * u_hr
        p_m = (1.0 - wρ) * p_tab + wρ * p_hr
    end
    if lTv > 6.3
        wT = _smoother5((lT - 6.3) / 0.3)
        u_fi, p_fi = eos_full_ion(ρ, T, tab.X, tab.Y, tab.Z)
        u_m = (1.0 - wT) * u_m + wT * u_fi
        p_m = (1.0 - wT) * p_m + wT * p_fi
    end
    return u_m, p_m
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

"""Return (loading from `data/` or building once if needed) the immutable primordial `Z = 0` `LTETable` for `(X, Y)`."""
function get_lte_table(X::Float64, Y::Float64, Z::Float64 = 0.0)
    Z == 0.0 || error("LteCache.get_lte_table is restricted to primordial Z=0; use FreeEnergyEOS.eos_lte or eos_lte_nuc for metals (Z=$Z)")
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

export LTETable, build_lte_table, bspline2d, lte_eos, lte_composition, get_lte_table

end # module LteCache
