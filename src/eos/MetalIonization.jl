# ==============================================================================
# 3. Multi-Stage NIST/CRC Metal Ionization Inside the One Free-Energy Model
# ==============================================================================
# Published successive ionization energies [eV] for all 13 heavy elements in NucNet
# (C, N, O, Ne, Mg, Si, S, Ar, Ca, Ti, Cr, Fe, Ni), verbatim from:
#   - Lide, D. R. (ed., 2003-2004), CRC Handbook of Chemistry and Physics, 84th ed., §10
#   - Kramida, A., Ralchenko, Yu., Reader, J. & NIST ASD Team (2019), NIST Atomic Spectra Database
# Ground-term statistical weights g_{s,k} = (2S+1)(2L+1) follow NIST ASD / Hund's rule.
# Bound-stage Potekhin/Mott excluded volumes v_{s,k} = (4π/3) r_{s,k}³ use the hydrogenic
# effective rms radius r_{s,k} = a_0 √(Ry / χ_{s,k+1}) √((7 n*² + 5) / 4) with
# n* = (k+1) √(Ry / χ_{s,k+1}), and v_{s,Z} = 0 for bare nuclei.
# Any unsupported Z > 2 isotope with nonzero abundance fails loudly.

@inline _lam3(m, T) = (H_PLANCK * H_PLANCK / (2.0 * π * m * K_BOLTZ * T))^1.5
# Nested-ForwardDiff-safe log for strictly positive trace densities `0 < x < 1e-100`:
# shifting by an exact power of 2 `ldexp(1.0, k)` keeps `value(x_scaled)² >> floatmin(Float64)`
# with zero mantissa rounding so 2nd-order mixed Dual divisions `dx₁ dx₂ / x²` never underflow to `0/0 = NaN`,
# while `x ≥ 1e-100` evaluates plain `log(x)` bit-identically.
@inline function _safe_log_pos(x)
    pv = Float64(pval(x))
    if 0.0 < pv < 1.0e-100
        k = min(-exponent(pv), 900)
        return log(x * ldexp(1.0, k)) - Float64(k) * log(2.0)
    end
    return log(x)
end
# IEEE-754 guard: for n ≤ 1e-100 cm⁻³, n kT < 10⁻¹¹⁴ erg cm⁻³ while ∂(log n)/∂n = 1/n overflows subnormal Float64
@inline _fid_term(n, m, T, gnuc::Float64) =
    pval(n) > 1.0e-100 ? n * (_safe_log_pos(n) + log(_lam3(m, T) / gnuc) - 1.0) : zero(n * T)

"""Published multi-stage atomic data for one heavy element (`Z > 2`) inside `FreeEnergyEOS`."""
struct MetalAtomData
    Z::Int
    sym::Symbol
    mass_amu::Float64
    chi_erg::Vector{Float64}    # length Z: stage j ionization potential [erg]
    E_cum::Vector{Float64}      # length Z+1: cumulative binding energy from neutral (E_cum[1] = 0)
    ln_g::Vector{Float64}       # length Z+1: log(g_{s,k}) ground-term statistical weight
    v_stage::Vector{Float64}    # length Z+1: Potekhin/Mott excluded volume [cm³] (v_stage[Z+1] = 0)
    k53::Vector{Float64}        # length Z+1: k^(5/3) precomputed
    ln_k::Vector{Float64}       # length Z+1: log(k) for k ≥ 1 (0 for k = 0)
end

function _iso_ground_g(Z::Int, k::Int)::Float64
    ne = Z - k
    # Exact ground-term (2S+1)(2L+1) for isoelectronic sequences Ne = 0..18
    ne == 0  && return 1.0   # bare ¹S
    ne == 1  && return 2.0   # 1s ²S
    ne == 2  && return 1.0   # 1s² ¹S
    ne == 3  && return 2.0   # 2s ²S
    ne == 4  && return 1.0   # 2s² ¹S
    ne == 5  && return 6.0   # 2p ²P°
    ne == 6  && return 9.0   # 2p² ³P
    ne == 7  && return 4.0   # 2p³ ⁴S°
    ne == 8  && return 9.0   # 2p⁴ ³P
    ne == 9  && return 6.0   # 2p⁵ ²P°
    ne == 10 && return 1.0   # 2p⁶ ¹S
    ne == 11 && return 2.0   # 3s ²S
    ne == 12 && return 1.0   # 3s² ¹S
    ne == 13 && return 6.0   # 3p ²P°
    ne == 14 && return 9.0   # 3p² ³P
    ne == 15 && return 4.0   # 3p³ ⁴S°
    ne == 16 && return 9.0   # 3p⁴ ³P
    ne == 17 && return 6.0   # 3p⁵ ²P°
    ne == 18 && return 1.0   # 3p⁶ ¹S
    # 3d/4s transition-metal sequences (Ne = 19..28)
    ne == 19 && return (Z == 20 ? 2.0 : 10.0)   # Ca⁺ 4s ²S vs Ti³⁺..Ni⁹⁺ 3d ²D
    ne == 20 && return (Z == 20 ? 1.0 : 21.0)   # Ca⁰ 4s² ¹S vs Ti²⁺..Ni⁸⁺ 3d² ³F
    ne == 21 && return 28.0                      # 3d³ ⁴F
    ne == 22 && return (Z == 22 ? 21.0 : 25.0)   # Ti⁰ 3d²4s² ³F vs 3d⁴ ⁵D
    ne == 23 && return 6.0                       # 3d⁵ ⁶S
    ne == 24 && return (Z == 24 ? 7.0 : 25.0)    # Cr⁰ 3d⁵4s ⁷S vs 3d⁶ ⁵D
    ne == 25 && return 28.0                      # 3d⁷ ⁴F
    ne == 26 && return (Z == 26 ? 25.0 : 21.0)   # Fe⁰ 3d⁶4s² ⁵D vs 3d⁸ ³F
    ne == 27 && return 10.0                      # 3d⁹ ²D
    return 21.0                                  # Ni⁰ 3d⁸4s² ³F (ne == 28)
end

function _build_metal_data(Z::Int, sym::Symbol, mass_amu::Float64, chi_ev::Vector{Float64})
    @assert length(chi_ev) == Z
    chi_erg = chi_ev .* EV_ERG
    E_cum   = zeros(Float64, Z + 1)
    ln_g    = Vector{Float64}(undef, Z + 1)
    v_stage = zeros(Float64, Z + 1)
    k53     = zeros(Float64, Z + 1)
    ln_k    = zeros(Float64, Z + 1)
    for k in 0:Z
        if k >= 1
            E_cum[k + 1] = E_cum[k] + chi_erg[k]
            k53[k + 1]   = Float64(k)^(5.0 / 3.0)
            ln_k[k + 1]  = log(Float64(k))
        end
        ln_g[k + 1] = log(_iso_ground_g(Z, k))
        if k < Z
            # Potekhin/Mott effective bound-stage rms radius from valence NIST ionization potential
            rat   = RY_ERG / chi_erg[k + 1]
            nstar = Float64(k + 1) * sqrt(rat)
            r_eff = A_BOHR * sqrt(rat) * sqrt((7.0 * nstar * nstar + 5.0) / 4.0)
            v_stage[k + 1] = (4.0 * π / 3.0) * r_eff^3
        end
    end
    return MetalAtomData(Z, sym, mass_amu, chi_erg, E_cum, ln_g, v_stage, k53, ln_k)
end

const METAL_DATA_LIST = MetalAtomData[
    _build_metal_data(6,  :C,  12.011, [11.26030, 24.38332, 47.8878, 64.4939, 392.087, 489.99334]),
    _build_metal_data(7,  :N,  14.007, [14.53414, 29.6013, 47.44924, 77.4735, 97.8902, 552.0718, 667.046]),
    _build_metal_data(8,  :O,  15.999, [13.61806, 35.11730, 54.9355, 77.41353, 113.8990, 138.1197, 739.29, 871.4101]),
    _build_metal_data(10, :Ne, 20.180, [21.5646, 40.96328, 63.45, 97.12, 126.21, 157.93, 207.2759, 239.0989, 1195.8286, 1362.1995]),
    _build_metal_data(12, :Mg, 24.305, [7.64624, 15.03528, 80.1437, 109.2655, 141.27, 186.76, 225.02, 265.96, 328.06, 367.50, 1761.805, 1962.6650]),
    _build_metal_data(14, :Si, 28.085, [8.15169, 16.34585, 33.49302, 45.14181, 166.767, 205.27, 246.5, 303.54, 351.12, 401.37, 476.36, 523.42, 2437.63, 2673.182]),
    _build_metal_data(16, :S,  32.06,  [10.36001, 23.3379, 34.79, 47.222, 72.5945, 88.0530, 280.948, 328.75, 379.55, 447.5, 504.8, 564.44, 652.2, 707.01, 3223.78, 3494.1892]),
    _build_metal_data(18, :Ar, 39.948, [15.75962, 27.62967, 40.74, 59.81, 75.02, 91.009, 124.323, 143.460, 422.45, 478.69, 538.96, 618.26, 686.10, 755.74, 854.77, 918.03, 4120.8857, 4426.2296]),
    _build_metal_data(20, :Ca, 40.078, [6.11316, 11.87172, 50.9131, 67.27, 84.50, 108.78, 127.2, 147.24, 188.54, 211.275, 591.9, 657.2, 726.6, 817.6, 894.5, 974.0, 1087.0, 1157.8, 5128.8, 5469.864]),
    _build_metal_data(22, :Ti, 47.867, [6.8281, 13.5755, 27.4917, 43.2672, 99.30, 119.53, 140.8, 170.4, 192.1, 215.92, 265.07, 291.500, 787.84, 863.1, 941.9, 1044.0, 1131.0, 1221.0, 1346.0, 1425.4, 6249.0, 6625.82]),
    _build_metal_data(24, :Cr, 51.996, [6.7665, 16.4857, 30.96, 49.16, 69.46, 90.6349, 160.18, 184.7, 209.3, 244.4, 270.8, 298.0, 354.8, 384.168, 1010.6, 1097.0, 1185.0, 1299.0, 1396.0, 1496.0, 1634.0, 1721.4, 7481.7, 7894.81]),
    _build_metal_data(26, :Fe, 55.845, [7.9024, 16.1878, 30.652, 54.8, 75.0, 99.1, 124.98, 151.06, 233.6, 262.1, 290.2, 330.8, 361.0, 392.2, 457.0, 489.256, 1266.0, 1358.0, 1456.0, 1582.0, 1689.0, 1799.0, 1950.0, 2023.0, 8828.0, 9277.69]),
    _build_metal_data(28, :Ni, 58.693, [7.6398, 18.16884, 35.19, 54.9, 76.06, 108.0, 133.0, 162.0, 193.0, 224.6, 321.0, 352.0, 384.0, 430.0, 464.0, 499.0, 571.08, 607.06, 1541.0, 1648.0, 1756.0, 1894.0, 2011.0, 2131.0, 2295.0, 2399.2, 10288.8, 10775.40]),
]

const METAL_BY_Z = Dict{Int,MetalAtomData}(md.Z => md for md in METAL_DATA_LIST)

# Default CNO mixture for (X, Y, Z) calls without a nuclear abundance vector
const CNO_FRACS = (0.20, 0.06, 0.74)
const CNO_DATA  = (METAL_BY_Z[6], METAL_BY_Z[7], METAL_BY_Z[8])
const CNO_M     = (12.011 * M_AMU, 14.007 * M_AMU, 15.999 * M_AMU)

"""
Compact exact linear-mixing summary of multi-stage heavy elements (`Z > 2`)
for `f_total`, `f_coulomb`, and `eos_nonlte_dens`.
"""
struct HeavyIons{T}
    active::Bool
    n_I::T           # total heavy-element number density Σ n_s [cm⁻³]
    n_I_ion::T       # ionized heavy-ion number density Σ_{s,k≥1} n_{s,k} [cm⁻³]
    ne_I::T          # free electrons from heavy ions Σ_{s,k≥1} k n_{s,k} [cm⁻³]
    S53_I::T         # linear-mixing Coulomb moment Σ_{s,k≥1} k^(5/3) n_{s,k} [cm⁻³]
    v_ub_I::T        # bound-stage Potekhin excluded-volume sum Σ_{s,k<Z} v_{s,k} n_{s,k} [dimensionless]
    f_id_I::T        # exact multi-stage translational + mixing entropy free energy [erg cm⁻³]
    e_ion_I::T       # exact cumulative NIST ionization internal energy Σ_{s,k} E_{s,k} n_{s,k} [erg cm⁻³]
end

@inline function empty_heavy_ions(::Type{T}) where {T}
    z = zero(T)
    return HeavyIons{T}(false, z, z, z, z, z, z, z)
end

@inline function scale_heavy_ions(hi::HeavyIons{T}, λ) where {T}
    !hi.active && return hi
    nI   = λ * hi.n_I
    nIi  = λ * hi.n_I_ion
    neI  = λ * hi.ne_I
    S53  = λ * hi.S53_I
    vub  = λ * hi.v_ub_I
    S    = typeof(nI)
    z0   = zero(S)
    return HeavyIons{S}(true, nI, nIi, neI, S53, vub, z0, z0)
end

const _MAX_COMP_METALS  = 20
const _METAL_RING_SIZE  = 64
const _METAL_DATA_TUP   = Tuple(METAL_DATA_LIST)
const _METAL_IDX_BY_Z   = ntuple(z -> UInt8(something(findfirst(md -> md.Z == z, METAL_DATA_LIST), 0)), Val(32))
const _CNO_IDS          = (_METAL_IDX_BY_Z[6], _METAL_IDX_BY_Z[7], _METAL_IDX_BY_Z[8])

"""Pooled pointer-backed fixed-capacity metal list `(MetalAtomData, mass_g, n_tot_s)` for `GasComp{T}` (zero heap allocs & zero LLVM SROA)."""
struct MetalList{T} <: AbstractVector{Tuple{MetalAtomData,Float64,T}}
    len::Int
    ids::Vector{UInt8}
    masses::Vector{Float64}
    ns::Vector{T}
end
@inline Base.size(ml::MetalList) = (ml.len,)
@inline Base.length(ml::MetalList) = ml.len
@inline Base.isempty(ml::MetalList) = ml.len == 0
@inline function Base.getindex(ml::MetalList{T}, i::Int) where {T}
    @boundscheck (1 <= i <= ml.len) || throw(BoundsError(ml, i))
    @inbounds return (_METAL_DATA_TUP[ml.ids[i]], ml.masses[i], ml.ns[i])
end

mutable struct _MetalListRing{T}
    idx::Int
    empty_ml::MetalList{T}
    ids_pool::Vector{Vector{UInt8}}
    masses_pool::Vector{Vector{Float64}}
    ns_pool::Vector{Vector{T}}
end
function _MetalListRing{T}() where {T}
    em = MetalList{T}(0, UInt8[], Float64[], T[])
    return _MetalListRing{T}(0, em,
                             [Vector{UInt8}(undef, _MAX_COMP_METALS) for _ in 1:_METAL_RING_SIZE],
                             [Vector{Float64}(undef, _MAX_COMP_METALS) for _ in 1:_METAL_RING_SIZE],
                             [Vector{T}(undef, _MAX_COMP_METALS) for _ in 1:_METAL_RING_SIZE])
end

const _SLOT_METAL_LIST_RING = [Dict{DataType,Any}() for _ in 1:TITAN_MAX_SLOTS]

@inline function _get_metal_ring(::Type{T}) where {T}
    s = titan_slot()
    d = s > 0 ? (@inbounds _SLOT_METAL_LIST_RING[s]) :
        get!(() -> Dict{DataType,Any}(), task_local_storage(), :titan_metal_list_ring)::Dict{DataType,Any}
    ring = get(d, T, nothing)
    if ring === nothing
        ring = _MetalListRing{T}()
        d[T] = ring
    end
    return ring::_MetalListRing{T}
end

@inline _empty_metal_list(::Type{T}) where {T} = _get_metal_ring(T).empty_ml

@inline function _alloc_metal_bufs(::Type{T}) where {T}
    r = _get_metal_ring(T)
    nxt = (r.idx & (_METAL_RING_SIZE - 1)) + 1
    r.idx = nxt
    @inbounds return (r.ids_pool[nxt], r.masses_pool[nxt], r.ns_pool[nxt])
end

@inline function _single_metal_list(md::MetalAtomData, mg::Float64, n::T) where {T}
    ids, masses, ns = _alloc_metal_bufs(T)
    @inbounds begin
        ids[1]    = _METAL_IDX_BY_Z[md.Z]
        masses[1] = mg
        ns[1]     = n
    end
    return MetalList{T}(1, ids, masses, ns)
end

@inline function _map_metals(::Type{S2}, f::F, ml::MetalList{S1}) where {S2,F,S1}
    ml.len == 0 && return _empty_metal_list(S2)
    _, _, ns2 = _alloc_metal_bufs(S2)
    @inbounds for i in 1:ml.len
        ns2[i] = convert(S2, f(ml.ns[i]))
    end
    return MetalList{S2}(ml.len, ml.ids, ml.masses, ns2)
end

"""Composition descriptor for unified `FreeEnergyEOS` equilibrium (H, He, free neutrons, active metals)."""
struct GasComp{T}
    nH_tot::T
    nHe_tot::T
    n_n::T
    has_H::Bool
    has_He::Bool
    has_metals::Bool
    metals::MetalList{T} # (atom_data, mass_g, n_tot_s)
end

function _comp_from_xyz(ρ, X::Float64, Y::Float64, Z::Float64)
    S = promote_type(typeof(ρ), Float64)
    nH_tot  = convert(S, ρ * X / M_H)
    nHe_tot = convert(S, ρ * Y / M_HE)
    if Z > 0.0
        ids, masses, ns = _alloc_metal_bufs(S)
        @inbounds for i in 1:3
            ids[i]    = _CNO_IDS[i]
            masses[i] = CNO_M[i]
            ns[i]     = convert(S, ρ * Z * CNO_FRACS[i] / CNO_M[i])
        end
        return GasComp{S}(nH_tot, nHe_tot, zero(S), X > 0.0, Y > 0.0, true, MetalList{S}(3, ids, masses, ns))
    end
    return GasComp{S}(nH_tot, nHe_tot, zero(S), X > 0.0, Y > 0.0, false, _empty_metal_list(S))
end

function _comp_from_nuc(ρ, Y_nuc::AbstractVector, Z_vec::AbstractVector{Float64}, A_vec::AbstractVector{Float64})
    S = promote_type(typeof(ρ), eltype(Y_nuc), Float64)
    nH_tot  = zero(S)
    nHe_tot = zero(S)
    n_n     = zero(S)
    im = 0
    local ids::Vector{UInt8}, masses::Vector{Float64}, ns::Vector{S}
    @inbounds for i in eachindex(Y_nuc)
        yi = Y_nuc[i]
        pval(yi) <= 0.0 && continue
        zi_f = Z_vec[i]
        zi   = round(Int, zi_f)
        ni = ρ * N_AVOG * yi
        pval(ni) <= 0.0 && continue
        if zi == 0
            n_n += ni
        elseif zi == 1
            nH_tot += ni
        elseif zi == 2
            nHe_tot += ni
        else
            id = (1 <= zi <= 32) ? _METAL_IDX_BY_Z[zi] : UInt8(0)
            id == UInt8(0) && error("FreeEnergyEOS: unsupported metal atomic number Z=$zi (supported: C,N,O,Ne,Mg,Si,S,Ar,Ca,Ti,Cr,Fe,Ni)")
            if im == 0
                ids, masses, ns = _alloc_metal_bufs(S)
            end
            im += 1
            im > _MAX_COMP_METALS && error("FreeEnergyEOS: too many active metal species ($im > $_MAX_COMP_METALS)")
            ids[im]    = id
            masses[im] = A_vec[i] * M_AMU
            ns[im]     = convert(S, ni)
        end
    end
    metals = im == 0 ? _empty_metal_list(S) : MetalList{S}(im, ids, masses, ns)
    return GasComp{S}(nH_tot, nHe_tot, n_n, pval(nH_tot) > 0.0, pval(nHe_tot) > 0.0, im > 0, metals)
end

@inline function _lse2(a, b)
    m = max(a, b)
    pval(m) == -Inf && return m
    return m + log(exp(a - m) + exp(b - m))
end

"""
    eval_metal_stages(comp::GasComp, T, nc_eff, η_e, g_nI, g_q1, g_53) -> (hi::HeavyIons, ln_ne_I)

Exact variational multi-stage NIST Saha–Boltzmann softmax over all ionization stages
`k = 0 .. Z` of every active metal in `comp`. Strictly positive, overflow/underflow-free
down to `T = 10 K`, and smooth in `ForwardDiff.Dual`.
"""
@noinline function eval_metal_stages(comp::GasComp{TC}, T, nc_eff, η_e, g_nI, g_q1, g_53) where {TC}
    S = promote_type(TC, typeof(T), typeof(nc_eff), typeof(η_e), typeof(g_nI), typeof(g_q1), typeof(g_53), Float64)
    !comp.has_metals && return empty_heavy_ions(S), convert(S, -1.0e6)

    kT    = K_BOLTZ * T
    invkT = one(S) / kT
    n_I     = zero(S)
    n_I_ion = zero(S)
    ne_I    = zero(S)
    S53_I   = zero(S)
    v_ub_I  = zero(S)
    f_id_I  = zero(S)
    e_ion_I = zero(S)
    ln_ne_I = convert(S, -1.0e6)
    has_lne = false

    invkT_f = Float64(pval(invkT))
    nce_f   = Float64(pval(nc_eff))
    η_f     = Float64(pval(η_e))
    gnI_f   = Float64(pval(g_nI))
    gq1_f   = Float64(pval(g_q1))
    g53_f   = Float64(pval(g_53))
    fast_primal = isfinite(invkT_f) && isfinite(nce_f) && isfinite(η_f) &&
                  isfinite(gnI_f) && isfinite(gq1_f) && isfinite(g53_f)

    @inline function _stage_wk(md::MetalAtomData, k::Int)
        idx = k + 1
        wk = md.ln_g[idx] - md.E_cum[idx] * invkT - nc_eff * md.v_stage[idx] - Float64(k) * η_e
        if k >= 1
            wk -= (g_nI + Float64(k) * g_q1 + md.k53[idx] * g_53)
        end
        return wk
    end

    @inbounds for (md, mass_g, n_s) in comp.metals
        pval(n_s) <= 0.0 && continue
        Z = md.Z
        w_max     = convert(S, -Inf)
        w_ion_max = convert(S, -Inf)
        w_max_f     = -Inf
        w_ion_max_f = -Inf

        if fast_primal
            k_max     = 0
            k_ion_max = 1
            for k in 0:Z
                idx = k + 1
                wk_f = md.ln_g[idx] - md.E_cum[idx] * invkT_f - nce_f * md.v_stage[idx] - Float64(k) * η_f
                if k >= 1
                    wk_f -= (gnI_f + Float64(k) * gq1_f + md.k53[idx] * g53_f)
                    wke_f = wk_f + md.ln_k[idx]
                    if wke_f > w_ion_max_f
                        w_ion_max_f = wke_f
                        k_ion_max   = k
                    end
                end
                if wk_f > w_max_f
                    w_max_f = wk_f
                    k_max   = k
                end
            end
            w_max = _stage_wk(md, k_max)
            if Z >= 1
                w_ion_max = _stage_wk(md, k_ion_max) + md.ln_k[k_ion_max + 1]
            end
        else
            for k in 0:Z
                idx = k + 1
                wk = _stage_wk(md, k)
                if k >= 1
                    wk_e = wk + md.ln_k[idx]
                    if pval(wk_e) > pval(w_ion_max)
                        w_ion_max = wk_e
                    end
                end
                if pval(wk) > pval(w_max)
                    w_max = wk
                end
            end
        end

        # Second pass: exact softmax moments & log-space electron density
        Z_part   = zero(S)
        sum_ion  = zero(S)
        sum_ne   = zero(S)
        sum_53   = zero(S)
        sum_vub  = zero(S)
        sum_eion = zero(S)
        sum_ent  = zero(S)
        sum_lne  = zero(S)
        for k in 0:Z
            idx = k + 1
            if fast_primal
                wk_f = md.ln_g[idx] - md.E_cum[idx] * invkT_f - nce_f * md.v_stage[idx] - Float64(k) * η_f
                if k >= 1
                    wk_f -= (gnI_f + Float64(k) * gq1_f + md.k53[idx] * g53_f)
                end
                need_ak  = (wk_f - w_max_f) > -700.0
                need_lne = (k >= 1) && ((wk_f + md.ln_k[idx]) - w_ion_max_f > -700.0)
                (!need_ak && !need_lne) && continue
            end
            wk = _stage_wk(md, k)
            dw = wk - w_max
            ak = pval(dw) > -700.0 ? exp(dw) : zero(S)
            Z_part += ak
            if k >= 1
                sum_ion  += ak
                sum_ne   += Float64(k) * ak
                sum_53   += md.k53[idx] * ak
                sum_eion += md.E_cum[idx] * ak
                dwe = (wk + md.ln_k[idx]) - w_ion_max
                if pval(dwe) > -700.0
                    sum_lne += exp(dwe)
                end
            end
            if k < Z
                sum_vub += md.v_stage[idx] * ak
            end
            if pval(ak) > 0.0
                sum_ent += ak * (dw - md.ln_g[idx])
            end
        end
        invZ = one(S) / Z_part
        n_I     += n_s
        n_I_ion += n_s * (sum_ion  * invZ)
        ne_I    += n_s * (sum_ne   * invZ)
        S53_I   += n_s * (sum_53   * invZ)
        v_ub_I  += n_s * (sum_vub  * invZ)
        e_ion_I += n_s * (sum_eion * invZ)
        if pval(n_s) > 1.0e-100
            f_id_I += kT * n_s * (_safe_log_pos(n_s) + log(_lam3(mass_g, T)) - log(Z_part) - one(S) + sum_ent * invZ)
        end
        if pval(sum_lne) > 0.0 && pval(n_s) > 0.0
            ln_ne_s = _safe_log_pos(n_s) + (w_ion_max - w_max) + log(sum_lne) - log(Z_part)
            ln_ne_I = has_lne ? _lse2(ln_ne_I, ln_ne_s) : ln_ne_s
            has_lne = true
        end
    end

    hi = HeavyIons{S}(pval(n_I) > 0.0, n_I, n_I_ion, ne_I, S53_I, v_ub_I, f_id_I, e_ion_I)
    return hi, ln_ne_I
end

"""Combined non-ideal Coulomb free energy density `f_Coul = (F_ee + F_ii + F_ie) / V` [erg cm⁻³]."""
function f_coulomb(ne, nHp, nHep, nHepp, hi::HeavyIons, T; n_extra1 = zero(ne))
    # IEEE-754 guard: for ne ≤ 1e-30 cm⁻³, Γ_e < 1e-15 (|f_coul/f_id| < 1e-25) while t = T/T_F ∝ ne^(-2/3) overflows t³
    pval(ne) <= 1.0e-30 && return zero(ne * T)
    kT = K_BOLTZ * T
    ae = cbrt(3.0 / (4.0 * π * ne))
    rs = ae / A_BOHR
    Γe = E_CHARGE * E_CHARGE / (ae * kT)
    pF = H_BAR * cbrt(3.0 * π * π * ne)
    xr = pF / (M_E * C_LIGHT)
    TF_nr = (pF * pF) / (2.0 * M_E * K_BOLTZ)
    t  = T / TF_nr
    f  = ne * f_ee_ksdt(rs, t, Γe)

    # Z = 1 singly-charged ions (H⁺, He⁺, plus trace D⁺, H₂⁺, Li⁺)
    nZ1 = nHp + nHep + n_extra1
    if pval(nZ1) >= 0.0
        f += nZ1 * (f_ii_pc00(Γe) + f_ie_pc00(Γe, rs, xr, 1.0))
    end
    # Z = 2 ions (He²⁺)
    if pval(nHepp) >= 0.0
        Γ2 = Γe * 2.0 * cbrt(4.0)
        f += nHepp * (f_ii_pc00(Γ2) + f_ie_pc00(Γe, rs, xr, 2.0))
    end
    # Multi-stage heavy ions (Z > 2) via exact linear-mixing moments (n_I_ion, ne_I, S53_I)
    if hi.active && pval(hi.n_I_ion) > 1.0e-100
        zbar_I = hi.ne_I / hi.n_I_ion
        Γ_I    = Γe * (hi.S53_I / hi.n_I_ion)
        f += hi.n_I_ion * (f_ii_pc00(Γ_I) + f_ie_pc00(Γe, rs, xr, zbar_I))
    end
    return kT * f
end
