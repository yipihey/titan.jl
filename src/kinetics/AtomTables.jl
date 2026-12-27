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
# Four-point Gauss panels above each threshold and group edge. The
# first width is about kT at 1 K. Tripling the offset resolves both
# exp(-ΔE/kT) and its slope as the thermal width crosses panel edges.
# The last split (4305 eV) precedes the 5000 eV end of the outer band.
# See scripts/atomic_panels.jl for the rate and derivative comparisons.
const _BF_OFFSET_EV = ntuple(i -> 1.e-4 * 3.0^(i-1), 17)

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
    dv_idx::Int        # index into `CRAtom.unique_dv_ub`
end

CRLine(l, u, g_line, ΔE, Aul, g_ratio, dv_ub, is_res, sigma0_T1, av_T1) =
    CRLine(l, u, g_line, ΔE, Aul, g_ratio, dv_ub, is_res, sigma0_T1, av_T1, 0)

struct CRTwoPhoton
    l::Int
    u::Int
    g_mid::Int        # photon group containing ν_{lu} / 2 (0 when ng == 0)
    ΔE::Float64       # E_u - E_l [erg]
    A2::Float64       # two-photon decay rate [s⁻¹]
    g_ratio::Float64  # g_u / g_l
    dv_ub::Float64    # v_ub[u] - v_ub[l] [cm³]
    dv_idx::Int       # index into `CRAtom.unique_dv_ub`
end

CRTwoPhoton(l, u, g_mid, ΔE, A2, g_ratio, dv_ub) =
    CRTwoPhoton(l, u, g_mid, ΔE, A2, g_ratio, dv_ub, 0)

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
    dv_idx::Int                # index into `CRAtom.unique_dv_ub`
end

CRColl(l, u, kind::UInt8, ΔE, g_ratio, dv_ub, scups, scale, ni, nj, Z, A_life, jidx::Int = 0) =
    CRColl(l, u, kind, ΔE, g_ratio, dv_ub, scups, scale, ni, nj, Z, A_life, jidx, 0)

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
    unique_dv_ub::Vector{Float64}       # unique Potekhin `dv_ub` values across lines, 2γ, and collisions (`[1] == 0.0`)
    unique_v_ub::Vector{Float64}        # unique Potekhin `v_ub` values across resolved bound levels `1..N`
    lev_v_idx::Vector{Int}              # per-level index into `unique_v_ub`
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
                                    lo_ev::Vector{Float64}, hi_ev::Vector{Float64},
                                    offsets=_BF_OFFSET_EV)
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
        for off in offsets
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

    # 7. Recombination cascade feed above nmax (10 log-spaced composite
    # bins covering n = nmax+1 .. 500). Accuracy depends on the
    # threshold, temperature and incident spectrum. See cloud_rydberg.py.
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

    # Deduplicate exact IEEE-754 Potekhin excluded-volume differences `dv_ub` (index 1 === 0.0) and level `v_ub`
    unique_dv_ub = Float64[0.0]
    dv_map = Dict{UInt64,Int}(reinterpret(UInt64, 0.0) => 1)
    @inline function _reg_dv!(dv::Float64)
        dv == 0.0 && return 1
        return get!(dv_map, reinterpret(UInt64, dv)) do
            push!(unique_dv_ub, dv)
            length(unique_dv_ub)
        end
    end
    for (k, ln) in enumerate(lines)
        lines[k] = CRLine(ln.l, ln.u, ln.g_line, ln.ΔE, ln.Aul, ln.g_ratio, ln.dv_ub,
                          ln.is_res, ln.sigma0_T1, ln.av_T1, _reg_dv!(ln.dv_ub))
    end
    for (k, tp) in enumerate(twoph)
        twoph[k] = CRTwoPhoton(tp.l, tp.u, tp.g_mid, tp.ΔE, tp.A2, tp.g_ratio, tp.dv_ub, _reg_dv!(tp.dv_ub))
    end
    for (k, c) in enumerate(colls)
        colls[k] = CRColl(c.l, c.u, c.kind, c.ΔE, c.g_ratio, c.dv_ub, c.scups, c.scale,
                          c.ni, c.nj, c.Z, c.A_life, c.jidx, _reg_dv!(c.dv_ub))
    end
    unique_v_ub = Float64[]
    v_map = Dict{UInt64,Int}()
    lev_v_idx = Vector{Int}(undef, N)
    for i in 1:N
        vi = v_ub[i]
        lev_v_idx[i] = get!(v_map, reinterpret(UInt64, vi)) do
            push!(unique_v_ub, vi)
            length(unique_v_ub)
        end
    end

    return CRAtom(atom.name, atom.Z, N, ng_in, atom.gplus, mass_lam_ratio,
                  E, g, χ, v_ub, shell_n, lo_ev, hi_ev,
                  lines, twoph, colls, ions, bf_panels,
                  eos_tail, rec_tail, top_indices, g_top, E_top, v_top,
                  hi_bf[1:(end - 1)] .* EV_ERG,
                  jexc, jion, bf_sets, n_bf_nodes,
                  unique_dv_ub, unique_v_ub, lev_v_idx,
                  _new_cratom_uid(),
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

@inline function _solve_mmat_ift_f64!(U::Matrix{Float64}, A::Matrix{Float64}, B::Matrix{Float64},
                                      piv::Vector{LinearAlgebra.BlasInt} = Vector{LinearAlgebra.BlasInt}(undef, size(A, 1)))
    if !all(isfinite, A)
        fill!(U, NaN)
        return U
    end
    if !_lu_small!(A, piv)
        fill!(U, NaN)
        return U
    end
    copyto!(U, B)
    _ldiv_small!(A, piv, U)
    return U
end

_solve_mmat_ift(A::Matrix{Float64}, B::Matrix{Float64}) =
    _solve_mmat_ift_f64!(Matrix{Float64}(undef, size(B)...), copy(A), B)

function _solve_mmat_ift(A::Matrix{ForwardDiff.Dual{Tag,Float64,C}},
                         B::Matrix{ForwardDiff.Dual{Tag,Float64,C}}) where {Tag,C}
    m = size(A, 1)
    U = Matrix{ForwardDiff.Dual{Tag,Float64,C}}(undef, m, 2)
    return _solve_mmat_ift!(U, Matrix{Float64}(undef, m, m), Matrix{Float64}(undef, m, 2),
                            Matrix{Float64}(undef, m, 2), Matrix{Float64}(undef, m, 2 * C), A, B,
                            Vector{LinearAlgebra.BlasInt}(undef, m))
end

@inline _sub_scaled(s::NTuple{C,Float64}, p::NTuple{C,Float64}, u::Float64) where {C} =
    ntuple(c -> @inbounds(s[c] - p[c] * u), Val(C))
@inline _add_tup(a::NTuple{C,Float64}, b::NTuple{C,Float64}) where {C} =
    ntuple(c -> @inbounds(a[c] + b[c]), Val(C))
@inline _neg_tup(a::NTuple{C,Float64}) where {C} =
    ntuple(c -> -@inbounds(a[c]), Val(C))
@inline _all_poszero_tup(a::NTuple{C,Float64}) where {C} =
    all(x -> x === 0.0, a)

# Dual IFT solve with caller-provided scratch (U: m×2; Av, Bv, Uv: m×m, m×2, m×2; Rhs: m×2C; piv: m).
# Lock-free pure-Julia `_lu_small!` / `_ldiv_small!` avoids OpenBLAS FFI and `blas_memory_alloc` mutex locks
# while preserving bit-exact equivalence between `Float64` and per-lane `Dual` evaluations.
function _solve_mmat_ift!(U::Matrix{ForwardDiff.Dual{Tag,Float64,C}},
                          Av::Matrix{Float64}, Bv::Matrix{Float64}, Uv::Matrix{Float64}, Rhs::Matrix{Float64},
                          A::Matrix{ForwardDiff.Dual{Tag,Float64,C}},
                          B::Matrix{ForwardDiff.Dual{Tag,Float64,C}},
                          piv::Vector{LinearAlgebra.BlasInt} = Vector{LinearAlgebra.BlasInt}(undef, size(A, 1))) where {Tag,C}
    m = size(A, 1)
    av_fin = true
    @inbounds for j in 1:m, i in 1:m
        v = ForwardDiff.value(A[i, j])
        Av[i, j] = v
        av_fin &= isfinite(v)
    end
    @inbounds for k in 1:2, i in 1:m
        Bv[i, k] = ForwardDiff.value(B[i, k])
    end
    if !av_fin || !_lu_small!(Av, piv)
        fill!(U, _nan_of(ForwardDiff.Dual{Tag,Float64,C}))
        return U
    end
    copyto!(Uv, Bv)
    _ldiv_small!(Av, piv, Uv)
    u_fin = all(isfinite, Uv)
    @inbounds for i in 1:m
        s1 = ForwardDiff.partials(B[i, 1]).values
        s2 = ForwardDiff.partials(B[i, 2]).values
        for j in 1:m
            aij = A[i, j]
            u_fin && _is_poszero_partials(aij) && continue
            pa = ForwardDiff.partials(aij).values
            s1 = _sub_scaled(s1, pa, Uv[j, 1])
            s2 = _sub_scaled(s2, pa, Uv[j, 2])
        end
        for c in 1:C
            col1 = 2 * c - 1
            Rhs[i, col1]     = s1[c]
            Rhs[i, col1 + 1] = s2[c]
        end
    end
    ncols = 2 * C
    if ncols <= 64
        act_mask = UInt64(0)
        @inbounds for col in 1:ncols
            nz_col = false
            for i in 1:m
                rc = Rhs[i, col]
                if rc != 0.0 || !isfinite(rc)
                    nz_col = true
                    break
                end
            end
            if nz_col
                act_mask |= (UInt64(1) << (col - 1))
            else
                for i in 1:m
                    Rhs[i, col] = 0.0
                end
            end
        end
        act_mask != UInt64(0) && _ldiv_small_cols!(Av, piv, Rhs, act_mask)
    else
        @inbounds for c in 1:C
            c1 = 2 * c - 1
            c2 = 2 * c
            _ldiv_small!(Av, piv, view(Rhs, :, c1:c2))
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
@inline _lift_t(::Type{Float64}, x::ForwardDiff.Dual{Tag1,Float64,1}, ::Float64) where {Tag1} =
    ForwardDiff.value(x)
@inline function _lift_t(::Type{S}, x::ForwardDiff.Dual{Tag1,Float64,1},
                         Ts::S) where {Tag,W,S<:ForwardDiff.Dual{Tag,Float64,W},Tag1}
    if _is_poszero_partials(Ts)
        p0 = ForwardDiff.partials(x)[1] * 0.0
        return S(ForwardDiff.value(x), ForwardDiff.Partials{W,Float64}(ntuple(_ -> p0, Val(W))))
    end
    return S(ForwardDiff.value(x), ForwardDiff.partials(x)[1] * ForwardDiff.partials(Ts))
end
@inline _lift_t1(::Type{Float64}, x::ForwardDiff.Dual{Tag1,Float64,1}, ::Float64, ::Bool) where {Tag1} =
    ForwardDiff.value(x)
@inline _lift_t1(::Type{S}, x::ForwardDiff.Dual{Tag1,Float64,1}, Ts::S,
                 has_dT::Bool) where {Tag,W,S<:ForwardDiff.Dual{Tag,Float64,W},Tag1} =
    has_dT ? _lift_t(S, x, Ts) : convert(S, ForwardDiff.value(x))
@inline _lift_t1(::Type{S}, x, Ts::S, ::Bool) where {S} = _lift_t(S, x, Ts)

@inline _t_lane_info(::Float64) = (0, 0.0)
@inline function _t_lane_info(Ts::ForwardDiff.Dual{Tag,Float64,C}) where {Tag,C}
    p = ForwardDiff.partials(Ts).values
    c_found = 0
    dT = 0.0
    @inbounds for c in 1:C
        pc = p[c]
        if pc != 0.0 || !isfinite(pc)
            c_found != 0 && return (-1, 0.0)
            c_found = c
            dT = pc
        end
    end
    return (c_found, dT)
end
@inline _t_lane_info(Ts) = (_hasder(Ts) ? -1 : 0, 0.0)

@inline _lift_t1_fast(::Type{Float64}, x::ForwardDiff.Dual{Tag1,Float64,1}, ::Float64, ::Int, ::Float64) where {Tag1} =
    ForwardDiff.value(x)
@inline function _lift_t1_fast(::Type{S}, x::ForwardDiff.Dual{Tag1,Float64,1}, Ts::S,
                               c_T::Int, dT::Float64) where {Tag,C,S<:ForwardDiff.Dual{Tag,Float64,C},Tag1}
    xv = ForwardDiff.value(x)
    xd = ForwardDiff.partials(x)[1]
    (!isfinite(xd) || c_T < 0) && return _lift_t1(S, x, Ts, c_T != 0)
    if c_T == 0
        return S(xv, ForwardDiff.Partials{C,Float64}(ntuple(_ -> 0.0, Val(C))))
    end
    pT = xd * dT
    return S(xv, ForwardDiff.Partials{C,Float64}(ntuple(c -> ifelse(c == c_T, pT, 0.0), Val(C))))
end
@inline _lift_t1_fast(::Type{S}, x, Ts::S, c_T::Int, ::Float64) where {S} = _lift_t1(S, x, Ts, c_T != 0)

@inline _mul_lift_t1_fast(a::Float64, x::ForwardDiff.Dual{Tag1,Float64,1}, ::Float64, ::Int, ::Float64) where {Tag1} =
    a * ForwardDiff.value(x)
@inline function _mul_lift_t1_fast(a::S, x::ForwardDiff.Dual{Tag1,Float64,1}, Ts::S,
                                   c_T::Int, dT::Float64) where {Tag,C,S<:ForwardDiff.Dual{Tag,Float64,C},Tag1}
    xv = ForwardDiff.value(x)
    xd = ForwardDiff.partials(x)[1]
    av = ForwardDiff.value(a)
    if !(isfinite(xv) && isfinite(xd) && isfinite(av)) || c_T < 0
        return a * _lift_t1(S, x, Ts, c_T != 0)
    end
    pa = ForwardDiff.partials(a).values
    if c_T == 0
        return S(av * xv, ForwardDiff.Partials{C,Float64}(ntuple(c -> @inbounds(pa[c]) * xv, Val(C))))
    end
    pT_add = av * (xd * dT)
    return S(av * xv, ForwardDiff.Partials{C,Float64}(ntuple(c -> begin
        base = @inbounds(pa[c]) * xv
        ifelse(c == c_T, base + pT_add, base)
    end, Val(C))))
end
@inline _mul_lift_t1_fast(a::S, x, Ts::S, c_T::Int, ::Float64) where {S} = a * _lift_t1(S, x, Ts, c_T != 0)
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
    last_tbits::UInt64
    last_t1::V
    use_tab::Bool
    tab_idx::Int
    h00::V; h10::V; h20::V; h01::V; h11::V; h21::V
    lam_e3::V
    coll_done::Bool
    ion_done::Bool
    lines_done::Bool
    qd::Vector{V}; qu::Vector{V}     # per collision (kinds 1, 2, 4): q_dn1, q_up1
    qi::Vector{V}; qiu::Vector{V}    # per level: ionization q_ne1 and q_ne1 e^{-χ/kT}
    pan::Vector{V}                   # 6 per bound-free panel: r_p1, a_sp1, a_st1, ie_a1, ie_sp1, ie_st1
    tl::Vector{V}                    # 6 per (tail shell, group): acc_sp1, acc_st1, acc_ph1, ece_sp1, ece_st1, ece_ph1
    tv::Vector{Bool}                 # (tail shell, group) contributes
    tail_inv::Vector{V}              # per top_indices entry: exp(-(χ[idx] - χ_ref) / kT)
    line_boltz::Vector{V}            # per line (ng > 0): exp(-(ΔE - E_lo) / kT)
    line_om::Vector{V}               # per line (ng > 0): 1 - exp(-ΔE / kT)
    line_eom::Vector{V}              # per line (ng > 0): line_boltz / line_om
    twoph_boltz::Vector{V}           # per 2-photon transition (ng > 0): exp(-(ΔE - 2 E_lo) / kT)
    function _TBlock{V}() where {V}
        z = zero(V)
        new{V}(0, UInt64(0), z, false, 1, z, z, z, z, z, z, z,
               false, false, false,
               V[], V[], V[], V[], V[], V[], Bool[],
               V[], V[], V[], V[], V[])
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
    ntop = length(cr.top_indices)
    length(blk.tail_inv) < ntop && resize!(blk.tail_inv, ntop)
    if cr.ng > 0
        nl = length(cr.lines)
        if length(blk.line_eom) < nl
            resize!(blk.line_boltz, nl)
            resize!(blk.line_om, nl)
            resize!(blk.line_eom, nl)
        end
        ntp = length(cr.twoph)
        length(blk.twoph_boltz) < ntp && resize!(blk.twoph_boltz, ntp)
    end
    return blk
end

const _TBLK_J1_SHIFT    = 11
const _TBLK_J1_NSETS    = 1 << _TBLK_J1_SHIFT
const _TBLK_J1_MASK     = UInt64(_TBLK_J1_NSETS - 1)
const _TBlkJ1Vec        = Vector{Union{Nothing,_TBlock{_Jet1}}}
const _TBlkJ1Set        = Tuple{NTuple{3,_TBlkJ1Vec}, NTuple{3,Vector{UInt8}}}
const _SLOT_TBLK_J1     = Union{Nothing,_TBlkJ1Set}[nothing for _ in 1:TITAN_MAX_SLOTS]

@inline function _new_tblk_j1_set()::_TBlkJ1Set
    tabs = ntuple(_ -> fill!(_TBlkJ1Vec(undef, 2 * _TBLK_J1_NSETS), nothing), Val(3))
    lrus = ntuple(_ -> zeros(UInt8, _TBLK_J1_NSETS), Val(3))
    return (tabs, lrus)
end

@inline function _get_tblk_j1_table()::_TBlkJ1Set
    s = titan_slot()
    if s > 0
        tab = @inbounds _SLOT_TBLK_J1[s]
        if tab === nothing
            ntab = _new_tblk_j1_set()
            @inbounds _SLOT_TBLK_J1[s] = ntab
            return ntab
        end
        return tab
    end
    return get!(_new_tblk_j1_set, task_local_storage(), :titan_tblk_j1_set)::_TBlkJ1Set
end

# Per-slot, per-atom (`zslot = 1..3`) bit-exact primal IFT LU cache (`(Av_lu, piv, Uv, ok, u_fin)`).
# Eliminates redundant `Float64` `25×25` / `34×34` LU factorizations across the ~20 `BandAssembly` color passes,
# `Y_nuc` passes, `LinearResponse` columns, and `GMRES` `jv_ad!` products evaluated at identical `δ = 0` primal states.
mutable struct _PrimalAtomLU
    uid::Int
    ng::Int
    k_T::UInt64
    k_ne::UInt64
    k_nc::UInt64
    k_dm::UInt64
    k_Ncol::UInt64
    k_a3::UInt64
    k_rsc::NTuple{8,UInt64}
    ok::Bool
    u_fin::Bool
    Av::Matrix{Float64}
    Uv::Matrix{Float64}
    piv::Vector{LinearAlgebra.BlasInt}
    _PrimalAtomLU(m::Int) = new(
        0, -1, UInt64(0), UInt64(0), UInt64(0), UInt64(0), UInt64(0), UInt64(0),
        ntuple(_ -> UInt64(0), Val(8)), false, false,
        Matrix{Float64}(undef, m, m), Matrix{Float64}(undef, m, 2), Vector{LinearAlgebra.BlasInt}(undef, m),
    )
end

const _PLU_SHIFT = 9
const _PLU_NSETS = 1 << _PLU_SHIFT
const _PLU_MASK  = UInt64(_PLU_NSETS - 1)
const _PLUVec    = Vector{Union{Nothing,_PrimalAtomLU}}
const _PLUSet    = NTuple{3,_PLUVec}
const _SLOT_PLU  = Union{Nothing,_PLUSet}[nothing for _ in 1:TITAN_MAX_SLOTS]

@inline _new_plu_set()::_PLUSet = ntuple(_ -> fill!(_PLUVec(undef, _PLU_NSETS), nothing), Val(3))

@inline function _get_plu_table()::_PLUSet
    s = titan_slot()
    if s > 0
        tab = @inbounds _SLOT_PLU[s]
        if tab === nothing
            ntab = _new_plu_set()
            @inbounds _SLOT_PLU[s] = ntab
            return ntab
        end
        return tab
    end
    return get!(_new_plu_set, task_local_storage(), :titan_atom_plu_set)::_PLUSet
end

@inline function _primal_lu_from_P!(ws, P::Matrix{S}, cr::CRAtom,
                                    Ts, nes, ncs, dm, Ncol, α3::Float64,
                                    r_sc_g::AbstractVector) where {S}
    N  = cr.N
    m  = N - 1
    ng = cr.ng
    if ng <= 8
        k_T    = reinterpret(UInt64, Float64(pval(Ts)))
        k_ne   = reinterpret(UInt64, Float64(pval(nes)))
        k_nc   = reinterpret(UInt64, Float64(pval(ncs)))
        k_dm   = reinterpret(UInt64, Float64(pval(dm)))
        k_Ncol = reinterpret(UInt64, Float64(pval(Ncol)))
        k_a3   = reinterpret(UInt64, α3)
        k_rsc  = ntuple(g -> g <= ng ? reinterpret(UInt64, Float64(pval(@inbounds(r_sc_g[g])))) : UInt64(0), Val(8))
        h = (k_T * 0xbf58476d1ce4e5b9) ⊻ (k_ne * 0x94d049bb133111eb) ⊻ (k_nc * 0x9e3779b97f4a7c15) ⊻
            (k_Ncol * 0x517cc1b727220a95) ⊻ (k_rsc[1] * 0x2545f4914f6cdd1d) ⊻ k_dm
        bidx = Int(((h >> 32) ⊻ h) & _PLU_MASK) + 1
        zslot = clamp(cr.Z + 1, 1, 3)
        tab = @inbounds _get_plu_table()[zslot]
        ent = @inbounds tab[bidx]
        if ent !== nothing && ent.uid == cr.uid && ent.ng == ng &&
           ent.k_T == k_T && ent.k_ne == k_ne && ent.k_nc == k_nc &&
           ent.k_dm == k_dm && ent.k_Ncol == k_Ncol && ent.k_a3 == k_a3 &&
           ent.k_rsc === k_rsc && size(ent.Av, 1) == m
            return (ent.Av, ent.piv, ent.Uv, ent.ok, ent.u_fin)
        end
        if ent === nothing || size(ent.Av, 1) != m
            ent = _PrimalAtomLU(m)
            @inbounds tab[bidx] = ent
        end
        Av = ent.Av; Uv = ent.Uv; piv = ent.piv
        av_fin = true
        @inbounds for r in 1:m
            i = r + 1
            s_out = 0.0
            for j in 1:(N + 1)
                j == i && continue
                s_out += Float64(pval(P[i, j]))
            end
            Av[r, r] = s_out
            av_fin &= isfinite(s_out)
            for q in 1:m
                q == r && continue
                v = -Float64(pval(P[q + 1, i]))
                Av[r, q] = v
                av_fin &= isfinite(v)
            end
            Uv[r, 1] = Float64(pval(P[1, i]))
            Uv[r, 2] = Float64(pval(P[N + 1, i]))
        end
        ok = av_fin && _lu_small!(Av, piv)
        if ok
            _ldiv_small!(Av, piv, Uv)
            u_fin = all(isfinite, Uv)
        else
            u_fin = false
        end
        ent.uid = cr.uid; ent.ng = ng
        ent.k_T = k_T; ent.k_ne = k_ne; ent.k_nc = k_nc
        ent.k_dm = k_dm; ent.k_Ncol = k_Ncol; ent.k_a3 = k_a3; ent.k_rsc = k_rsc
        ent.ok = ok; ent.u_fin = u_fin
        return (Av, piv, Uv, ok, u_fin)
    end
    Av = ws.Av; Uv = ws.Uv; piv = ws.piv
    av_fin = true
    @inbounds for r in 1:m
        i = r + 1
        s_out = 0.0
        for j in 1:(N + 1)
            j == i && continue
            s_out += Float64(pval(P[i, j]))
        end
        Av[r, r] = s_out
        av_fin &= isfinite(s_out)
        for q in 1:m
            q == r && continue
            v = -Float64(pval(P[q + 1, i]))
            Av[r, q] = v
            av_fin &= isfinite(v)
        end
        Uv[r, 1] = Float64(pval(P[1, i]))
        Uv[r, 2] = Float64(pval(P[N + 1, i]))
    end
    ok = av_fin && _lu_small!(Av, piv)
    if ok
        _ldiv_small!(Av, piv, Uv)
        u_fin = all(isfinite, Uv)
    else
        u_fin = false
    end
    return (Av, piv, Uv, ok, u_fin)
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
    nbar_line::Vector{S}            # per-line photon occupation factor (shared by the rate and cooling pass)
    w_dv::Vector{S}                 # per unique `dv_ub` Potekhin factor `exp(-nc * α3 * dv_ub)`
    w_vub::Vector{S}                # per unique level `v_ub` Potekhin factor `exp(-nc * α3 * v_ub)`
    Av::Matrix{Float64}; Bv::Matrix{Float64}; Uv::Matrix{Float64}; Rhs::Matrix{Float64}   # 1st-order IFT solve scratch
    piv::Vector{LinearAlgebra.BlasInt}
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
                   S[], S[], S[], S[],
                   Matrix{Float64}(undef, m, m), Matrix{Float64}(undef, m, 2), Matrix{Float64}(undef, m, 2),
                   Matrix{Float64}(undef, m, 2 * C), Vector{LinearAlgebra.BlasInt}(undef, m), nested_ws,
                   Vector{S}(undef, N), Vector{S}(undef, N),
                   Vector{S}(undef, 0), Vector{S}(undef, ng), Vector{S}(undef, ng),
                   Vector{S}(undef, ng), Vector{S}(undef, ng), Vector{S}(undef, ng), Vector{S}(undef, 49),
                   Vector{Float64}(undef, ng))
    end
end

@inline _solve_mmat_ift_ws(ws::_AtomWS{Float64,Nothing}, A::Matrix{Float64}, B::Matrix{Float64}) =
    _solve_mmat_ift_f64!(ws.U_out, A, B, ws.piv)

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
    _solve_mmat_ift!(ws.U_out, ws.Av, ws.Bv, ws.Uv, ws.Rhs, A, B, ws.piv)

function _solve_mmat_from_P_ws!(ws::_AtomWS{Float64,Nothing}, P::Matrix{Float64}, cr::CRAtom,
                                Ts::Float64, nes::Float64, ncs::Float64, dm::Float64, Ncol::Float64,
                                α3::Float64, r_sc_g::AbstractVector)
    U = ws.U_out
    _, _, Uv, ok, _ = _primal_lu_from_P!(ws, P, cr, Ts, nes, ncs, dm, Ncol, α3, r_sc_g)
    if !ok
        fill!(U, NaN)
        return U
    end
    copyto!(U, Uv)
    return U
end

function _solve_mmat_from_P_ws!(ws::_AtomWS{ForwardDiff.Dual{Tag,Float64,C},Nothing},
                                P::Matrix{ForwardDiff.Dual{Tag,Float64,C}}, cr::CRAtom,
                                Ts, nes, ncs, dm, Ncol, α3::Float64,
                                r_sc_g::AbstractVector) where {Tag,C}
    S   = ForwardDiff.Dual{Tag,Float64,C}
    U   = ws.U_out
    Rhs = ws.Rhs
    N   = cr.N
    m   = N - 1
    Av, piv, Uv, ok, u_fin = _primal_lu_from_P!(ws, P, cr, Ts, nes, ncs, dm, Ncol, α3, r_sc_g)
    if !ok
        fill!(U, _nan_of(S))
        return U
    end
    z_tup = ntuple(_ -> 0.0, Val(C))
    @inbounds for r in 1:m
        i  = r + 1
        s1 = ForwardDiff.partials(P[1, i]).values
        s2 = ForwardDiff.partials(P[N + 1, i]).values
        p_diag = z_tup
        for j in 1:(N + 1)
            j == i && continue
            p_diag = _add_tup(p_diag, ForwardDiff.partials(P[i, j]).values)
        end
        # Walk contiguously down column `i` of `P` (`P[q + 1, i] = -A_exc[r, q]`) in exact ascending `q = 1..m` order
        for q in 1:m
            u1 = Uv[q, 1]
            u2 = Uv[q, 2]
            if q == r
                (u_fin && _all_poszero_tup(p_diag)) && continue
                s1 = _sub_scaled(s1, p_diag, u1)
                s2 = _sub_scaled(s2, p_diag, u2)
            else
                pq = P[q + 1, i]
                (u_fin && _is_poszero_partials(pq)) && continue
                npa = _neg_tup(ForwardDiff.partials(pq).values)
                s1 = _sub_scaled(s1, npa, u1)
                s2 = _sub_scaled(s2, npa, u2)
            end
        end
        for c in 1:C
            col1 = 2 * c - 1
            Rhs[r, col1]     = s1[c]
            Rhs[r, col1 + 1] = s2[c]
        end
    end
    ncols = 2 * C
    if ncols <= 64
        act_mask = UInt64(0)
        @inbounds for col in 1:ncols
            nz_col = false
            for r in 1:m
                rc = Rhs[r, col]
                if rc != 0.0 || !isfinite(rc)
                    nz_col = true
                    break
                end
            end
            if nz_col
                act_mask |= (UInt64(1) << (col - 1))
            else
                for r in 1:m
                    Rhs[r, col] = 0.0
                end
            end
        end
        act_mask != UInt64(0) && _ldiv_small_cols!(Av, piv, Rhs, act_mask)
    else
        @inbounds for c in 1:C
            c1 = 2 * c - 1
            c2 = 2 * c
            _ldiv_small!(Av, piv, view(Rhs, :, c1:c2))
        end
    end
    @inbounds for k in 1:2, r in 1:m
        U[r, k] = S(Uv[r, k], ForwardDiff.Partials{C,Float64}(ntuple(c -> Rhs[r, 2 * (c - 1) + k], Val(C))))
    end
    return U
end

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
