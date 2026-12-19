"""
Explicit primary state (`SimState`) and scratch workspace (`SimWorkspace{T}`) for Titan.jl v2.

Design invariant:
- `SimState` holds ALL persistent physical and step-controller state required for exact
  bit-identical restarts and Newton/TR-BDF2 rollbacks.
- `SimWorkspace{T}` is 100% transient scratch recomputed deterministically inside each
  residual evaluation; it is NEVER read across steps and NEVER serialized.
"""
module State

import ..Composition

using ..Config: TitanConfig

include("solver/TargetTime.jl")

mutable struct StepControllerState
    dt_prev::Float64
    err_prev::Float64
    be_fallback_left::Int
    n_accept::Int
    n_reject_newton::Int
    n_reject_err::Int
end

StepControllerState() = StepControllerState(0.0, 0.0, 0, 0, 0, 0)

function Base.copy(c::StepControllerState)
    return StepControllerState(c.dt_prev, c.err_prev, c.be_fallback_left,
                               c.n_accept, c.n_reject_newton, c.n_reject_err)
end

function Base.copyto!(dst::StepControllerState, src::StepControllerState)
    dst.dt_prev          = src.dt_prev
    dst.err_prev         = src.err_prev
    dst.be_fallback_left = src.be_fallback_left
    dst.n_accept         = src.n_accept
    dst.n_reject_newton  = src.n_reject_newton
    dst.n_reject_err     = src.n_reject_err
    return dst
end

function Base.isequal(a::StepControllerState, b::StepControllerState)
    return isequal(a.dt_prev, b.dt_prev) &&
           isequal(a.err_prev, b.err_prev) &&
           a.be_fallback_left == b.be_fallback_left &&
           a.n_accept == b.n_accept &&
           a.n_reject_newton == b.n_reject_newton &&
           a.n_reject_err == b.n_reject_err
end

"""
Primary physical + controller state of a 1D spherical/planar simulation.

Indexing convention:
- Interfaces: `1 .. nz + 1` (`r`, `m`, `u`, `F[:, j]`, `w`)
- Zones:      `1 .. nz`     (`rho`, `T`, `E[:, k]`, `x_chem[:, k]`, `Y_nuc[:, k]`)
  Zone `k` lies between interface `k` (inner) and interface `k + 1` (outer).
"""
mutable struct SimState
    nz::Int
    ngroups::Int
    nspecies::Int
    nnuc::Int
    nh2lev::Int
    step::Int
    time::Float64
    time_lo::Float64  # residual seconds after rounding time, part of every checkpoint
    dt::Float64
    dt_next::Float64
    # Interface variables (length nz + 1)
    r::Vector{Float64}
    m::Vector{Float64}             # enclosed mass [g] (or column mass in planar)
    u::Vector{Float64}             # radial velocity [cm s⁻¹]
    F::Matrix{Float64}             # radiation flux per group (ngroups × (nz + 1)) [erg cm⁻² s⁻¹]
    w::Vector{Float64}             # TDC turbulent velocity [cm s⁻¹]
    # Zone variables (length nz)
    rho::Vector{Float64}           # mass density [g cm⁻³]
    T::Vector{Float64}             # gas temperature [K]
    E::Matrix{Float64}             # radiation energy density per group (ngroups × nz) [erg cm⁻³]
    x_chem::Matrix{Float64}        # coupled chemical species abundances (nspecies × nz)
    Y_nuc::Matrix{Float64}         # nuclear molar abundances Y_i = X_i / A_i (nnuc × nz)
    h2_pops::Matrix{Float64}       # optional H₂ ALI warm-start level populations (nh2lev × nz)
    # Half-chord means relative to the group 1 incident bath.
    ir_history::Matrix{Float64}
    # Rounding remainders for the leading radiation groups, in E order.
    # Zero rows without angular history, one for IR or all for exchange.
    E_lo::Matrix{Float64}
    # Unrounded part of density for the conserved storage products.
    rho_lo::Vector{Float64}
    # Step controller state
    ctrl::StepControllerState
end

ir_shape(nz,cfg) = cfg.radiation.transient_ir ?
    (Base.checked_mul(nz*(nz+1)÷2,cfg.radiation.ir_rings),4) : (0,0)
density_length(nz,cfg) = cfg.hydro.compensated_density ? nz : 0
@inline density_tail(st,k) = isempty(st.rho_lo) ? 0.0 : st.rho_lo[k]

function check_density_storage(st,cfg)
    length(st.rho_lo)==density_length(st.nz,cfg) || throw(DimensionMismatch("Density remainders"))
    length(st.rho)==st.nz || throw(DimensionMismatch("Shell densities"))
    for k in eachindex(st.rho_lo)
        rho,lo = st.rho[k],st.rho_lo[k]
        isfinite(rho) && rho>0 && isfinite(lo) && rho+lo==rho ||
            error("Invalid density remainder in shell $k")
    end
end
energy_shape(nz,cfg) = (cfg.radiation.compensated_exchange ? cfg.radiation.ngroups :
                       Int(cfg.radiation.transient_ir), nz)

# Keep the v2.2 diagnostic interface as a writable view, without a
# second copy of the IR remainder that could diverge on restart.
@inline function Base.getproperty(s::SimState, key::Symbol)
    key === :ir_lo || return getfield(s,key)
    lo = getfield(s,:E_lo)
    isempty(lo) ? view(lo,1:0) : view(lo,1,:)
end
Base.propertynames(::SimState, private::Bool=false) = (fieldnames(SimState)..., :ir_lo)

function check_ir_storage(st,cfg)
    size(st.E_lo)==energy_shape(st.nz,cfg) || throw(DimensionMismatch("Radiation energy remainders"))
    size(st.E)==(st.ngroups,st.nz) && size(st.E_lo,1)<=st.ngroups ||
        throw(DimensionMismatch("Radiation energy groups"))
    for k in axes(st.E_lo,2), g in axes(st.E_lo,1)
        E,lo = st.E[g,k],st.E_lo[g,k]
        isfinite(E) && isfinite(lo) && E+lo==E || error("Invalid energy remainder in group $g shell $k")
    end
end

const NNUC_COUPLED = Composition.NS

function n_coupled_species(cfg::TitanConfig)
    if cfg.microphysics.kinetics == :primordial_coupled
        return cfg.microphysics.include_deuterium ? 6 : 4 # H+, H2, He+, He++, [D+, HD]
    end
    return 0
end

@inline n_coupled_nuc(cfg::TitanConfig) = cfg.microphysics.include_nucnet ? NNUC_COUPLED : 0

function SimState(nz::Int, cfg::TitanConfig;
                  nnuc::Int = n_coupled_nuc(cfg), nh2lev::Int = 0)
    ng = cfg.radiation.enabled ? cfg.radiation.ngroups : 0
    ns = n_coupled_species(cfg)
    Y_nuc = zeros(Float64, nnuc, nz)
    if nnuc == NNUC_COUPLED
        mp = cfg.microphysics
        Composition.primordial!(Y_nuc, mp.x_primordial, mp.y_primordial, mp.include_deuterium)
    end
    return SimState(
        nz, ng, ns, nnuc, nh2lev,
        0, 0.0, 0.0, cfg.solver.dt_init, cfg.solver.dt_init,
        zeros(Float64, nz + 1),
        zeros(Float64, nz + 1),
        zeros(Float64, nz + 1),
        zeros(Float64, ng, nz + 1),
        zeros(Float64, nz + 1),
        ones(Float64, nz),
        ones(Float64, nz),
        zeros(Float64, ng, nz),
        zeros(Float64, ns, nz),
        Y_nuc,
        zeros(Float64, nh2lev, nz), zeros(ir_shape(nz,cfg)), zeros(energy_shape(nz,cfg)),
        zeros(density_length(nz,cfg)),
        StepControllerState(),
    )
end

function Base.copy(s::SimState)
    return SimState(
        s.nz, s.ngroups, s.nspecies, s.nnuc, s.nh2lev,
        s.step, s.time, s.time_lo, s.dt, s.dt_next,
        copy(s.r), copy(s.m), copy(s.u), copy(s.F), copy(s.w),
        copy(s.rho), copy(s.T), copy(s.E), copy(s.x_chem), copy(s.Y_nuc), copy(s.h2_pops),
        copy(s.ir_history), copy(s.E_lo), copy(s.rho_lo), copy(s.ctrl),
    )
end

function Base.copyto!(dst::SimState, src::SimState)
    dst.nz == src.nz && dst.ngroups == src.ngroups &&
        dst.nspecies == src.nspecies && dst.nnuc == src.nnuc &&
        dst.nh2lev == src.nh2lev && size(dst.E_lo)==size(src.E_lo) &&
        length(dst.rho_lo)==length(src.rho_lo) ||
        error("SimState shape mismatch in copyto!")
    dst.step    = src.step
    dst.time    = src.time
    dst.time_lo = src.time_lo
    dst.dt      = src.dt
    dst.dt_next = src.dt_next
    copyto!(dst.r, src.r)
    copyto!(dst.m, src.m)
    copyto!(dst.u, src.u)
    copyto!(dst.F, src.F)
    copyto!(dst.w, src.w)
    copyto!(dst.rho, src.rho)
    copyto!(dst.T, src.T)
    copyto!(dst.E, src.E)
    copyto!(dst.x_chem, src.x_chem)
    copyto!(dst.Y_nuc, src.Y_nuc)
    copyto!(dst.h2_pops, src.h2_pops)
    copyto!(dst.ir_history, src.ir_history)
    copyto!(dst.E_lo, src.E_lo)
    copyto!(dst.rho_lo, src.rho_lo)
    copyto!(dst.ctrl, src.ctrl)
    return dst
end

function Base.isequal(a::SimState, b::SimState)
    return a.nz == b.nz && a.ngroups == b.ngroups && a.nspecies == b.nspecies &&
           a.nnuc == b.nnuc && a.nh2lev == b.nh2lev &&
           a.step == b.step && isequal(a.time, b.time) && isequal(a.time_lo,b.time_lo) &&
           isequal(a.dt, b.dt) && isequal(a.dt_next, b.dt_next) &&
           isequal(a.r, b.r) && isequal(a.m, b.m) && isequal(a.u, b.u) &&
           isequal(a.F, b.F) && isequal(a.w, b.w) &&
           isequal(a.rho, b.rho) && isequal(a.rho_lo,b.rho_lo) && isequal(a.T, b.T) &&
           isequal(a.E, b.E) && isequal(a.x_chem, b.x_chem) &&
           isequal(a.Y_nuc, b.Y_nuc) && isequal(a.h2_pops, b.h2_pops) &&
           isequal(a.ir_history,b.ir_history) && isequal(a.E_lo,b.E_lo) && isequal(a.ctrl, b.ctrl)
end

"""
Transient per-evaluation scratch workspace parameterized on scalar type `T`
(`Float64` or `ForwardDiff.Dual`). Never persisted across steps.
"""
struct SimWorkspace{T<:Real}
    nz::Int
    ngroups::Int
    # Zone geometry & thermodynamics
    dV::Vector{T}
    dm::Vector{T}
    p::Vector{T}
    e_int::Vector{T}
    # Interface fluxes & transport
    u_grid::Vector{T}
    u_rel::Vector{T}
    dmdt::Vector{T}
    rho_adv::Vector{T}
    e_adv::Vector{T}
    # Per-group opacities & VEF closures
    chi_R::Matrix{T}               # ngroups × nz (Rosseland / flux mean extinction [cm⁻¹])
    kappa_P::Matrix{T}             # ngroups × nz (Planck absorption [cm⁻¹])
    kappa_E::Matrix{T}             # ngroups × nz (energy-mean absorption [cm⁻¹])
    emiss::Matrix{T}               # ngroups × nz (4π emissivity [erg cm⁻³ s⁻¹])
    f_edd::Matrix{T}               # ngroups × nz (Eddington factor)
    h_edd::Matrix{T}               # ngroups × (nz + 1) (outer/boundary flux factor)
    q_sph::Matrix{T}               # ngroups × nz (sphericality factor)
    avchi::Matrix{T}               # ngroups × (nz + 1) (interface effective opacity [cm⁻¹])
    # TDC scratch
    F_conv::Vector{T}              # nz + 1
    P_turb::Vector{T}              # nz
    Q_turb::Vector{T}              # nz
end

function SimWorkspace(::Type{T}, nz::Int, ngroups::Int) where {T<:Real}
    return SimWorkspace{T}(
        nz, ngroups,
        zeros(T, nz), zeros(T, nz), zeros(T, nz), zeros(T, nz),
        zeros(T, nz + 1), zeros(T, nz + 1), zeros(T, nz + 1),
        zeros(T, nz + 1), zeros(T, nz + 1),
        zeros(T, ngroups, nz), zeros(T, ngroups, nz), zeros(T, ngroups, nz),
        zeros(T, ngroups, nz), zeros(T, ngroups, nz), zeros(T, ngroups, nz + 1),
        zeros(T, ngroups, nz), zeros(T, ngroups, nz + 1),
        zeros(T, nz + 1), zeros(T, nz), zeros(T, nz),
    )
end

"""Number of primary implicit Newton unknowns per zone/interface pair for a given `TitanConfig`."""
function n_unknowns_per_zone(cfg::TitanConfig)
    n = 5 # r, m, u, rho, T
    cfg.radiation.enabled && (n += 2 * cfg.radiation.ngroups) # E_1..G, F_1..G
    n += n_coupled_species(cfg)
    n += n_coupled_nuc(cfg)
    cfg.convection.enabled && (n += 1) # w
    return n
end

export NNUC_COUPLED, StepControllerState, SimState, SimWorkspace,
       n_coupled_species, n_coupled_nuc, n_unknowns_per_zone

end # module State

import ..Composition
