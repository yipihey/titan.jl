using ..Constants: SIGMA_SB
using ..H2Levels: H2Tables
using ..H2Lines: H2ALIWorkspace, H2Stage, H2MaterialField, material_field!
using ..MultigroupOpacity: get_opacity_table
using ..Residuals: _line_colliders, compute_scales, residual!

"""Line powers in erg/s, and dimensionless defects after refreshing transport."""
struct H2Balance
    held::Float64
    escaped::Float64
    relative::Float64
    thermal::Float64
    solves::Int
end

# Every argument of the formal sweep and material response other than
# the fixed tables and fixed solver controls. Own the arrays across calls.
const _RadiationInputs = @NamedTuple{r::Vector{Float64},u::Vector{Float64},
    ρ::Vector{Float64},T::Vector{Float64},n::NTuple{5,Vector{Float64}},
    χ::Vector{Float64},emission_chi::Vector{Float64},T_cmb::Float64}

struct _LastTransfer
    inputs::_RadiationInputs
    field::H2MaterialField
end

"""One calculation's private scratch. Treat tables and returned arrays as read-only.
A fresh instance at restart recomputes the first radiation field from scratch."""
mutable struct H2Coupling
    const tables::H2Tables
    const ws::H2ALIWorkspace
    midpoint::Union{Nothing,H2Balance}
    endpoint::Union{Nothing,H2Balance}
    last::Union{Nothing,_LastTransfer}
    transfers::Int
    reuses::Int
end

H2Coupling(tables::H2Tables,nz::Int) = H2Coupling(tables,H2ALIWorkspace(nz,tables.model),
    nothing,nothing,nothing,0,0)

function check_h2_mode(st::SimState,cfg::TitanConfig,lines=nothing)
    m = cfg.microphysics
    if st.nh2lev == 0 && isempty(m.h2_tables_sha256)
        lines === nothing || throw(ArgumentError("No H₂ levels in this state"))
        if m.include_h2_ali
            @warn "Legacy include_h2_ali=true with zero levels. No H₂ ALI transfer is performed." maxlog=1
        end
        return
    end
    m.include_h2_ali && lines isa H2Coupling ||
        throw(ArgumentError("Level-resolved H₂ requires the coupled line solver"))
    !isempty(m.h2_tables_sha256) && m.h2_tables_sha256 == lines.tables.source_sha256 ||
        throw(ArgumentError("H₂ table manifest mismatch"))
    size(st.h2_pops) == (st.nh2lev,st.nz) == size(lines.ws.pops) ||
        throw(DimensionMismatch("H₂ state and workspace differ"))
    is_spherical(cfg.mesh) && cfg.mesh.regular_centre && cfg.radiation.enabled &&
        m.kinetics === :primordial_coupled && m.opacity === :multigroup_primordial ||
        throw(ArgumentError("H₂ transfer requires regular spherical multigroup primordial chemistry"))
    cfg.solver.integrator !== :be || cfg.solver.theta_be == 1 ||
        throw(ArgumentError("H₂ backward Euler requires an endpoint stage"))
    0 < cfg.solver.h2_coupling_tol < 1 || throw(ArgumentError("Invalid H₂ coupling tolerance"))
    nothing
end

# Only replace the transient coefficients. Never reconstruct the BDF2
# extrapolated conserved quantities or the kinetic energy correction.
function _with_lines(old::OldStageData,field,nz)
    history = ntuple(i->getfield(old,i),Val(fieldcount(OldStageData)-1))
    OldStageData(history...,H2Stage(field,nz))
end

function _line_snapshot(st,old,cfg,bc,L,dt,θ,u_grid_prescribed)
    δ = zeros((st.nz+1)*L.neqn)
    sink = Dict{Symbol,Any}()
    residual!(similar(δ),δ,st,old,compute_scales(st,cfg;dt),cfg,bc,L,dt,θ;
              diag_out=sink,u_grid_prescribed,prepare_h2=old.lines === nothing)
    sink
end

function _transfer_inputs(sink,cfg,bc)
    bc.inner_kind === :wall || throw(ArgumentError("H₂ transfer needs a closed centre"))
    r,u,ρ,T = (copy(sink[k]) for k in (:h2_r,:h2_u,:h2_rho,:h2_T))
    x,Y = sink[:h2_x],sink[:h2_Y]
    # Close the central ray exactly at the regular origin. The hydro
    # constraint can leave a roundoff-sized displacement in the trial state.
    r[1] = u[1] = 0.0
    gas = [_line_colliders(cfg,ρ[k],view(x,:,k),view(Y,:,k)) for k in eachindex(ρ)]
    n = map(name->getproperty.(gas,name),(:nH,:nH2,:nHe,:nHp,:ne))
    pt = get_opacity_table(cfg.radiation.ngroups,cfg.radiation.edges_ev).pt
    χ = ρ .* sink[:kap_P][pt.g_ir,:]
    # Existing grey IR approximation. Preserve the group's independent
    # spontaneous emission as well as its signed net extinction. Weight
    # the emission within the group by Bν(T) as in the thermal limit.
    # Integration over 4π and this band recovers ρ*emiss[g_ir,k].
    b = zeros(cfg.radiation.ngroups)
    emission_chi = map(eachindex(T)) do k
        planck_group_fracs!(b,T[k],length(b),cfg.radiation.edges_ev)
        ρ[k]*sink[:emiss][pt.g_ir,k]/(4SIGMA_SB*T[k]^4*b[pt.g_ir])
    end
    (;r,u,ρ,T,n,χ,emission_chi,T_cmb=cfg.radiation.t_cmb)
end

function _transfer!(lines::H2Coupling,sink,cfg,bc)
    input = _transfer_inputs(sink,cfg,bc)
    last = lines.last
    if last !== nothing && isequal(input,last.inputs)
        # At a saved endpoint the explorer and the next Eulerian predictor
        # often request exactly this field, including its diagnostic arrays.
        lines.reuses += 1
        return last.field
    end
    # A failed sweep may have overwritten any workspace array.
    lines.last = nothing
    lines.transfers += 1
    (;r,u,ρ,T,n,χ,emission_chi,T_cmb) = input
    field = material_field!(lines.ws,lines.tables,r,ρ,T,n...,χ;u,T_cmb,emission_chi,tol=1e-12)
    lines.last = _LastTransfer(input,field)
    field
end

function initialize_h2!(st,cfg,bc,lines::H2Coupling)
    st.step == 0 && st.time == 0 || throw(ArgumentError("Only initialize a fresh H₂ cloud"))
    check_h2_mode(st,cfg,lines)
    sink = _line_snapshot(st,build_old_stage(st,cfg),cfg,bc,EqLayout(cfg),st.dt_next,1.0,nothing)
    _transfer!(lines,sink,cfg,bc)
    copyto!(st.h2_pops,lines.ws.pops)
    nothing
end

function _line_balance(sink,ws,dt,iteration)
    held = sink[:h2_volume] .* sink[:h2_loss]
    fresh = diff(ws.luminosity)
    change = abs.(held .- fresh)
    # Do not cancel heating against cooling. Require both convergence of
    # the line budget and small errors relative to each cell's thermal scale.
    scale = sum(abs,fresh)
    relative = scale > 0 ? sum(change)/scale : all(iszero,change) ? 0.0 : Inf
    thermal = maximum(dt .* change ./ (sink[:dm] .* sink[:cs].^2))
    H2Balance(sum(held),last(ws.luminosity),relative,thermal,iteration)
end

_solve_stage!(::Nothing,args...;kwargs...) = newton_solve!(args...;kwargs...)

function _solve_stage!(lines::H2Coupling,st,old,nk,cfg,bc,L,dt,θ;
                       u_grid_prescribed=nothing,allow_cross_stage_reuse=false,kwargs...)
    sink = _line_snapshot(st,old,cfg,bc,L,dt,θ,u_grid_prescribed)
    field = _transfer!(lines,sink,cfg,bc)
    niters = ncauchy = 0
    # The nonlinear iteration budget caps radiation refreshes as well.
    # Exhaustion rejects the stage through the standard timestep retry.
    for iteration in 1:cfg.solver.newton_max_iter
        coupled = _with_lines(old,field,st.nz)
        result = newton_solve!(st,coupled,nk,cfg,bc,L,dt,θ;u_grid_prescribed,
            allow_cross_stage_reuse=allow_cross_stage_reuse && iteration == 1,kwargs...)
        niters += result.niters
        ncauchy += result.ncauchy
        status = (;result...,niters,ncauchy)
        result.converged || return status
        sink = _line_snapshot(st,coupled,cfg,bc,L,dt,θ,u_grid_prescribed)
        field = _transfer!(lines,sink,cfg,bc)
        balance = _line_balance(sink,lines.ws,dt,iteration)
        if max(balance.relative,balance.thermal) <= cfg.solver.h2_coupling_tol
            if θ == 1
                lines.endpoint = balance
                copyto!(st.h2_pops,lines.ws.pops)
            else
                lines.midpoint = balance
            end
            return status
        end
    end
    (;converged=false,niters,dmax=Inf,trueres=Inf,ncauchy)
end

_with_budget(::Nothing,result) = result
function _with_budget(lines::H2Coupling,result)
    endpoint = lines.endpoint::H2Balance
    midpoint = result.mode === :trbdf2 ? lines.midpoint::H2Balance : nothing
    power(b) = midpoint === nothing ? b(endpoint) :
        GAMMA*(1+B_BDF)*b(midpoint) + C2*b(endpoint)
    h2 = (;midpoint,endpoint,escaped_erg=result.dt_used*power(b->b.escaped),
          held_erg=result.dt_used*power(b->b.held))
    (;result...,h2)
end

export H2Coupling, initialize_h2!
