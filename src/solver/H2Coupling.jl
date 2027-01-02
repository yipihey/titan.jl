using ..Constants: SIGMA_SB, H_PLANCK, K_BOLTZ, EV_ERG, C_LIGHT, titan_pfor
using ..H2Levels: H2Tables
using ..H2Lines: H2ALIWorkspace, H2Stage, H2MaterialField, material_field!
using ..H2Lines: SpectralContinuum
using ..MultigroupOpacity: _b_group_scaled_bs, get_opacity_table
import ..CollisionInduced as CIA
using ..PrimordialNet: get_photo_table
using ..Residuals: _line_colliders, compute_scales, residual!, idx_E

"""Power in erg/s and line closure defects from the converged stage snapshot."""
struct H2Balance
    held::Float64
    escaped::Float64
    relative::Float64
    thermal::Float64
    solves::Int
    # Signed continuum pressure work. Report separately from H₂ escape.
    rad_pressure_erg_s::Float64
    # Counts cover exactly this attempted stage, including all refreshes.
    newton::Int
    gmres::Int
    predictions::Int
    first_thermal::Float64
    thermal_zone::Int
    first_relative::Float64
    first_thermal_zone::Int
end

# Every argument of the formal sweep and material response other than
# the fixed tables and fixed solver controls. Own the arrays across calls.
const _RadiationInputs = @NamedTuple{r::Vector{Float64},u::Vector{Float64},
    ρ::Vector{Float64},T::Vector{Float64},n::NTuple{5,Vector{Float64}},
    κ::Matrix{Float64},emiss::Matrix{Float64},edges::Vector{Float64},T_cmb::Float64,cia_sha::String}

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
    last_warm::Union{Nothing,_LastTransfer}
    transfers::Int
    reuses::Int
    predictions::Int
    thermal_trials::Int
    thermal_accepted::Int
    # Raw continuum rows from the converged refresh. The driver reads
    # these only for the stages of a successful step, before the next solve.
    midpoint_rows::Vector{Float64}
    endpoint_rows::Vector{Float64}
end

H2Coupling(tables::H2Tables,nz::Int) = H2Coupling(tables,H2ALIWorkspace(nz,tables.model),
    nothing,nothing,nothing,nothing,0,0,0,0,0,Float64[],Float64[])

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

@noinline function _line_snapshot(st,old,cfg,bc,L,dt,θ,u_grid_prescribed)
    δ = zeros((st.nz+1)*L.neqn)
    sink = Dict{Symbol,Any}()
    rows = similar(δ)
    scales = compute_scales(st,cfg;dt)
    residual!(rows,δ,st,old,scales,cfg,bc,L,dt,θ;
              diag_out=sink,u_grid_prescribed,prepare_h2=old.lines === nothing)
    sink[:residual] = rows
    sink[:rad_therm] = scales.rad_therm
    sink
end

# Backtracking can make a correction arbitrarily small while the gas
# still fails its energy equation. Check the held-field residual on
# the same local energy scale as the subsequent H₂ transfer defect.
function _gas_row_closed(gas,dm,cs,dt,tol)
    energy = dm*cs^2
    isfinite(energy) && energy > 0 && abs(gas)*dt <= tol*energy
end

function _held_gas_closed(rows,combined,dm,cs,L,dt,tol)
    for k in eachindex(dm)
        offset = (k-1)*L.neqn
        gas = rows[offset+L.it]
        if combined[k]
            # In LTE the temperature equation includes the continuum.
            gas -= sum(rows[offset+idx_E(L,g)] for g in 1:L.ng)
        end
        _gas_row_closed(gas,dm[k],cs[k],dt,tol) || return false
    end
    true
end

_held_gas_closed(s,L,dt,tol) =
    _held_gas_closed(s[:residual],s[:rad_therm],s[:dm],s[:cs],L,dt,tol)

function _max_held_gas_ratio(rows,combined,dm,cs,L,dt)
    peak = 0.0
    for k in eachindex(dm)
        energy = dm[k]*cs[k]^2
        (isfinite(energy) && energy > 0) || return Inf
        offset = (k-1)*L.neqn
        gas = rows[offset+L.it]
        if combined[k]
            gas -= sum(rows[offset+idx_E(L,g)] for g in 1:L.ng)
        end
        isfinite(gas) || return Inf
        r = abs(gas)*dt/energy
        r > peak && (peak = r)
    end
    peak
end
_max_held_gas_ratio(s,L,dt) = _max_held_gas_ratio(s[:residual],s[:rad_therm],s[:dm],s[:cs],L,dt)

function _max_held_gas_polish_ratio(sink, check, L::EqLayout, dt::Float64, tol::Float64)
    check === nothing && return (_max_held_gas_ratio(sink, L, dt), false)
    rows = sink[:residual]::Vector{Float64}
    combined = sink[:rad_therm]::Vector{Bool}
    length(check.combined) == length(combined) || return (_max_held_gas_ratio(sink, L, dt), false)
    dm = sink[:dm]::Vector{Float64}
    cs = sink[:cs]::Vector{Float64}
    h2_vol_raw = get(sink, :h2_volume, nothing)
    h2_loss_raw = get(sink, :h2_loss, nothing)
    has_h2 = (h2_vol_raw isa Vector{Float64}) && (h2_loss_raw isa Vector{Float64})
    h2_vol = has_h2 ? (h2_vol_raw::Vector{Float64}) : Float64[]
    h2_loss = has_h2 ? (h2_loss_raw::Vector{Float64}) : Float64[]
    scale = check.scale
    peak = 0.0
    all_radeq = true
    for k in eachindex(dm)
        energy = dm[k] * cs[k]^2
        (isfinite(energy) && energy > 0.0) || return (Inf, false)
        offset = (k - 1) * L.neqn
        gas = rows[offset + L.it]
        if combined[k]
            gas -= sum(rows[offset + idx_E(L, g)] for g in 1:L.ng)
        end
        isfinite(gas) || return (Inf, false)
        r_dm = abs(gas) * dt / energy
        r_dm <= tol && continue
        r_k = r_dm
        if check.combined[k] != combined[k]
            all_radeq = false
        elseif !combined[k]
            s_it = scale[offset + L.it]
            p_h2 = has_h2 ? abs(h2_vol[k] * h2_loss[k]) : 0.0
            if isfinite(s_it) && s_it > 0.0 && !(p_h2 > 1.0e-3 * s_it && p_h2 * dt > 0.1 * tol * energy)
                r_k = min(r_dm, abs(gas) / s_it)
            else
                all_radeq = false
            end
        else
            s_rad = scale[offset + L.it]
            for g in 1:L.ng
                s_rad += scale[offset + idx_E(L, g)]
            end
            p_h2 = has_h2 ? abs(h2_vol[k] * h2_loss[k]) : 0.0
            if isfinite(s_rad) && s_rad > 0.0 && !(p_h2 > 1.0e-3 * s_rad && p_h2 * dt > 0.1 * tol * energy)
                r_k = min(r_dm, abs(gas) / s_rad)
            else
                all_radeq = false
            end
        end
        r_k > peak && (peak = r_k)
    end
    return (peak, all_radeq)
end

# In steady radiative-equilibrium H II / stellar-interior shells (`τ_cool = dm * cs² / P_rad << dt`)
# where H₂ line power is negligible (`|P_H2| * dt <= 0.1 * tol * dm * cs²`), the PDE gas energy equation
# is an algebraic heating-cooling balance on Jacobian throughput scale `check.scale`, so demanding
# `|gas| * dt <= tol * dm * cs²` would tighten relative cancellation by `τ_cool / dt -> 0` below Float64 precision.
@noinline function _held_gas_closed_radiative_eq(sink, check, L::EqLayout, dt::Float64, tol::Float64;
                                                 polished::Bool = false, dmax::Float64 = Inf)
    check === nothing && return false
    rows = sink[:residual]::Vector{Float64}
    combined = sink[:rad_therm]::Vector{Bool}
    length(check.combined) == length(combined) || return false
    dm = sink[:dm]::Vector{Float64}
    cs = sink[:cs]::Vector{Float64}
    h2_vol_raw = get(sink, :h2_volume, nothing)
    h2_loss_raw = get(sink, :h2_loss, nothing)
    has_h2 = (h2_vol_raw isa Vector{Float64}) && (h2_loss_raw isa Vector{Float64})
    h2_vol = has_h2 ? (h2_vol_raw::Vector{Float64}) : Float64[]
    h2_loss = has_h2 ? (h2_loss_raw::Vector{Float64}) : Float64[]
    scale = check.scale
    for k in eachindex(dm)
        energy = dm[k] * cs[k]^2
        (isfinite(energy) && energy > 0) || return false
        offset = (k - 1) * L.neqn
        gas = rows[offset + L.it]
        if combined[k]
            gas -= sum(rows[offset + idx_E(L, g)] for g in 1:L.ng)
        end
        isfinite(gas) || return false
        abs(gas) * dt <= tol * energy && continue
        check.combined[k] == combined[k] || return false
        if !combined[k]
            # Separate radiative-equilibrium gas row: strict `dm * cs²` closure is mandatory whenever H₂ line power
            # carries non-negligible share (`> 1e-3 s_it`) of thermal throughput and `> 0.1 tol dm cs² / dt`;
            # when continuum/advective throughput `s_it` dominates `P_H2` by `>= 10³×`, close at `tol * s_it`
            # (respecting binary64 cancellation scale `eps(Float64) * s_it`).
            s_it = scale[offset + L.it]
            (isfinite(s_it) && s_it > 0.0) || return false
            if has_h2 && abs(h2_vol[k] * h2_loss[k]) > 1.0e-3 * s_it &&
               abs(h2_vol[k] * h2_loss[k]) * dt > 0.1 * tol * energy
                return false
            end
            abs(gas) <= tol * s_it || return false
        else
            # Combined LTE interior row (`gas = R_it - ∑_g R_{E,g}`): close at `tol` of the bolometric `l_∞`
            # throughput sum `s_rad = s_it + ∑_g s_{E,g}` (strict `dm * cs²` closure remains mandatory whenever
            # H₂ line power exceeds `1e-3 s_rad` and `0.1 tol dm cs² / dt`).
            s_rad = scale[offset + L.it]
            for g in 1:L.ng
                s_rad += scale[offset + idx_E(L, g)]
            end
            (isfinite(s_rad) && s_rad > 0.0) || return false
            if has_h2 && abs(h2_vol[k] * h2_loss[k]) > 1.0e-3 * s_rad &&
               abs(h2_vol[k] * h2_loss[k]) * dt > 0.1 * tol * energy
                return false
            end
            abs(gas) <= tol * s_rad || return false
        end
    end
    return true
end

include("ThermalClosure.jl")

function _transfer_inputs(sink,cfg,bc)
    bc.inner_kind === :wall || throw(ArgumentError("H₂ transfer needs a closed centre"))
    r,u,ρ,T = (copy(sink[k]) for k in (:h2_r,:h2_u,:h2_rho,:h2_T))
    x,Y = sink[:h2_x],sink[:h2_Y]
    # Close the central ray exactly at the regular origin. The hydro
    # constraint can leave a roundoff-sized displacement in the trial state.
    r[1] = u[1] = 0.0
    gas = [_line_colliders(cfg,ρ[k],view(x,:,k),view(Y,:,k)) for k in eachindex(ρ)]
    n = map(name->getproperty.(gas,name),(:nH,:nH2,:nHe,:nHp,:ne))
    cia_sha = cfg.microphysics.cia_tables_sha256
    keys = isempty(cia_sha) ? (:kap_P,:emiss) : (:h2_background_kap,:h2_background_emiss)
    (;r,u,ρ,T,n,κ=copy(sink[keys[1]]),emiss=copy(sink[keys[2]]),
      edges=copy(cfg.radiation.edges_ev),T_cmb=cfg.radiation.t_cmb,cia_sha)
end

# Use the net extinction of the band containing the line. Distribute
# spontaneous emission independently, with a Planck shape within the band
# so that 4π ∫ jν dν = ρ emiss[g,k]. Scaling both Bν and its integral by
# exp(hν_low/kT) avoids 0/0 in cold gas. No division by signed extinction.
@noinline function _line_continuum_chunk!(χ::Matrix{Float64}, jν::Matrix{Float64},
                                          x, transitions, pt, group_ids::Vector{Tuple{Int,Float64,Vector{Int}}},
                                          cia, k1::Int, k2::Int)
    k1 <= k2 || return nothing
    has_cia = cia !== nothing
    @inbounds for (g, ν0, ids) in group_ids
        for k in k1:k2
            T = x.T[k]
            norm = 4SIGMA_SB*T^4*_b_group_scaled_bs(pt,g,T)
            norm > 0 && isfinite(norm) || error("Invalid Planck integral in group $g at $T K")
            ρk = x.ρ[k]
            χ_gk = ρk*x.κ[g,k]
            em_norm = ρk*x.emiss[g,k]/norm
            inv_kT = 1.0/(K_BOLTZ*T)
            for i in ids
                ν = transitions[i].ν
                scaled_B = (2H_PLANCK*ν^3/C_LIGHT^2) *
                    exp(-H_PLANCK*(ν-ν0)*inv_kT)/(-expm1(-H_PLANCK*ν*inv_kT))
                χ[i,k] = χ_gk
                jν[i,k] = em_norm*scaled_B
            end
        end
    end
    if has_cia
        nH,nH2,nHe = x.n
        @inbounds for k in k1:k2
            T = x.T[k]
            inv_kT = 1.0/(K_BOLTZ*T)
            b = CIA.brackets(cia.spectrum,T)
            for (i,ν) in enumerate(cia.transitions)
                α = CIA.absorption(cia.spectrum,cia.first_line+i-1,b,nH2[k],nHe[k],nH[k])
                χ[i,k] += α
                y = H_PLANCK*ν*inv_kT
                jν[i,k] += α*(2H_PLANCK*ν^3/C_LIGHT^2)*exp(-y)/(-expm1(-y))
            end
        end
    end
    return nothing
end

function _line_continuum(x,transitions)
    nz = length(x.T)
    pt = get_photo_table(size(x.κ,1),x.edges)
    groups = [searchsortedlast(pt.lo_ev,H_PLANCK*tr.ν/EV_ERG) for tr in transitions]
    χ = zeros(length(groups),nz)
    jν = similar(χ)
    group_ids = Tuple{Int,Float64,Vector{Int}}[(g, pt.lo_ev[g]*EV_ERG/H_PLANCK, findall(==(g),groups)) for g in unique(groups)]
    cia = if !isempty(get(x,:cia_sha,""))
        c = get_opacity_table(pt.ng,x.edges,x.cia_sha).cia
        c.transitions == getproperty.(transitions,:ν) || error("CIA line frequencies changed")
        c
    else
        nothing
    end
    nw = min(nz, max(Threads.nthreads(), 1))
    if nw > 1 && nz >= 16
        titan_pfor(nw) do tid
            k1 = ((tid - 1) * nz) ÷ nw + 1
            k2 = (tid * nz) ÷ nw
            _line_continuum_chunk!(χ, jν, x, transitions, pt, group_ids, cia, k1, k2)
        end
    else
        _line_continuum_chunk!(χ, jν, x, transitions, pt, group_ids, cia, 1, nz)
    end
    SpectralContinuum(χ,jν)
end

@noinline function _transfer!(lines::H2Coupling,sink,cfg,bc;guess=nothing,allow_warm_reuse::Bool=false)
    input = _transfer_inputs(sink,cfg,bc)
    last = lines.last
    if last !== nothing && isequal(input,last.inputs)
        # At a saved endpoint the explorer and the next Eulerian predictor
        # often request exactly this field, including its diagnostic arrays.
        lines.reuses += 1
        return last.field
    end
    if allow_warm_reuse && guess === nothing
        warm = lines.last_warm
        if warm !== nothing && isequal(input,warm.inputs)
            lines.reuses += 1
            return warm.field
        end
    end
    # A failed sweep may have overwritten any workspace array.
    lines.last = nothing
    lines.last_warm = nothing
    lines.transfers += 1
    (;r,u,ρ,T,n,T_cmb) = input
    continuum = _line_continuum(input,lines.tables.model.transitions)
    field = material_field!(lines.ws,lines.tables,r,ρ,T,n...,continuum;u,T_cmb,tol=1e-12,guess)
    # Cache only fields that an explorer or a restart can reconstruct
    # from the input alone, down to the last bit of each population.
    cached = _LastTransfer(input,field)
    if guess === nothing
        lines.last = cached
    else
        lines.last_warm = cached
    end
    field
end

function initialize_h2!(st,cfg,bc,lines::H2Coupling)
    st.step == 0 && st.time == 0 && st.time_lo == 0 || throw(ArgumentError("Only initialize a fresh H₂ cloud"))
    check_h2_mode(st,cfg,lines)
    sink = _line_snapshot(st,build_old_stage(st,cfg),cfg,bc,EqLayout(cfg),st.dt_next,1.0,nothing)
    _transfer!(lines,sink,cfg,bc)
    copyto!(st.h2_pops,lines.ws.pops)
    nothing
end

@noinline function _line_balance(sink,ws,dt,iteration;newton,gmres,predictions,first_refresh)
    held = sink[:h2_volume] .* sink[:h2_loss]
    fresh = diff(ws.luminosity)
    change = fresh .- held
    # Do not cancel heating against cooling. Require both convergence of
    # the line budget and small errors relative to each cell's thermal scale.
    scale = sum(abs,fresh)
    relative = scale > 0 ? sum(abs,change)/scale : all(iszero,change) ? 0.0 : Inf
    defect = dt .* change ./ (sink[:dm] .* sink[:cs].^2)
    thermal,zone = findmax(abs,defect)
    balance = H2Balance(sum(held),last(ws.luminosity),relative,thermal,
                        iteration,sink[:rad_pressure_erg_s],newton,gmres,predictions,
                        isnothing(first_refresh) ? thermal : first_refresh.thermal,zone,
                        isnothing(first_refresh) ? relative : first_refresh.relative,
                        isnothing(first_refresh) ? zone : first_refresh.thermal_zone)
    balance, defect
end

# Minimize ‖r + a (r - p)‖₂ for successive signed thermal defects.
# An unresolved direction gives an ordinary unaccelerated iteration.
function _line_secant_weight(r,p)
    top = bottom = 0.0
    for k in eachindex(r,p)
        d = r[k]-p[k]
        top += d*r[k]
        bottom += d*d
    end
    iszero(bottom) || !isfinite(bottom) ? 0.0 : -top/bottom
end

# Only predict the held material coefficients. Continuum absorption in
# material_cooling! is per mass. The latest ortho fraction is a starting
# guess for the local solve. Never modify the formal sweep or its cache.
function _line_prediction(f,p,a)
    isfinite(a) && !iszero(a) || return f
    mix(x,y) = x + a*(x-y)
    β = mix.(f.β,p.β)
    J = mix.(f.J,p.J)
    absorbed = f.ρ .* mix.(f.absorbed ./ f.ρ,p.absorbed ./ p.ρ)
    all(x->0<=x<Inf,β) && all(x->0<=x<Inf,J) && all(isfinite,absorbed) || return f
    H2MaterialField(f.tables,β,J,f.ortho,f.ρ,absorbed)
end

const _LineHistoryEntry = @NamedTuple{field::H2MaterialField, defect::Vector{Float64}}

@noinline function _solve_small_gram(G::Matrix{Float64}, b::Vector{Float64}, m::Int)
    if m == 2
        det = G[1,1]*G[2,2] - G[1,2]*G[2,1]
        (isfinite(det) && det > 1.0e-24 * G[1,1] * G[2,2]) || return nothing
        return [(G[2,2]*b[1] - G[1,2]*b[2])/det, (G[1,1]*b[2] - G[2,1]*b[1])/det]
    elseif m == 3
        c11 = G[2,2]*G[3,3] - G[2,3]*G[3,2]
        c12 = -(G[2,1]*G[3,3] - G[2,3]*G[3,1])
        c13 = G[2,1]*G[3,2] - G[2,2]*G[3,1]
        det = G[1,1]*c11 + G[1,2]*c12 + G[1,3]*c13
        scale = G[1,1]*G[2,2]*G[3,3]
        (isfinite(det) && scale > 0.0 && det > 1.0e-24 * scale) || return nothing
        c21 = -(G[1,2]*G[3,3] - G[1,3]*G[3,2])
        c22 = G[1,1]*G[3,3] - G[1,3]*G[3,1]
        c23 = -(G[1,1]*G[3,2] - G[1,2]*G[3,1])
        c31 = G[1,2]*G[2,3] - G[1,3]*G[2,2]
        c32 = -(G[1,1]*G[2,3] - G[1,3]*G[2,1])
        c33 = G[1,1]*G[2,2] - G[1,2]*G[2,1]
        return [(c11*b[1] + c21*b[2] + c31*b[3])/det,
                (c12*b[1] + c22*b[2] + c32*b[3])/det,
                (c13*b[1] + c23*b[2] + c33*b[3])/det]
    end
    return nothing
end

@noinline function _line_anderson_prediction(history::Vector{_LineHistoryEntry}, f::H2MaterialField, defect::Vector{Float64})
    nh = length(history)
    nh == 0 && return f
    if nh >= 2
        d_norm2 = sum(abs2, defect)
        if d_norm2 > 0.0 && isfinite(d_norm2)
            for m in min(3, nh):-1:2
                sub = @view history[(nh - m + 1):nh]
                G = zeros(Float64, m, m)
                rhs = zeros(Float64, m)
                trG = 0.0
                @inbounds for i in 1:m
                    di = sub[i].defect
                    for j in i:m
                        dj = sub[j].defect
                        s = 0.0
                        for k in eachindex(defect)
                            s += (defect[k] - di[k]) * (defect[k] - dj[k])
                        end
                        G[i, j] = G[j, i] = s
                    end
                    trG += G[i, i]
                    sb = 0.0
                    for k in eachindex(defect)
                        sb -= (defect[k] - di[k]) * defect[k]
                    end
                    rhs[i] = sb
                end
                (trG > 0.0 && isfinite(trG)) || continue
                reg = 1.0e-12 * (trG / m)
                for i in 1:m
                    G[i, i] += reg
                end
                θ = _solve_small_gram(G, rhs, m)
                θ === nothing && continue
                (all(isfinite, θ) && sum(abs, θ) <= 8.0) || continue
                pred_norm2 = 0.0
                @inbounds for k in eachindex(defect)
                    rk = defect[k]
                    for i in 1:m
                        rk += θ[i] * (defect[k] - sub[i].defect[k])
                    end
                    pred_norm2 += rk * rk
                end
                pred_norm2 < 0.95 * d_norm2 || continue
                β = copy(f.β)
                J = copy(f.J)
                abs_m = f.absorbed ./ f.ρ
                @inbounds for i in 1:m
                    wi = θ[i]
                    hi = sub[i].field
                    @. β += wi * (f.β - hi.β)
                    @. J += wi * (f.J - hi.J)
                    @. abs_m += wi * ((f.absorbed / f.ρ) - (hi.absorbed / hi.ρ))
                end
                absorbed = f.ρ .* abs_m
                if all(x -> 0 <= x < Inf, β) && all(x -> 0 <= x < Inf, J) && all(isfinite, absorbed)
                    return H2MaterialField(f.tables, β, J, f.ortho, f.ρ, absorbed)
                end
            end
        end
    end
    prev = history[end]
    return _line_prediction(f, prev.field, _line_secant_weight(defect, prev.defect))
end

# The converged TR transfer samples the gas at a fraction GAMMA/2
# of the step. Extrapolate its material coefficients to the endpoint.
# A rejected extrapolation must start with the ordinary endpoint sweep.
function _endpoint_prediction(mid,initial)
    p = GAMMA/2
    trial = _line_prediction(mid,initial,(1-p)/p)
    trial === mid ? nothing : trial
end

function _accept_ir!(st,old,sink,θ)
    old.ir === nothing && return true
    haskey(sink,:ir_shift) && sink[:ir_shift] === nothing && return false
    # A midpoint extrapolation can undershoot. Reject the stage through
    # the usual rollback path if TOTAL intensity becomes negative. This
    # check does not apply to the fictitious BDF2 history.
    h = TimeRays.endpoint!(st.ir_history,old.ir,sink[:ir_trial],θ)
    for d in 1:2, i in axes(h,1)
        I = (sink[:ir_bath]+h[i,d])+h[i,d+2]
        0<=I<Inf || return false
    end
    true
end

# For a fixed sphere, freeze transport, opacity, emission and work at the
# converged TR stage. The remaining energy row increases linearly with
# endpoint E. A positive residual at E=0 cannot be removed by any positive
# E alone. Count these powers without inter-group cancellation. Group 1
# has its own angular endpoint test and compensated storage.
function _midpoint_defect(st,L,dt,rows,dm,cs,kap)
    peak = nothing
    for k in 1:st.nz
        acoustic = dm[k]*cs[k]^2
        volume = zone_volume(st.r[k],st.r[k+1],true)
        power = largest = 0.0
        group = 0
        for g in 2:L.ng
            slope = _group_slope(volume/dt,0.5,dm[k],kap[g,k])
            excess = rows[(k-1)*L.neqn+idx_E(L,g)] - slope*st.E[g,k]
            if !(0 < acoustic < Inf && slope > 0 && isfinite(excess))
                return (;shell=k,group=g,erg=Inf,acoustic,fraction=Inf)
            end
            power += max(0.0,excess)
            if excess > largest
                largest,group = excess,g
            end
        end
        # Same quadrature as the step energy budget and the same local
        # energy scale as the thermal H₂ convergence test.
        erg = dt*(1+B_BDF)*power
        fraction = erg/acoustic
        if isnothing(peak) || fraction > peak.fraction
            peak = (;shell=k,group,erg,acoustic,fraction)
        end
    end
    peak
end

@noinline function _finish_ir!(result,st,old,sink,L,dt,θ)
    _accept_ir!(st,old,sink,θ) || return (;result...,converged=false)
    if old.ir !== nothing && θ == 0.5 && L.ng > 1
        midpoint = _midpoint_defect(st,L,dt,sink[:residual]::Vector{Float64},sink[:dm]::Vector{Float64},sink[:cs]::Vector{Float64},sink[:kap_E]::Matrix{Float64})
        return (;result...,midpoint)
    end
    result
end

@noinline function _solve_stage!(::Nothing,st,old,nk,cfg,bc,L,dt,θ;
                                 u_grid_prescribed=nothing,
                                 trace_x_weight::Float64=1e-8,
                                 underflow_guard::Float64=1e-250,
                                 allow_cross_stage_reuse::Bool=false,
                                 line_seed=nothing,
                                 angular_response=nothing)
    gm_start = nk.gmres_total
    result = newton_solve!(st,old,nk,cfg,bc,L,dt,θ;
                           u_grid_prescribed,trace_x_weight,underflow_guard,
                           allow_cross_stage_reuse,angular_response)
    if result.converged
        gm_stage  = nk.gmres_total - gm_start
        gm_per_it = Float64(gm_stage) / max(Float64(result.niters), 1.0)
        s_d0_gm   = clamp(nk.last_stage_d0 / 0.25, 0.0, 1.0)
        w_gm      = s_d0_gm * clamp((Float64(gm_stage) - 110.0) / 70.0, 0.0, 1.0)
        theta_gm  = (w_gm > 0.0 && gm_per_it > 16.0) ?
                    (w_gm * clamp(0.23 * (gm_per_it - 16.0) / 12.0, 0.0, 0.45)) : 0.0
        nk.last_stage_theta = max(nk.last_stage_theta, theta_gm)
    end
    if result.converged && old.ir !== nothing
        sink = _line_snapshot(st,old,cfg,bc,L,dt,θ,u_grid_prescribed)
        return _finish_ir!(result,st,old,sink,L,dt,θ)
    end
    result
end

@noinline function _solve_stage!(lines::H2Coupling,st,old,nk,cfg,bc,L,dt,θ;
                       u_grid_prescribed=nothing,
                       trace_x_weight::Float64=1e-8,
                       underflow_guard::Float64=1e-250,
                       allow_cross_stage_reuse::Bool=false,
                       line_seed=nothing,
                       angular_response=nothing)
    gm_start, pred_start = nk.gmres_total, lines.predictions
    predicted = line_seed !== nothing
    if predicted
        field = line_seed
        lines.predictions += 1
    else
        sink = _line_snapshot(st,old,cfg,bc,L,dt,θ,u_grid_prescribed)
        field = _transfer!(lines,sink,cfg,bc;allow_warm_reuse=(cfg.solver.h2_local_start && θ == 1.0))
    end
    initial = field
    niters = ncauchy = 0
    history = _LineHistoryEntry[]
    first_refresh = nothing
    tol_next = 0.0
    polished_held = false
    n_held_polishes = 0
    prev_check::Union{Nothing,StepCheck} = nothing
    best_bal = Inf
    theta_pde = 0.0
    d0_pde = 0.0
    have_d0 = false
    max_cum_nit = max(round(Int, 1.65 * cfg.solver.newton_max_iter), cfg.solver.newton_max_iter)
    # The nonlinear iteration budget caps radiation refreshes as well.
    # Exhaustion rejects the stage through the standard timestep retry.
    for iteration in 1:cfg.solver.newton_max_iter
        coupled = _with_lines(old,field,st.nz)
        allow_reuse = !polished_held && (iteration == 1 ? allow_cross_stage_reuse : cfg.solver.h2_precond_reuse)
        st_pre_polish = polished_held ? copy(st) : nothing
        result = newton_solve!(st,coupled,nk,cfg,bc,L,dt,θ;
            u_grid_prescribed,trace_x_weight,underflow_guard,
            allow_cross_stage_reuse=allow_reuse,tol_override=tol_next,angular_response)
        if !polished_held
            if !have_d0
                d0_pde = nk.last_stage_d0
                have_d0 = true
            end
            if result.converged
                theta_pde = max(theta_pde, nk.last_stage_theta)
            end
        end
        niters += result.niters
        ncauchy += result.ncauchy
        status = (;result...,niters,ncauchy)
        if !result.converged
            if st_pre_polish !== nothing && result.trueres <= cfg.solver.newton_tol
                sc_pol = compute_scales(st, cfg; dt = dt,
                                        rad_therm_fixed = prev_check !== nothing ? prev_check.combined : nothing)
                if _admissible_convection(st, L, cfg, sc_pol, cfg.solver.newton_tol)
                    sink_pol = _line_snapshot(st, coupled, cfg, bc, L, dt, θ, u_grid_prescribed)
                    rows_pol = sink_pol[:residual]::Vector{Float64}
                    chk_ok = prev_check !== nothing &&
                             _final_merit(st, L, prev_check.trace_weight, rows_pol, prev_check.scale) <= cfg.solver.newton_tol &&
                             (_held_gas_closed(sink_pol, L, dt, cfg.solver.newton_tol) ||
                              _held_gas_closed_radiative_eq(sink_pol, prev_check, L, dt, cfg.solver.newton_tol;
                                                            polished = true, dmax = result.dmax))
                    if chk_ok
                        result = (converged = true, niters = result.niters,
                                  dmax = min(result.dmax, 0.25 * cfg.solver.newton_tol),
                                  trueres = result.trueres, ncauchy = result.ncauchy)
                        status = (; result..., niters, ncauchy)
                        nk.step_check = prev_check
                    end
                end
            end
            if !result.converged
                nk.last_stage_d0 = have_d0 ? d0_pde : nk.last_stage_d0
                nk.last_stage_theta = max(nk.last_stage_theta, 1.05)
                if st_pre_polish !== nothing
                    copyto!(st, st_pre_polish)
                    return (;status..., converged = false)
                end
                return status
            end
        end
        sink = _line_snapshot(st,coupled,cfg,bc,L,dt,θ,u_grid_prescribed)
        # Count the solve against the existing budget. Retry with this
        # same field before spending another transfer or updating secants.
        required = !_held_gas_closed(sink,L,dt,cfg.solver.newton_tol)
        check = nk.step_check
        check !== nothing && (prev_check = check)
        pol_floor = min(1.0e-8, 1.0e-2 * cfg.solver.newton_tol)
        if required && check === nothing
            if n_held_polishes >= 2
                nk.last_fail_reason = :held_gas_no_check
                nk.last_stage_theta = 1.15
                nk.last_stage_d0    = d0_pde
                return (;status..., converged = false)
            end
            g_rat, all_radeq = _max_held_gas_polish_ratio(sink, prev_check, L, dt, cfg.solver.newton_tol)
            flr_eff = all_radeq ? max(pol_floor, 0.02 * cfg.solver.newton_tol) : pol_floor
            cap_eff = all_radeq ? 0.20 * cfg.solver.newton_tol : 0.05 * cfg.solver.newton_tol
            tol_target = (isfinite(g_rat) && g_rat > 0.0) ?
                clamp(cap_eff * sqrt(cfg.solver.newton_tol / max(g_rat, cfg.solver.newton_tol)), flr_eff, cap_eff) :
                cap_eff
            tol_next = tol_next > 0.0 ? max(flr_eff, min(0.5 * tol_next, tol_target)) : tol_target
            polished_held = true
            n_held_polishes += 1
            continue
        end
        # Even a closed gas row can hide a large individual line error.
        # Try one further reduction within the same Newton budget. Only
        # a failed mandatory correction requires another Newton solve.
        extra = cfg.solver.compensated_atomic_lines && check !== nothing
        for _ in 1:(required+extra)
            lines.thermal_trials += 1
            corrected = _correct_thermal_groups!(st,coupled,nk,cfg,bc,L,dt,θ,sink,status,check)
            corrected === nothing && break
            sink,status = corrected
            lines.thermal_accepted += 1
            required = !_held_gas_closed(sink,L,dt,cfg.solver.newton_tol)
            (!required && !extra) && break
        end
        if required && _held_gas_closed_radiative_eq(sink, check, L, dt, cfg.solver.newton_tol;
                                                     polished = polished_held, dmax = status.dmax)
            required = false
        end
        if required
            if n_held_polishes < 2
                g_rat, all_radeq = _max_held_gas_polish_ratio(sink, check, L, dt, cfg.solver.newton_tol)
                flr_eff = all_radeq ? max(pol_floor, 0.02 * cfg.solver.newton_tol) : pol_floor
                cap_eff = all_radeq ? 0.20 * cfg.solver.newton_tol : 0.05 * cfg.solver.newton_tol
                tol_target = (isfinite(g_rat) && g_rat > 0.0) ?
                    clamp(cap_eff * sqrt(cfg.solver.newton_tol / max(g_rat, cfg.solver.newton_tol)), flr_eff, cap_eff) :
                    cap_eff
                tol_next = tol_next > 0.0 ? max(flr_eff, min(0.5 * tol_next, tol_target)) : tol_target
                polished_held = true
                n_held_polishes += 1
                continue
            end
            nk.last_fail_reason = :held_gas_unclosed
            nk.last_stage_theta = 1.15
            nk.last_stage_d0    = d0_pde
            return (;status..., converged = false)
        end
        tol_next = 0.0
        polished_held = false
        n_held_polishes = 0
        # Keep every potential θ == 1 checkpoint on the canonical, reproducible LTE start
        # so predicted endpoint iterations can also close immediately when small.
        guess = cfg.solver.h2_local_start && θ == 0.5 ? field : nothing
        field = _transfer!(lines,sink,cfg,bc;guess)
        balance, defect = _line_balance(sink,lines.ws,dt,iteration;newton=niters,
            gmres=nk.gmres_total-gm_start,predictions=lines.predictions-pred_start,first_refresh)
        isnothing(first_refresh) && (first_refresh = balance)
        bal = max(balance.relative,balance.thermal)
        small = bal <= cfg.solver.h2_coupling_tol
        if small
            status = _finish_ir!(status,st,old,sink,L,dt,θ)
            if !status.converged
                nk.last_fail_reason = :ir_positivity
                nk.last_stage_theta = 1.15
                nk.last_stage_d0    = d0_pde
                return status
            end
            tol_h2 = cfg.solver.h2_coupling_tol
            tol_n  = cfg.solver.newton_tol
            bal_1  = max(first_refresh.relative, first_refresh.thermal)
            s_fp   = clamp((bal_1 - 5.0 * tol_h2) / max(45.0 * tol_h2, 1.0e-30), 0.0, 1.0) *
                     clamp(Float64(iteration - 3) / 2.0, 0.0, 1.0)
            theta_fp = (iteration >= 4 && s_fp > 0.0) ?
                (0.42 * s_fp * ((clamp(bal, 0.1 * tol_h2, max(bal_1, tol_h2)) / max(bal_1, 10.0 * tol_h2)) ^ (1.0 / (iteration - 1)))) :
                0.0
            m_eff = max(Float64(niters) - 2.0 * Float64(max(iteration - 1, 0)), 1.0)
            d1_tot = max(d0_pde, tol_n)
            s_d0_tot = clamp(d0_pde / 0.25, 0.0, 1.0)
            theta_tot = (m_eff > 1.5 && d0_pde > tol_n) ?
                (s_d0_tot * ((min(0.1 * tol_n, d1_tot) / d1_tot) ^ (1.0 / (m_eff - 1.0)))) : 0.0
            theta_it_tot = m_eff > 7.0 ? clamp(0.23 * (m_eff - 5.5) / 6.0, 0.0, 0.85) : 0.0
            gm_stage  = nk.gmres_total - gm_start
            gm_per_it = Float64(gm_stage) / max(Float64(niters), 1.0)
            w_gm      = s_d0_tot * clamp((Float64(gm_stage) - 110.0) / 70.0, 0.0, 1.0)
            theta_gm  = (w_gm > 0.0 && gm_per_it > 16.0) ?
                        (w_gm * clamp(0.23 * (gm_per_it - 16.0) / 12.0, 0.0, 0.45)) : 0.0
            nk.last_stage_theta = max(theta_pde, theta_fp, theta_tot, theta_it_tot, theta_gm)
            nk.last_stage_d0    = d0_pde
            if θ == 1
                lines.endpoint = balance
                lines.endpoint_rows = sink[:residual]::Vector{Float64}
                copyto!(st.h2_pops,lines.ws.pops)
            else
                lines.midpoint = balance
                lines.midpoint_rows = sink[:residual]::Vector{Float64}
                # Only predict if a TR refresh actually failed line closure on iteration 1.
                if cfg.solver.h2_iteration === :midpoint_secant && !isempty(history)
                    return (;status...,line_seed=_endpoint_prediction(field,initial))
                end
            end
            return status
        end
        if (cfg.solver.newton_max_iter >= 4 && niters >= max_cum_nit) ||
           (iteration >= 4 && bal > 0.85 * best_bal)
            nk.last_fail_reason = :h2_outer_stag
            nk.last_stage_theta = 1.25
            nk.last_stage_d0    = d0_pde
            return (;converged=false,niters,dmax=Inf,trueres=Inf,ncauchy)
        end
        best_bal = min(best_bal, bal)
        predicted = false
        if cfg.solver.h2_iteration in (:secant,:midpoint_secant)
            fresh = field
            if !isempty(history) && iteration+1 <= cfg.solver.newton_max_iter
                field = _line_anderson_prediction(history, fresh, defect)
                predicted = field !== fresh
                predicted && (lines.predictions += 1)
            end
            push!(history, (;field=fresh,defect))
        end
    end
    nk.last_fail_reason = :h2_outer_maxit
    nk.last_stage_theta = 1.25
    nk.last_stage_d0    = d0_pde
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
