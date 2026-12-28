# Small weighted radiation residuals can dominate the gas balance on
# either side of the switch between combined and separate equations.
using ..NewtonKrylov: StepCheck, _final_merit, _admissible_convection

_group_slope(storage,θ,dm,κ) = storage+θ*dm*(C_LIGHT*κ)

function _thermal_proposal!(trial,L,dt,θ,rows,dm,cs,κ,combined,mask,tol,room;
                            include_ir=!isempty(trial.E_lo),line_slope=nothing,
                            prev_rows=nothing,prev_shifts=nothing)
    change = 0.0
    use_secant = prev_rows !== nothing && prev_shifts !== nothing
    for k in 1:trial.nz
        # Preserve the combined-row correction. For a separate equation
        # the temperature row already holds the gas residual. Leave a
        # passing separate row alone, even if another shell failed.
        if !combined[k] && _gas_row_closed(rows[(k-1)*L.neqn+L.it],dm[k],cs[k],dt,tol)
            if use_secant
                prev_shifts[:,k] .= 0.0
            end
            continue
        end
        volume = zone_volume(trial.r[k],trial.r[k+1],true)
        storage = volume/dt
        for g in (include_ir ? 1 : 2):L.ng
            i = (k-1)*L.neqn+idx_E(L,g)
            if mask[i]
                use_secant && (prev_shifts[g,k] = 0.0)
                continue
            end
            slope = _group_slope(storage,θ,dm[k],κ[g,k])
            # The radiation row R[idx_E(L,g)] always contains -V Λ_line(Eθ),
            # whether the thermal row is combined or separate.
            if line_slope !== nothing
                slope -= θ*volume*line_slope[g,k]
            end
            if use_secant && prev_shifts[g,k] != 0.0 && isfinite(slope) && slope > 0
                s_sec = (rows[i] - prev_rows[g,k]) / prev_shifts[g,k]
                if isfinite(s_sec) && 0.15 * slope <= s_sec <= 6.0 * slope
                    slope = s_sec
                end
            end
            if !(isfinite(slope) && slope>0)
                use_secant && (prev_shifts[g,k] = 0.0)
                continue
            end
            energy = trial.E[g,k]
            if !(energy>0)
                use_secant && (prev_shifts[g,k] = 0.0)
                continue
            end
            shift = -rows[i]/slope
            applied = 0.0
            if g <= size(trial.E_lo,1)
                # The low word contributes to storage.
                # A shift below one ulp can still close the gas equation.
                relative = abs(shift)/energy
                if relative<=room
                    result = Base.TwicePrecision{Float64}(energy,trial.E_lo[g,k])+shift
                    if isfinite(result.hi) && result.hi>0 && result.hi+result.lo==result.hi
                        trial.E[g,k],trial.E_lo[g,k] = result.hi,result.lo
                        change = max(change,relative)
                        applied = shift
                    end
                end
            else
                root = energy+shift
                if isfinite(root) && root>0
                    relative = abs(root-energy)/energy
                    if relative<=room
                        trial.E[g,k] = root
                        change = max(change,relative)
                        applied = root - energy
                    end
                end
            end
            if use_secant
                prev_rows[g,k] = rows[i]
                prev_shifts[g,k] = applied
            end
        end
    end
    change
end

function _radiation_residual_sum(rows,L,nz)
    total = 0.0
    for k in 1:nz, g in 1:L.ng
        total += abs(rows[(k-1)*L.neqn+idx_E(L,g)])
    end
    total
end

# A diagonal update freezes transport and opacity. If the new residual
# still fails the gas check, use contracting defect-correction passes before
# returning to the coupled solve. Keep all updates inside the original
# Newton budget. Relative bounds a then b compose to a + (1+a)b.
function _thermal_candidate!(snapshot,trial,L,dt,θ,before,mask,tol,dmax,include_ir,max_passes::Int=2)
    change = 0.0
    sink = before
    prev_rsum = max_passes > 2 ? _radiation_residual_sum(before[:residual],L,trial.nz) : Inf
    prev2_rsum = Inf
    prev_rows = max_passes > 2 ? zeros(Float64, L.ng, trial.nz) : nothing
    prev_shifts = max_passes > 2 ? zeros(Float64, L.ng, trial.nz) : nothing
    for pass in 1:max_passes
        room = (tol-dmax-change)/(1+change)
        room>0 || return nothing
        step = _thermal_proposal!(trial,L,dt,θ,sink[:residual],sink[:dm],sink[:cs],
                                  sink[:kap_E],before[:rad_therm],mask,tol,room;include_ir,
                                  line_slope=get(before,:line_slope,nothing),
                                  prev_rows,prev_shifts)
        step>0 || return nothing
        change += (1+change)*step
        dmax+change<=tol || return nothing
        sink = snapshot(trial)
        sink[:rad_therm]==before[:rad_therm] || return nothing
        _held_gas_closed(sink,L,dt,tol) && return (sink,change)
        if max_passes > 2
            rsum = _radiation_residual_sum(sink[:residual],L,trial.nz)
            (pass >= 3 && !(rsum < 0.98 * max(prev_rsum, prev2_rsum))) && return nothing
            prev2_rsum = prev_rsum
            prev_rsum = rsum
        end
    end
    nothing
end

# The caller already checked the original gas residual. Evaluate all
# equations with the same H₂ field before installing any candidate.
function _correct_thermal_groups!(st,old,nk,cfg,bc,L,dt,θ,before,status,check::StepCheck)
    tol = cfg.solver.newton_tol
    check.combined==before[:rad_therm] || return nothing
    trial = copy(st)
    snapshot(s) = _line_snapshot(s,old,cfg,bc,L,dt,θ,nothing)
    # Reuse the trial storage if the IR-inclusive update fails. Only
    # retry when the original proposal would actually differ.
    for include_ir in (isempty(st.E_lo) ? (false,) : (true,false))
        candidate = _thermal_candidate!(snapshot,trial,L,dt,θ,before,nk.floor_mask,tol,status.dmax,include_ir,14)
        if candidate !== nothing
            after,change = candidate
            result = _check_thermal_trial!(st,trial,nk,cfg,L,dt,before,status,check,after,change)
            result !== nothing && return result
        end
        include_ir || return nothing
        view(trial.E_lo,1,:)==view(st.E_lo,1,:) && view(trial.E,1,:)==view(st.E,1,:) && return nothing
        copyto!(trial.E,st.E)
        copyto!(trial.E_lo,st.E_lo)
    end
    return nothing
end

function _check_thermal_trial!(st,trial,nk,cfg,L,dt,before,status,check,after,change)
    tol = cfg.solver.newton_tol
    rows = after[:residual]
    _radiation_residual_sum(rows,L,st.nz) <
        _radiation_residual_sum(before[:residual],L,st.nz) || return nothing
    merit = _final_merit(trial,L,check.trace_weight,rows,check.scale)
    merit<=check.cap || return nothing
    _admissible_convection(trial,L,cfg,compute_scales(trial,cfg;dt),tol) || return nothing
    copyto!(st.E,trial.E)
    copyto!(st.E_lo,trial.E_lo)
    copyto!(nk.R_try,rows)
    after,(;status...,dmax=status.dmax+change,trueres=merit)
end
