# Small weighted radiation residuals can dominate the gas balance on
# either side of the switch between combined and separate equations.
using ..NewtonKrylov: StepCheck, _final_merit, _admissible_convection

_group_slope(storage,θ,dm,κ) = storage+θ*dm*(C_LIGHT*κ)

function _thermal_proposal!(trial,L,dt,θ,rows,dm,cs,κ,combined,mask,tol,room;
                            include_ir=!isempty(trial.E_lo))
    change = 0.0
    for k in 1:trial.nz
        # Preserve the combined-row correction. For a separate equation
        # the temperature row already holds the gas residual. Leave a
        # passing separate row alone, even if another shell failed.
        if !combined[k] && _gas_row_closed(rows[(k-1)*L.neqn+L.it],dm[k],cs[k],dt,tol)
            continue
        end
        storage = zone_volume(trial.r[k],trial.r[k+1],true)/dt
        # The slope holds emissivity, opacity, transport and work fixed.
        for g in (include_ir ? 1 : 2):L.ng
            i = (k-1)*L.neqn+idx_E(L,g)
            mask[i] && continue
            slope = _group_slope(storage,θ,dm[k],κ[g,k])
            isfinite(slope) && slope>0 || continue
            energy = trial.E[g,k]
            energy>0 || continue
            shift = -rows[i]/slope
            if g <= size(trial.E_lo,1)
                # The low word contributes to storage.
                # A shift below one ulp can still close the gas equation.
                relative = abs(shift)/energy
                relative<=room || continue
                result = Base.TwicePrecision{Float64}(energy,trial.E_lo[g,k])+shift
                isfinite(result.hi) && result.hi>0 && result.hi+result.lo==result.hi || continue
                trial.E[g,k],trial.E_lo[g,k] = result.hi,result.lo
            else
                root = energy+shift
                isfinite(root) && root>0 || continue
                relative = abs(root-energy)/energy
                relative<=room || continue
                trial.E[g,k] = root
            end
            change = max(change,relative)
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

# The caller already checked the original gas residual. Evaluate all
# equations with the same H₂ field before installing any candidate.
function _correct_thermal_groups!(st,old,nk,cfg,bc,L,dt,θ,before,status,check::StepCheck)
    tol = cfg.solver.newton_tol
    check.combined==before[:rad_therm] || return nothing
    trial = copy(st)
    # Reuse the trial storage if the IR-inclusive update fails. Only
    # retry when the original proposal would actually differ.
    for include_ir in (isempty(st.E_lo) ? (false,) : (true,false))
        change = _thermal_proposal!(trial,L,dt,θ,before[:residual],before[:dm],before[:cs],
                                    before[:kap_E],check.combined,nk.floor_mask,tol,tol-status.dmax;
                                    include_ir)
        result = _check_thermal_trial!(st,trial,old,nk,cfg,bc,L,dt,θ,before,status,check,change)
        (result !== nothing || !include_ir) && return result
        view(trial.E_lo,1,:)==view(st.E_lo,1,:) && view(trial.E,1,:)==view(st.E,1,:) && return nothing
        copyto!(trial.E,st.E)
        copyto!(trial.E_lo,st.E_lo)
    end
    return nothing
end

function _check_thermal_trial!(st,trial,old,nk,cfg,bc,L,dt,θ,before,status,check,change)
    tol = cfg.solver.newton_tol
    change>0 && status.dmax+change<=tol || return nothing
    after = _line_snapshot(trial,old,cfg,bc,L,dt,θ,nothing)
    after[:rad_therm]==check.combined || return nothing
    _held_gas_closed(after,L,dt,tol) || return nothing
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
