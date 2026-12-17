# In a combined thermal row, small weighted radiation residuals can
# dominate the gas balance when the group equations are subtracted.
# Attempt one diagonal Newton correction of those energies only.
using ..NewtonKrylov: StepCheck, _final_merit, _admissible_convection

_group_slope(storage,θ,dm,κ) = storage+θ*dm*(C_LIGHT*κ)

function _thermal_proposal!(trial,L,dt,θ,rows,dm,κ,combined,mask,room)
    change = 0.0
    for k in 1:trial.nz
        combined[k] || continue
        storage = zone_volume(trial.r[k],trial.r[k+1],true)/dt
        # Group 1 has its own angular history and compensated storage.
        # The slope holds emissivity, opacity, transport and work fixed.
        for g in 2:L.ng
            i = (k-1)*L.neqn+idx_E(L,g)
            mask[i] && continue
            slope = _group_slope(storage,θ,dm[k],κ[g,k])
            isfinite(slope) && slope>0 || continue
            energy = trial.E[g,k]
            energy>0 || continue
            root = energy-rows[i]/slope
            isfinite(root) && root>0 || continue
            relative = abs(root-energy)/energy
            relative<=room || continue
            change = max(change,relative)
            trial.E[g,k] = root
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
    change = _thermal_proposal!(trial,L,dt,θ,before[:residual],before[:dm],before[:kap_E],
                                check.combined,nk.floor_mask,tol-status.dmax)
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
    copyto!(nk.R_try,rows)
    after,(;status...,dmax=status.dmax+change,trueres=merit)
end
