# Experimental, process-local Newton trial. Only the diagnostic driver
# loads this code. No accepted checkpoint is modified or resumed.
using Titan.MeshMotion: zone_volume, is_spherical
using Titan.Trbdf2: compute_scales
using Titan.Residuals: idx_E
using Titan.Constants: C_LIGHT

function group_proposal(st,L,h,theta,before,thermal;mask=nothing,room=Inf)
    trial = copy(st)
    change = 0.
    count = 0
    for k in 1:st.nz
        thermal[k] || continue
        volume = zone_volume(st.r[k],st.r[k+1],true)
        for g in 2:L.ng
            i = (k-1)*L.neqn+idx_E(L,g)
            mask !== nothing && mask[i] && continue
            slope = volume/h+theta*before[:dm][k]*(C_LIGHT*before[:kap_E][g,k])
            isfinite(slope) && slope>0 || error("Invalid slope")
            energy = st.E[g,k]
            root = energy-before[:residual][i]/slope
            isfinite(root) && root>=0 && root!=energy || continue
            # Keep the combined update within the original Newton budget.
            relative = energy==0 ? Inf : abs(root-energy)/energy
            relative<=room || continue
            change = max(change,relative)
            count += 1
            trial.E[g,k] = root
        end
    end
    (;trial,change,count)
end

function radiation_power(rows,L,nz)
    power = 0.
    for k in 1:nz, g in 1:L.ng
        power += abs(rows[(k-1)*L.neqn+idx_E(L,g)])
    end
    power
end

const corrections = NamedTuple[]

# Called at a normal convergence exit, before final acceptance and
# the next H₂ transfer. Keep the original solution if a guard fails.
function test_groups!(st,old,nk,cfg,bc,L,dt,theta,sc,scale,weight,trace_weight,
                      tol,cap,tr,dmax,iteration,guarded;gate=nothing)
    cfg.mesh.mode==:eulerian && is_spherical(cfg.mesh) || error("Expected a fixed sphere")
    before = _line_snapshot(st,old,cfg,bc,L,dt,theta,nothing)
    original = before[:residual]
    gate !== nothing && gate(before) && return weight,tr,dmax
    thermal = compute_scales(st,cfg;dt).rad_therm
    # For the guarded arm restrict each relative change to the present
    # dimensionless residual and demand non-increase on the full system.
    # A trial can otherwise perturb tiny group energies in weak absorbers
    # even when the dominant contribution is deep in the core.
    room = guarded ? min(tr,tol-dmax) : tol-dmax
    (;trial,change,count) = group_proposal(st,L,dt,theta,before,thermal;
                                          mask=nk.floor_mask,room)
    after = _line_snapshot(trial,old,cfg,bc,L,dt,theta,nothing)
    rows = after[:residual]
    trial_weight = Titan.NewtonKrylov._row_weights(trial,L,trace_weight)
    merit = 0.
    for i in eachindex(rows)
        merit = max(merit,abs(rows[i])/(scale[i]>0 ? scale[i] : 1.)*trial_weight[i])
    end
    start = radiation_power(original,L,st.nz)
    proposed = radiation_power(rows,L,st.nz)
    sc_new = compute_scales(trial,cfg;dt)
    same = thermal==sc.rad_therm==sc_new.rad_therm
    accepted = same && count>0 && proposed<start && dmax+change<=tol &&
               isfinite(merit) && merit<=cap && (!guarded || merit<=tr) &&
               Titan.NewtonKrylov._admissible_convection(trial,L,cfg,sc_new,tol) &&
               (gate === nothing || gate(after))
    push!(corrections,(;theta,dt,iteration,count,change,dmax,tol,tr,merit,cap,
                        same,start,proposed,accepted))
    if accepted
        copyto!(st.E,trial.E)
        copyto!(nk.R_try,rows)
        return trial_weight,merit,dmax+change
    end
    weight,tr,dmax
end
