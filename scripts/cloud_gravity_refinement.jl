# Compare the temporal gravity term and scalar versus angular storage
# on each accepted substep. Keep the original integrator and both clocks.
include("cloud_ledger_rows.jl")

function gravity_refinement(lit,root,pin,out,steps)
    inputs = sort!(unique(vcat(steps.-1,steps)))
    verify_cloud_inputs(root,pin,inputs)
    _,cfg,bc = Experiment.restore(root)
    cfg.hydro.compatible_gravity_work && cfg.mesh.mode==:eulerian &&
        bc.outer_kind==:inflow && cfg.hydro.gravity==:newtonian &&
        cfg.radiation.transient_ir || error("Expected Run 56 configuration")
    tables = replay_tables(lit,cfg)
    mkdir(out)
    function observe(a,s,b,settings,boundary,L,info,ledger)
        (;old,t,u,delta,ray,temporal) = interval_terms(a,s,b,settings,boundary,L)
        dgrav = delta(:E_grav)
        gravity = (dgrav+(t.boundary+u.boundary))-(t.gravity+u.gravity)
        angular_delta = sum(ray .- old.dV .* (view(b.E,1,:) .- view(a.E,1,:)))
        row = (;info.step,info.bins,info.bin,info.dt_used,info.time_s,info.time_lo_s,
               ledger.imbalance,ledger.flux_work,dgrav,gravity,temporal,angular_delta,
               rho=b.rho[1],T=b.T[1],u1=b.u[2],u13=b.u[14])
        all(isfinite,values(row)) || error("Nonfinite gravity diagnostic")
        Experiment.append_row(joinpath(out,"gravity.csv"),row)
    end
    for k in steps
        refine_cloud_step(tables,root,joinpath(out,string(k)),k,[1,2,4,8];observe)
    end
    verify_cloud_inputs(root,pin,inputs)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    gravity_refinement(ARGS[1:4]...,parse.(Int,ARGS[5:end]))
end
