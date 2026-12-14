# Compare the temporal gravity term and scalar versus angular storage
# on each accepted substep. Keep the original integrator and both clocks.
include("cloud_ledger_rows.jl")

function gravity_refinement(lit,root,pin,out,steps;trial=nothing,save_substeps=false)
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
        angular_delta = sum(ray .- old.dV .* ir_change.(Ref(a),Ref(b),1:b.nz))
        row = (;info.step,info.bins,info.bin,info.dt_used,info.time_s,info.time_lo_s,
               ledger.imbalance,ledger.flux_work,dgrav,gravity,temporal,angular_delta,
               rho=b.rho[1],T=b.T[1],u1=b.u[2],u13=b.u[14])
        all(isfinite,values(row)) || error("Nonfinite gravity diagnostic")
        Experiment.append_row(joinpath(out,"gravity.csv"),row)
    end
    for k in steps
        trial_reference = if trial !== nothing
            path = joinpath(trial,string(k),"bins-1.h5")
            saved,settings = load_checkpoint(path)
            settings==cfg && saved.step==k && _clock(saved)==_clock(archived_cloud_state(root,cfg,k)) ||
                error("Trial must span one original interval")
            path
        end
        refine_cloud_step(tables,root,joinpath(out,string(k)),k,[1,2,4,8];observe,trial_reference,save_substeps)
    end
    verify_cloud_inputs(root,pin,inputs)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    args = copy(ARGS)
    trial = startswith(args[end],"--trial=") ? split(pop!(args),'=';limit=2)[2] : nothing
    save_substeps = args[end]=="--save-substeps"
    save_substeps && pop!(args)
    gravity_refinement(args[1:4]...,parse.(Int,args[5:end]);trial,save_substeps)
end
