# Isolate the first observed drift of a regular centre. Use the trial
# solver in a fresh process. Read archived inputs only, never write state.
using Titan
using Titan.Trbdf2: H2Coupling, advance_step!
include("experiment.jl")
include("replay_tables.jl")
include("verified_cloud.jl")

function origin_trial(tables,root,pin,step)
    step >= 1 || error("Expected a positive step")
    verify_cloud_inputs(root,pin,step-1,step)
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    cfg.mesh.regular_centre && step <= latest.step || error("Need a published regular centre")
    st = archived_cloud_state(root,cfg,step-1)
    ref = archived_cloud_state(root,cfg,step)
    iszero(st.r[1]) && iszero(ref.r[1]) || error("Expected a regular origin")
    iszero(st.u[1]) && isfinite(ref.u[1]) && !iszero(ref.u[1]) ||
        error("Expected the onset of a nonzero velocity")
    L = Experiment.check_layout(st,cfg)
    nk = Titan.NewtonKrylov.NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    lines = H2Coupling(replay_tables(tables,cfg),st.nz)
    res = advance_step!(st,nk,cfg,bc,L;lines)
    res.ok && res.mode == :trbdf2 && st.step == step || error("Step failed")
    verify_cloud_inputs(root,pin,step-1,step)
    println((;step,res.dt_used,res.niters,gmres=nk.gmres_total,old_origin=ref.u[1],
             new_origin=st.u[1],first_face=st.u[2],central_K=st.T[1]))
    iszero(st.u[1]) && iszero(st.r[1]) || error("Origin moved")
    for field in fieldnames(typeof(st))
        a,b = getfield(st,field),getfield(ref,field)
        same = field === :u ? isequal(view(a,2:length(a)),view(b,2:length(b))) : isequal(a,b)
        same || error("Change beyond the origin in $field")
    end
    println("All other fields and velocities agree exactly")
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    length(ARGS)==4 || error("Expected TABLES RUN PIN STEP")
    origin_trial(ARGS[1:3]...,parse(Int,ARGS[4]))
end
