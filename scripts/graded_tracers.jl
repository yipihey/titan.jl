# Reproduce a free step with a second workspace before halving its duration.
include("refine_cloud_step.jl")

function tracer_replay(lit,root,out)
    tables = replay_tables(lit,root)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    st,c = load_checkpoint(joinpath(root,"ck/ck_000000768.h5"))
    c==cfg && st.step==768 && cfg.hydro.compensated_density || error("Wrong initial state")
    L = Experiment.check_layout(st,cfg)
    nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    lines = H2Coupling(tables,st.nz)
    check_h2_mode(st,cfg,lines)
    stage = copy(st)
    r = advance_step!(st,nk,cfg,bc,L;lines,st_g_out=stage)
    r.ok && st.step==769 || error("Free step failed")
    mkdir(out)
    trial_reference = joinpath(out,"trial.h5")
    save_checkpoint(trial_reference,st,cfg)
    refine_cloud_step(tables,root,joinpath(out,"769"),769,[1,2];trial_reference)
end

abspath(PROGRAM_FILE)==(@__FILE__) && tracer_replay(ARGS...)
