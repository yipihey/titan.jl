# Compare the first attempted advance after the same scheduled output.
include(abspath("scripts/graded_line_interval.jl"))
function first_check(lit,root,out,limit=nothing)
    path = joinpath(root,"ck","ck_000004463.h5")
    @assert Experiment.digest(path)=="ca29db8555dd7608b0c96695de38d48ee50abe3c03d8e29e0d917b6167455c56"
    st,cfg = load_checkpoint(path)
    input = Experiment.restore(root)
    @assert cfg==input.cfg && st.step==4463
    if limit!==nothing
        settings = Titan.Config.config_to_dict(cfg)
        settings["solver"]["gmres_max_iter"] = parse(Int,limit)
        cfg = Titan.Config.config_from_dict(settings)
    end
    tables = replay_tables(lit,cfg)
    L = Experiment.check_layout(st,cfg)
    nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    lines = H2Coupling(tables,st.nz)
    initial = copy(st)
    stage = copy(st)
    error_log,midpoint_log = NamedTuple[],NamedTuple[]
    stage_log = NamedTuple[]
    extra = isnothing(limit) ? (;) : (;stage_log)
    r = advance_step!(st,nk,cfg,input.bc,L;lines,st_g_out=stage,target=136594524080000.,error_log,midpoint_log,extra...)
    for row in error_log; Experiment.append_row(out*"-error.csv",row); end
    for row in stage_log
        Experiment.append_row(out*"-stages.csv",row)
    end
    Experiment.append_row(out*".csv",(;initial.dt_next,r.ok,r.mode,r.dt_used,r.err_est,
        reject_newton=st.ctrl.n_reject_newton-initial.ctrl.n_reject_newton,
        reject_error=st.ctrl.n_reject_err-initial.ctrl.n_reject_err,r.niters,
        gmres=nk.gmres_total,lines.transfers,rad=length(midpoint_log),errors=length(error_log)))
end
first_check(ARGS...)
