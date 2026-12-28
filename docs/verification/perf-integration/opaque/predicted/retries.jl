# Diagnostic cross-version replay. Never write the source run.
include(abspath("scripts/graded_line_options.jl"))

function diagnose(lit,root,out)
    mkdir(out)
    tables = replay_tables(lit,root)
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    initial,base = load_checkpoint(joinpath(root,"ck/ck_000005324.h5"))
    @assert initial.step==5324
    for screen in (true,false)
        settings = Titan.Config.config_to_dict(base)
        settings["solver"]["h2_opaque_core"] = screen
        cfg = Titan.Config.config_from_dict(settings)
        st = copy(initial)
        L = Experiment.check_layout(st,cfg)
        nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
        lines = H2Coupling(tables,st.nz)
        stage_log,midpoint_log,error_log = NamedTuple[],NamedTuple[],NamedTuple[]
        r = advance_step!(st,nk,cfg,bc,L;lines,stage_log,midpoint_log,error_log)
        for (name,rows) in (("stages",stage_log),("midpoint",midpoint_log),("errors",error_log))
            for row in rows
                Experiment.append_row(joinpath(out,name*".csv"),(;screen,row...))
            end
        end
        result = (;screen,r.ok,r.mode,r.dt_used,lines.transfers,nk.gmres_total,
                  nonlinear=st.ctrl.n_reject_newton-initial.ctrl.n_reject_newton,
                  error=st.ctrl.n_reject_err-initial.ctrl.n_reject_err)
        Experiment.append_row(joinpath(out,"results.csv"),result)
        println(result)
        flush(stdout)
    end
end
diagnose(ARGS...)
