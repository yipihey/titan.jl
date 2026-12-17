# Replay one retry sequence after the exact clock comparison in isolation.
include("native_cloud_lw.jl")
include("../scripts/replay_tables.jl")
using Titan.Trbdf2: H2Coupling
using LinearAlgebra: BLAS

function observe_retry(lit,root,trial,out)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    s,cfg = Titan.load_checkpoint(joinpath(trial,"trial-499.h5"))
    expected,c = Titan.load_checkpoint(joinpath(trial,"trial-500.h5"))
    @assert s.step==499 && expected.step==500 && c==cfg==Titan.load_config(joinpath(root,"config.toml"))
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    layout = Experiment.check_layout(s,cfg)
    nk = NKWorkspace(layout.neqn,s.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    lines = H2Coupling(replay_tables(lit,root),s.nz)
    proposal = s.dt_next
    result = advance_step!(s,nk,cfg,bc,layout;lines)
    @assert result.ok && result.mode==:trbdf2 && isequal(s,expected)
    @assert first(history).dt==proposal && last(history).dt==s.dt
    @assert last(history).emax==result.err_est && all(r->r.step==s.step,history)
    for r in history
        Experiment.append_row(out,r)
    end
    println((proposal=proposal,accepted=s.dt,gmres=nk.gmres_total,matched=true))
end

install_error_trace()
Base.invokelatest(observe_retry,ARGS...)
