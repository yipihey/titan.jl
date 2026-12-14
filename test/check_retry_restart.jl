# Independently restart the free trial immediately after the rejected
# midpoint. Do not read later trial states until each step has finished.
using Test
include("../scripts/cloud_stage_retry.jl")

function restart(lit,root,pin,trial,out,start,stop;native=false)
    verify_cloud_inputs(root,pin,start,stop)
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    expected = archived_cloud_state(root,cfg,stop)
    target = _clock(expected)
    path(k) = joinpath(trial,"trial-$k.h5")
    s,c = load_checkpoint(path(start+1))
    a = archived_cloud_state(root,cfg,start)
    @test s.step == start+1 && c == cfg && latest.step >= stop
    @test s.ctrl.n_reject_newton == a.ctrl.n_reject_newton+Int(!native)
    @test s.ctrl.n_reject_err == a.ctrl.n_reject_err+Int(native)
    @test _clock(a) < _clock(s) < target
    mkdir(out)
    attempt_file[] = joinpath(out,"attempts.csv")
    L = Experiment.check_layout(s,cfg)
    nk = NKWorkspace(L.neqn,s.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    lines = H2Coupling(replay_tables(lit,root),s.nz)
    while _clock(s) < target
        cap = refinement_cap(_clock(s),target,s.dt_next,cfg.solver.dt_min,true)
        res = advance_step!(s,nk,cfg,bc,L;lines,dt_cap=cap)
        res.ok && res.mode==:trbdf2 || error("Failed trial restart")
        ref,model = load_checkpoint(path(s.step))
        @test model == cfg && isequal(s,ref)
        Experiment.append_row(joinpath(out,"radiation.csv"),Experiment.radiation_budget(s,L,lines,res))
        println("Compared trial step ",s.step)
        flush(stdout)
    end
    @test _clock(s) == target
    # Compare remaining midpoint decisions and radiation rows, skipping
    # the header and the rejected and successful initial attempts.
    # A native free run publishes the accepted continuum ledger only.
    files = native ? (("radiation.csv",1),) : (("attempts.csv",2),("radiation.csv",1))
    for (name,skip) in files
        before = readlines(joinpath(trial,name))
        after = readlines(joinpath(out,name))
        @test before[1] == after[1] && before[2+skip:end] == after[2:end]
    end
    verify_cloud_inputs(root,pin,start,stop)
end

native = length(ARGS)==8 && last(ARGS)=="--native"
native || length(ARGS)==7 || error("Expected TABLES RUN PIN TRIAL OUT START STOP [--native]")
native || install_trial()
@testset "Fresh workspace after midpoint retry" begin
    Base.invokelatest(restart,ARGS[1:5]...,parse.(Int,ARGS[6:7])...;native)
end
