# Sample the stages saved by the original red impulse replay.
include("../../../../scripts/refine_cloud_step.jl")
include("../../../../scripts/verified_cloud.jl")
include("stage.jl")

function red_power(tables,root,pin,stages,out)
    verify_cloud_inputs(root,pin,36:41)
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    replay_tables(tables,cfg)
    L = Experiment.check_layout(latest,cfg)
    mkdir(out)
    for k in 37:41
        src,dst = joinpath(stages,string(k)),joinpath(out,"red-$k")
        before = archived_cloud_state(root,cfg,k-1)
        after = archived_cloud_state(root,cfg,k)
        stage,c = load_checkpoint(joinpath(src,"tr-stage-only.h5"))
        saved,d = load_checkpoint(joinpath(src,"bins-1.h5"))
        cfg==c==d && isequal(after,saved) &&
            Titan.State.clock_after(_clock(before)...,after.dt)==_clock(after) ||
            error("Red reference mismatch at step $k")
        mkdir(dst)
        cp(joinpath(src,"substeps.csv"),joinpath(dst,"substeps.csv"))
        inspect_power(dst,before,stage,after,cfg,bc,L,(dt_used=after.dt,),nothing)
    end
    verify_cloud_inputs(root,pin,36:41)
end

red_power(ARGS...)
