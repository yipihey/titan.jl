# Run from the verification tree with --project set to the solver under test.
# The old state is a read-only input to an isolated numerical experiment.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")

function replay_power(tables,archive,out,which)
    if which == "74"
        run = joinpath(archive,"z71-collapse")
        pin = joinpath(archive,"seed.sha256")
        first,last = 164,200
    elseif which == "75"
        run = joinpath(archive,"repeat","control")
        pin = joinpath(archive,"repeat","tight-matched.sha256")
        first,last = 279,285
    else
        error("Expected 74 or 75")
    end
    verify_cloud_inputs(run,pin,first,last)
    _,original,bc = Experiment.restore(run;exact_runtime=true)
    d = Titan.Config.config_to_dict(original)
    d["radiation"]["matched_ir"] = true
    cfg = Titan.Config.config_from_dict(d)
    @assert cfg.radiation.matched_ir && original.radiation.transient_ir
    s = archived_cloud_state(run,original,first)
    goal = _clock(archived_cloud_state(run,original,last))
    mkdir(out)
    advance_window(tables,run,out,s,cfg,bc,[goal],i->false;allow_be=true,balanced=true)
    verify_cloud_inputs(run,pin,first,last)
end

replay_power(ARGS...)
