# End the original Run 76 trajectory at the collocation probe's clock.
# No solver overrides. A single Float64 duration cannot bridge the gap.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")

function reference_window(lit,root,manifest,out)
    verify_cloud_inputs(root,manifest,133,142)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    initial=archived_cloud_state(root,cfg,133)
    goal=Titan.Trbdf2.step_clock(initial.time,initial.time_lo,initial.dt_next,Inf)
    s=archived_cloud_state(root,cfg,142)
    advance_window(lit,root,mkdir(out),s,cfg,bc,[goal],i->false;balanced=true)
    @assert _clock(s)==goal
    verify_cloud_inputs(root,manifest,133,142)
end

reference_window(ARGS...)
