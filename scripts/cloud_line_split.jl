# Replay a single Run 60 step as halves or quarters with ordinary coupling.
# Keep the same trace as cloud_line_iteration.jl for direct comparison.
include("cloud_line_iteration.jl")
include("cloud_refinement.jl")
include("cloud_window_steps.jl")

function split_step(lit,root,pin,out,k,parts=2)
    parts in (2,4) || error("Use half or quarter steps")
    verify_cloud_inputs(root,pin,k-1,k)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    s = archived_cloud_state(root,cfg,k-1)
    target = archived_cloud_state(root,cfg,k)
    clock = _clock(s)
    goals = typeof(clock)[]
    for _ in 1:parts
        clock = Titan.State.clock_after(clock...,target.dt/parts)
        push!(goals,clock)
    end
    last(goals)==_clock(target) || error("Subdivision missed the reference clock")
    steps_file[] = joinpath(mkdir(out),"iterations.csv")
    accelerate[] = false
    advance_window(lit,root,out,s,cfg,bc,goals,i->false)
    s.step==k-1+parts || error("The controller required additional substeps")
    verify_cloud_inputs(root,pin,k-1,k)
    println("Matched clock after $(s.step-k+1) steps")
end

length(ARGS) in (5,6) || error("Expected TABLES RUN PIN NEW_DIR STEP [PARTS]")
install_line_trial(ARGS[2])
run60_hook[] || error("Expected Run 60 stage solver")
Base.invokelatest(split_step,ARGS[1:4]...,parse.(Int,ARGS[5:end])...)
