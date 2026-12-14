# Replay a single Run 60 step as two half intervals with ordinary coupling.
# Keep the same trace as cloud_line_iteration.jl for direct comparison.
include("cloud_line_iteration.jl")
include("cloud_refinement.jl")
include("cloud_window_steps.jl")

function split_step(lit,root,pin,out,k)
    verify_cloud_inputs(root,pin,k-1,k)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    s = archived_cloud_state(root,cfg,k-1)
    target = archived_cloud_state(root,cfg,k)
    half = target.dt/2
    mid = Titan.State.clock_after(_clock(s)...,half)
    Titan.State.clock_after(mid...,half)==_clock(target) || error("Not a binary split")
    steps_file[] = joinpath(mkdir(out),"iterations.csv")
    accelerate[] = false
    advance_window(lit,root,out,s,cfg,bc,[mid,_clock(target)],i->false)
    verify_cloud_inputs(root,pin,k-1,k)
    println("Matched clock after $(s.step-k+1) steps")
end

length(ARGS)==5 || error("Expected TABLES RUN PIN NEW_DIR STEP")
install_line_trial(ARGS[2])
run60_hook[] || error("Expected Run 60 stage solver")
Base.invokelatest(split_step,ARGS[1:4]...,parse(Int,ARGS[5]))
