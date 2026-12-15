# Replay the anchor with the original coupling and require exact agreement.
# Use only the last reference clock subsequently. All predictions are local
# to one stage and the solver chooses its own intermediate timesteps.
include("cloud_line_iteration.jl")
include("cloud_refinement.jl")
include("cloud_window_steps.jl")

function line_window(lit,root,pin,out,anchor,stop)
    1<=anchor<stop || error("Expected an anchor before the final step")
    verify_cloud_inputs(root,pin,anchor-1,stop)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    s = archived_cloud_state(root,cfg,anchor-1)
    goals = [_clock(archived_cloud_state(root,cfg,k)) for k in (anchor,stop)]
    steps_file[] = joinpath(mkdir(out),"iterations.csv")
    function begin_interval(i)
        accelerate[] = i>1
        i==1
    end
    advance_window(lit,root,out,s,cfg,bc,goals,begin_interval;allow_be=true)
    verify_cloud_inputs(root,pin,anchor-1,stop)
    println("Reached step $stop clock at trial step $(s.step)")
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==6 || error("Expected TABLES RUN PIN NEW_DIR ANCHOR STOP")
    install_line_trial(ARGS[2])
    run60_hook[] || error("Expected Run 60 stage solver")
    Base.invokelatest(line_window,ARGS[1:4]...,parse.(Int,ARGS[5:6])...)
end
