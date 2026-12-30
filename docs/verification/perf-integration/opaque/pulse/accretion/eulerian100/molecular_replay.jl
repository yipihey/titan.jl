# Invoke from the integration checkout with the grid trial solver as --project.
include(abspath("docs/verification/graded-transfer/options/cloud209/branch/front/streaming/pulse/replay.jl"))

const RUN108_INPUTS = Dict(
    555 => "52fc1963dc7ab7a87696b41081a20abc57ac3ef449ec47d841c7a138b26a2d02",
    590 => "ebd55a403e71d6b512eda26220fdfb9e11694c1412cf1ae760274556db73673d",
    673 => "58a9eb62e4dbdf3bb0df38ca9d4a0b89f87bfae1ab7a8b571790fafadde26f92")

function molecular_replay(lit, root, out, phase="depletion")
    @assert Threads.nthreads() == Experiment.BLAS.get_num_threads() == 1
    # End at the last whole second before the reference crossing checkpoint.
    first_step,last_step,warm,target,trials = if phase == "depletion"
        (555,590,136594464856000.,136594465184960.,
         (("native",1.),("four",4.),("sixteen",16.),("sixtyfour",64.)))
    elseif phase == "contraction"
        (590,673,136594465185000.,136594465318626.,
         (("native",1.),("tight",0.25),("sixtyfour",64.)))
    else
        error("Unknown replay phase: $phase")
    end
    for i in (first_step,last_step)
        file = joinpath(root,"ck",@sprintf("ck_%09d.h5",i))
        @assert Experiment.digest(file) == RUN108_INPUTS[i]
    end
    @assert Experiment.restore(root).cfg.solver.dterr_rtol == 0.0003125
    mkdir(out)
    # Compile separately. Restore the complete initial controller history each time.
    run_pulse(lit,root,joinpath(out,"warm"),"trial";first_step,last_step,target=warm)
    for (name, factor) in trials
        run_pulse(lit,root,joinpath(out,name),"trial";first_step,last_step,target,rtol_factor=factor)
    end
end

molecular_replay(ARGS...)
