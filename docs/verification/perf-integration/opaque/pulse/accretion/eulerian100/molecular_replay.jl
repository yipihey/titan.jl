# Invoke from the integration checkout with the grid trial solver as --project.
include(abspath("docs/verification/graded-transfer/options/cloud209/branch/front/streaming/pulse/replay.jl"))

function molecular_replay(lit, root, out)
    @assert Threads.nthreads() == Experiment.BLAS.get_num_threads() == 1
    @assert Experiment.digest(joinpath(root,"ck","ck_000000555.h5")) ==
        "52fc1963dc7ab7a87696b41081a20abc57ac3ef449ec47d841c7a138b26a2d02"
    @assert Experiment.digest(joinpath(root,"ck","ck_000000590.h5")) ==
        "ebd55a403e71d6b512eda26220fdfb9e11694c1412cf1ae760274556db73673d"
    @assert Experiment.restore(root).cfg.solver.dterr_rtol == 0.0003125
    mkdir(out)
    # Last whole second before archived step 590. Always start from step 555.
    # Warm compilation separately. Never continue any trial into the next.
    for (name, factor, target) in (("warm",1.,136594464856000.),
                                   ("native",1.,136594465184960.),
                                   ("four",4.,136594465184960.),
                                   ("sixteen",16.,136594465184960.),
                                   ("sixtyfour",64.,136594465184960.))
        run_pulse(lit,root,joinpath(out,name),"trial";first_step=555,
                  last_step=590,target,rtol_factor=factor)
    end
end

molecular_replay(ARGS...)
