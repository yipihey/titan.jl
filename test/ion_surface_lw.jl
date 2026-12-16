# Strict controls for the first accepted steps in the surface IR study.
include("ion_origin_lw.jl")

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==4 || error("Expected ORIGINAL TABLES NEW_OUT SPLIT")
    a=origin_seed(ARGS[1],ARGS[2])
    mkdir(ARGS[3])
    split=parse(Float64,ARGS[4])
    for parts in (2,4,8)
        test_interval(a,joinpath(ARGS[3],"strict-$parts"),split/parts,0.)
    end
    for (name,allowance) in (("strict",0.),("guarded",a.cfg.solver.h2_coupling_tol))
        test_interval(a,joinpath(ARGS[3],name),a.dt,allowance;exposure=0.1)
    end
end
