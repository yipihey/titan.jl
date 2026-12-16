# Opt-in moving cloud experiment. Same equations and controller as the
# strict trial. Only the existing local LW acceptance test may differ.
include("ion_origin.jl")

function guarded_origin(root,tables,out,target,prior=nothing)
    a=origin_seed(root,tables)
    allowance=a.cfg.solver.h2_coupling_tol
    contract=copy(a.contract)
    contract["driver"]["ion_origin_guarded"]=Experiment.digest(@__FILE__)
    contract["allowance"]=allowance
    attempt(args...)=moving_attempt(args...;allowance)
    evolve_clock(a.base,a.balanced,a.cfg,a.data,contract,out,target,prior;solve_trial=attempt)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS) in (4,5) || error("Expected ORIGINAL TABLES NEW_OUT SECONDS [PRIOR]")
    guarded_origin(ARGS[1:3]...,parse(Float64,ARGS[4]),ARGS[5:end]...)
end
