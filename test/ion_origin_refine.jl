# Split the two observed startup intervals, keeping all retries and
# checkpoints. Only the comparison times are taken from the coarse run.
include("ion_origin.jl")

function refine_origin(root,tables,out,parts,split,target,prior=nothing)
    parts>0 && 0<split<target<Inf || throw(ArgumentError("Invalid subdivision"))
    a=origin_seed(root,tables)
    allowance=a.cfg.solver.h2_coupling_tol
    contract=a.contract
    contract["driver"]["ion_origin_refine"]=Experiment.digest(@__FILE__)
    contract["allowance"]=allowance
    contract["refinement"]=Dict("parts"=>parts,"split"=>split,"target"=>target)
    attempt(args...)=moving_attempt(args...;allowance)
    stops=vcat(collect(range(0.,split,length=parts+1))[2:end],
               collect(range(split,target,length=parts+1))[2:end])
    @assert all(diff([0.;stops]).>0)
    previous=0.
    if prior!==nothing
        point=IonCheckpoint.read_checkpoint(prior,contract)
        previous=point.clock.time
        iszero(point.clock.time_lo) && previous in stops && previous<target ||
            error("Resume at a completed subdivision")
    end
    mkdir(out)
    for stop in stops
        stop>previous || continue
        # The clock checkpoint also carries the previous rate and the
        # converged line luminosity differences. No state interpolation.
        stage=joinpath(out,"interval")
        evolve_clock(a.base,a.balanced,a.cfg,a.data,contract,stage,stop,prior;solve_trial=attempt)
        last=maximum(parse(Int,s[6:end]) for s in readdir(stage) if startswith(s,"step-"))
        for file in readdir(stage)
            mv(joinpath(stage,file),joinpath(out,file))
        end
        rm(stage)
        prior=joinpath(out,"step-$last","checkpoint")
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS) in (6,7) || error("Expected ORIGINAL TABLES NEW_OUT PARTS SPLIT TARGET [PRIOR]")
    refine_origin(ARGS[1:3]...,parse(Int,ARGS[4]),parse.(Float64,ARGS[5:6])...,ARGS[7:end]...)
end
