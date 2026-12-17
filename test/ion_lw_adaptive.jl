# Re-propose every timestep from the branch's own state and stored rate.
include("ion_lw_sweep.jl")

function adaptive(root,tables,parent,out,first,last,prior=nothing)
    a=origin_seed(root,tables)
    c=a.contract
    c["driver"]["ion_chemical_clock"]=Experiment.digest(joinpath(@__DIR__,"ion_chemical_clock.jl"))
    c["limit"]=.01
    allowance=a.cfg.solver.h2_coupling_tol
    c["allowance"]=allowance
    point=IonCheckpoint.read_checkpoint(parent,c)
    @assert point.start==first-1 && point.mass==a.base.mass && point.clock.time<last
    hash=Experiment.digest(joinpath(parent,"state.toml"))
    c["branch"]=Dict("step"=>point.start,"sha256"=>hash)
    for file in ("ion_lw_sweep","ion_lw_adaptive")
        c["driver"][file]=Experiment.digest(joinpath(@__DIR__,file*".jl"))
    end
    # Write a separate branch header. The state, timestep history and
    # line powers must serialize identically under the new contract.
    if isnothing(prior)
        prior=out*".parent"
        IonCheckpoint.write_checkpoint(prior,c,point)
        @assert hash==Experiment.digest(joinpath(prior,"state.toml"))
    end
    function attempt(folder,key,model,args...)
        pass=0
        function solve(base,old,step;kwargs...)
            pass+=1
            predict(base,old,step,joinpath(folder,"sweep.csv"),pass;kwargs...)
        end
        moving_attempt(folder,key,model.base,args...;allowance,solve)
    end
    m=CloudClock(a.base,a.base.mass)
    evolve_clock(m,a.balanced,a.cfg,a.data,c,out,last,prior;solve_trial=attempt)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS) in (6,7) || error("Expected ORIGINAL TABLES PARENT NEW_OUT FIRST STOP [PRIOR]")
    adaptive(ARGS[1:4]...,parse(Int,ARGS[5]),parse(Float64,ARGS[6]),ARGS[7:end]...)
end
