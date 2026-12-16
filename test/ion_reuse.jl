# Reuse only the tangent for radiation corrections. All physical residuals,
# outer passes and timestep criteria follow the original moving clock.
include("ion_clock.jl")

function measured_trial(reuse_tangent,out,key,model,state,lines,cfg,held)
    pass=0
    function solve(base,old,dt;kwargs...)
        pass+=1
        record(a)=Experiment.append_row(joinpath(out,"linear.csv"),(;key...,pass,a...))
        Moving.step(base,old,dt;kwargs...,reuse_tangent,linear_observer=record)
    end
    timed=@timed moving_attempt(out,key,model,state,lines,cfg,held;solve)
    # Timings never enter the restart contract or numerical decisions.
    println((;key...,seconds=timed.time,bytes=timed.bytes,compilation=timed.compile_time))
    timed.value
end

function reuse_run(source,boundary,tables,out,limit,target,reuse_tangent,prior=nothing)
    contract=clock_contract(source,boundary,260,limit)
    contract["driver"]["ion_reuse"]=Experiment.digest(@__FILE__)
    contract["reuse_tangent"]=reuse_tangent
    model,state,cfg,data=clock_seed(source,boundary,tables,260)
    solve_trial(args...)=measured_trial(reuse_tangent,args...)
    evolve_clock(model,state,cfg,data,contract,out,target,prior;solve_trial)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS) in (7,8) || error("Expected SOURCE BOUNDARY TABLES NEW_OUT LIMIT SECONDS REUSE [PRIOR]")
    reuse_run(ARGS[1:4]...,parse.(Float64,ARGS[5:6])...,parse(Bool,ARGS[7]),ARGS[8:end]...)
end
