# Separate initial-value challenge. The added group energy is present
# at t=0 only. No source is maintained or interpolated during evolution.
include("ion_reuse.jl")

function challenge(source,boundary,tables,out,reuse_tangent,exposure)
    limit=0.2
    model,state,cfg,data=clock_seed(source,boundary,tables,260)
    rate=IonClock.mechanical_rate(model,state)
    duration=IonClock.propose(IonClock.initial,rate.peak,limit,280078.94998916204)
    @assert isfinite(exposure) && exposure>=0
    pt=model.cells[1].pt
    @assert pt.g_lw==3
    added=exposure/Exchange.lw_exposure(pt,duration)
    E=copy(state.E)
    E[pt.g_lw,:].+=added
    initial=merge(state,(;E))
    contract=clock_contract(source,boundary,260,limit)
    for file in ("ion_reuse","ion_reuse_lw")
        contract["driver"][file]=Experiment.digest(joinpath(@__DIR__,file*".jl"))
    end
    contract["flash"]=Dict("exposure"=>exposure,"added"=>added,"duration"=>duration)
    contract["reuse_tangent"]=reuse_tangent
    solve_trial(args...)=measured_trial(reuse_tangent,args...)
    evolve_clock(model,initial,cfg,data,contract,out,duration;solve_trial)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==6 || error("Expected SOURCE BOUNDARY TABLES NEW_OUT REUSE EXPOSURE")
    challenge(ARGS[1:4]...,parse(Bool,ARGS[5]),parse(Float64,ARGS[6]))
end
