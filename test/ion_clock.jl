# Free-running moving cloud. Only the requested initial profile is imported.
include("ion_reversal.jl")
include(joinpath(dirname(Base.active_project()),"scripts/ion_clock.jl"))
using Titan.State: before_target

function clock_contract(source,boundary,start,limit;inputs=(start,))
    c=reversal_contract(source,boundary,1;inputs)
    delete!(c,"parts")
    c["start"]=start
    c["limit"]=limit
    project=dirname(Base.active_project())
    for f in ("scripts/ion_clock.jl","scripts/local_substeps.jl")
        c["solver"][f]=Experiment.digest(joinpath(project,f))
    end
    for f in ("ion_clock","ion_early","ion_exchange","ion_thermal","ion_adaptive","ion_retry_seed",
              "ion_tr_cloud","ion_trbdf2","finite_ion_pulse","finite_ion_stage","dissolution_constants",
              "compare_hydrogen_inventory","compare_molecular_inventory","early_cloud_states",
              "ion_affinities","ion_spectra","ion_volumes","molecular_fluxes","replay_molecular_ions")
        c["driver"][f]=Experiment.digest(joinpath(@__DIR__,f*".jl"))
    end
    for f in ("stream_checkpoint","experiment","cia_inputs","h2_inputs","ion_equilibrium",
              "milestones","references","verified_cloud")
        c["driver"]["scripts/$f.jl"]=Experiment.digest(joinpath(@__DIR__,"../scripts/$f.jl"))
    end
    c["source_contract"]=Experiment.digest(joinpath(RESTART,"contract.toml"))
    c
end

function physical_run(source,boundary,tables,out,start,limit,target,prior=nothing)
    contract=clock_contract(source,boundary,start,limit)
    model,state,cfg,data=clock_seed(source,boundary,tables,start)
    evolve_clock(model,state,cfg,data,contract,out,target,prior)
end

function clock_seed(source,boundary,tables,start)
    seed=mixed_trial_contract(TOML.parsefile(joinpath(RESTART,"contract.toml")),200)
    sample=native_trial(source,start,seed)
    continuum,field,cfg,data,hydro,initial=transport_seed(sample,boundary,tables)
    Moving.model(hydro,continuum),merge(field,initial),cfg,data
end

function evolve_clock(model,state,cfg,data,contract,out,target,prior=nothing;solve_trial=moving_attempt)
    limit=contract["limit"]
    held=zeros(length(model.mass))
    lines=Lines.H2Coupling(data,length(held))
    n=0
    clock=IonClock.initial
    if !isnothing(prior)
        point=IonCheckpoint.read_checkpoint(prior,contract)
        point.mass==model.mass || error("Changed mass grid")
        state,held,clock,n=point.state,point.held,point.clock,point.start
    end
    before_target(clock,target) || error("Target must advance time")
    mkdir(out)
    while before_target(clock,target)
        rate=IonClock.mechanical_rate(model,state)
        dt=IonClock.propose(clock,rate.peak,limit,target)
        attempt=0
        while true
            attempt+=1
            dt>0 || error("Exhausted representable steps")
            stage=joinpath(out,"attempt")
            n==0 ? save_initial(stage,model,state) : mkdir(stage)
            key=(;n,i=1,N=1,dt)
            trial=try
                solve_trial(stage,key,model,state,lines,cfg,held)
            catch e
                e isa Moving.NoDescent || rethrow()
                Experiment.append_row(joinpath(stage,"failure.csv"),(;key...,e.reason,
                    row=e.index[1],k=e.index[2],e.score))
                nothing
            end
            if trial!==nothing
                candidate,power=trial
                change=IonClock.changes(model,state,candidate,dt)
                new=IonClock.advance(clock,dt,target,change.peak)
                summary=(;n,attempt,dt,target,new.time,new.time_lo,estimate=rate.peak,
                         estimated_shell=rate.zone,change.peak,change.kind,change.zone,
                         accepted=change.peak<=limit)
                Experiment.append_row(joinpath(stage,"clock.csv"),summary)
                if summary.accepted
                    point=(;state=candidate,held=power,start=n+1,dt,mass=model.mass,clock=new)
                    checkpoint=joinpath(stage,"checkpoint")
                    IonCheckpoint.write_checkpoint(checkpoint,contract,point)
                    @assert isequal(point,IonCheckpoint.read_checkpoint(checkpoint,contract))
                    mv(stage,joinpath(out,"step-$(n+1)"))
                    state,held,clock=candidate,power,new
                    n+=1
                    println((;summary...,T=state.gas[1].T))
                    flush(stdout)
                    break
                end
            end
            mv(stage,joinpath(out,"rejected-$(n+1)-$attempt"))
            dt/=2
        end
    end
    @assert (clock.time,clock.time_lo)==(target,0.)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS) in (7,8) || error("Expected SOURCE BOUNDARY TABLES NEW_OUT START LIMIT SECONDS [PRIOR]")
    physical_run(ARGS[1:4]...,parse(Int,ARGS[5]),parse.(Float64,ARGS[6:7])...,ARGS[8:end]...)
end
