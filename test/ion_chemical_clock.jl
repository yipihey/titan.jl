# Independent moving-cloud test. Keep the archived controller and solver
# intact, dispatch only the accepted-change metric on this experiment.
include("ion_origin.jl")

struct CloudClock{M,V}
    base::M
    mass::V
end

IonClock.mechanical_rate(m::CloudClock,s)=IonClock.mechanical_rate(m.base,s)
save_initial(out,m::CloudClock,state)=save_initial(out,m.base,state)

function chemical_fractions(s)
    z=NamedTuple{TR.SPECIES}(Tuple(s.z))
    # The conserved number per gram cancels in a ratio across a
    # Lagrangian step. HD can grow from zero, so count the fraction of
    # the D inventory moved, rather than dividing by the old trace.
    (;electrons=z.ne/s.rho,molecules=z.nH2/s.rho,hd=z.nHD/(s.rho*s.totals[2]))
end

function IonClock.changes(m::CloudClock,old,state,dt)
    largest=IonClock.changes(m.base,old,state,dt)
    for k in eachindex(old.gas)
        a,b=chemical_fractions(old.gas[k]),chemical_fractions(state.gas[k])
        for (kind,peak) in ((:electrons,abs(log(b.electrons/a.electrons))),
                            (:molecules,abs(log(b.molecules/a.molecules))),
                            (:hd,abs(b.hd-a.hd)))
            isfinite(peak) || error("Undefined $kind change at shell $k")
            peak>largest.peak && (largest=(;peak,zone=k,kind))
        end
    end
    largest
end

function chemistry_run(root,tables,out,limit,target,prior=nothing)
    a=origin_seed(root,tables)
    0<limit<1 && a.dt<target<Inf || throw(ArgumentError("Invalid limit or end time"))
    m=CloudClock(a.base,a.base.mass)
    allowance=a.cfg.solver.h2_coupling_tol
    contract=a.contract
    contract["limit"]=limit
    contract["allowance"]=allowance
    contract["driver"]["ion_chemical_clock"]=Experiment.digest(@__FILE__)
    attempt(stage,key,model,args...)=moving_attempt(stage,key,model.base,args...;allowance)
    run(dir,stop,point)=evolve_clock(m,a.balanced,a.cfg,a.data,contract,dir,stop,point;solve_trial=attempt)
    if prior===nothing
        # Use the native first step to measure the initial change rate.
        # A cold continuation then carries exactly the measured clock.
        ispath(out) && error("Output exists")
        first=out*".startup"
        run(first,a.dt,nothing)
        last=maximum(parse(Int,f[6:end]) for f in readdir(first) if startswith(f,"step-"))
        run(out,target,joinpath(first,"step-$last","checkpoint"))
        for file in readdir(first)
            mv(joinpath(first,file),joinpath(out,file))
        end
        rm(first)
    else
        point=IonCheckpoint.read_checkpoint(prior,contract)
        (point.clock.time,point.clock.time_lo)>=(a.dt,0.) || error("Incomplete initialization")
        run(out,target,prior)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS) in (5,6) || error("Expected ORIGINAL TABLES NEW_OUT LIMIT TARGET [PRIOR]")
    chemistry_run(ARGS[1:3]...,parse.(Float64,ARGS[4:5])...,ARGS[6:end]...)
end
