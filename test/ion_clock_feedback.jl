# Compare complete individual H2-coupled steps at identical starting states.
include("ion_clock_chord.jl")

function experimental(base,old,dt;seed=old,allowance=0.,polish=true,observer=identity)
    @assert allowance==0 && polish
    if seed!==old
        return Moving.step(base,old,dt;seed,allowance,polish,observer)
    end
    (;s,iter)=measured((;base,old,dt),true)
    (;m,t,u)=s
    gas=map(enumerate(t.states)) do (k,r)
        (;rho=m.rho[k],r.T,r.energy,r.pressure,z=Moving.TR.inventory(r.d,r.ions),old.gas[k].totals)
    end
    (;state=(;gas,m.r,u,E=hcat(getproperty.(t.states,:E)...),t.F,t.ir_lo),iter,t,m,s.force)
end

function coupled_step(solve,case,cfg,data)
    (;base,old,dt)=case
    lines=Lines.H2Coupling(data,length(old.gas))
    Lines.step(base,old,dt,lines,cfg,base.linepower;solve,reuse=true)
end

function differences(case,x,y)
    a=x.result.state
    b=y.result.state
    gas=zip(a.gas,b.gas)
    temp=maximum(abs(p.T-q.T) for (p,q) in gas)
    rho=maximum(abs(p.rho/q.rho-1) for (p,q) in gas)
    pressure=maximum(abs(p.pressure/q.pressure-1) for (p,q) in gas)
    species=maximum(maximum(abs.(p.z./p.rho.-q.z./q.rho))/p.totals[1] for (p,q) in gas)
    idx=only(findall(==(:nH2),Moving.TR.SPECIES))
    h2=maximum(abs(2*(p.z[idx]/p.rho-q.z[idx]/q.rho)/p.totals[1]) for (p,q) in gas)
    power=sum(abs,x.power.-y.power)/sum(abs,x.power)
    control=IonClock.changes(case.base,case.old,a,case.dt)
    held=IonClock.changes(case.base,case.old,b,case.dt)
    (;passes=x.pass,held_passes=y.pass,change=control.peak,held_change=held.peak,
       temp,rho,pressure,species,h2,power,velocity=maximum(abs.(a.u.-b.u)),
       group=maximum(abs.(a.E./b.E.-1)),score=y.result.t.score,force=y.result.force)
end

function feedback(source,boundary,tables,root,out,timings)
    (ispath(out)||ispath(timings)) && error("Choose fresh outputs")
    warm=true
    samples(source,boundary,tables,root) do folder,contract,model,j,cfg,data
        case=problem(folder,contract,model,j)
        point=IonCheckpoint.read_checkpoint(joinpath(folder,"step-$j","checkpoint"),contract)
        key=(;limit=contract["limit"],step=j)
        if warm
            coupled_step(Moving.step,case,cfg,data)
            coupled_step(experimental,case,cfg,data)
            warm=false
        end
        prior=nothing
        for order in (false,true)
            f,g=order ? (experimental,Moving.step) : (Moving.step,experimental)
            GC.gc()
            a=@timed coupled_step(f,case,cfg,data)
            b=@timed coupled_step(g,case,cfg,data)
            x,y=order ? (b,a) : (a,b)
            @assert x.value.result.state==point.state && x.value.power==point.held
            stats=differences(case,x.value,y.value)
            @assert max(stats.change,stats.held_change)<=key.limit
            isnothing(prior) ? Experiment.append_row(out,(;key...,stats...)) : (@assert stats==prior)
            prior=stats
            Experiment.append_row(timings,(;key...,held_first=order,seconds=x.time,
                held_seconds=y.time,bytes=x.bytes,held_bytes=y.bytes))
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && feedback(ARGS...)
