include("ion_line_transport.jl")
include(joinpath(dirname(Base.active_project()),"scripts/ion_motion.jl"))
import .IonMotion as Moving

function moving_attempt(out,key,base,state,lines,cfg,held;allowance=0.,reuse=true,solve=Moving.step)
    dt=key.dt
    observe(a)=Experiment.append_row(joinpath(out,"newton.csv"),(;key...,a...))
    function report(a)
        save_line_pass(out,key,a)
        t=a.result.t
        for (k,x) in enumerate(t.states)
            dose=Exchange.lw_exposure(base.cells[k].pt,dt)
            Experiment.append_row(joinpath(out,"lw.csv"),(;key...,a.pass,k,
                residual=t.raw[14,k],scale=t.scale[14,k],thermal=t.thermal[k],
                E0=state.E[3,k],E=x.E[3],T0=state.gas[k].T,x.T,dose))
        end
    end
    coupled=Lines.step(base,state,dt,lines,cfg,held;solve,observe,report,allowance,reuse)
    result=coupled.result
    held=coupled.power
    save_transport(out,key,result)
    for (k,x) in enumerate(result.m.motion)
        j=k+1
        rad=result.t.motion
        Experiment.append_row(joinpath(out,"faces.csv"),(;key...,k,r0=state.r[j],u0=state.u[j],
            r=result.state.r[j],u=result.state.u[j],x.lo,x.hi,x.heat,x.dv,accel=rad.accel[j]))
        for g in 1:Transport.NG
            Experiment.append_row(joinpath(out,"forces.csv"),(;key...,k,g,work=rad.work[g,j],
                chi=rad.χ[g,j],dipole=base.dipole[g]))
        end
    end
    result.state,held
end

function radhydro(series,root,tables,out,n,N,count,allowance;reuse=false,resume=nothing,save=nothing)
    continuum,field,duration,cfg,data,hydro,initial=transport_initial(series,root,tables,n)
    base=Moving.model(hydro,continuum)
    state=merge(field,initial)
    lines=Lines.H2Coupling(data,length(base.mass))
    held=zeros(length(base.mass))
    dt=duration/N
    start=0
    if isnothing(resume)
        save_initial(out,base,state)
    else
        resume.mass==base.mass && resume.dt==dt || error("Different mass grid or step")
        (;state,held,start)=resume
        mkdir(out)
    end
    0<=start<count || error("Empty or reversed interval")
    for i in start+1:count
        key=(;n,i,N,dt)
        state,held=moving_attempt(out,key,base,state,lines,cfg,held;allowance,reuse)
        isnothing(save) || save((;state,held,start=i,dt,mass=base.mass))
    end
end

# Rotate the order across starts so each policy runs first once.
function timings(series,root,tables,out)
    radhydro(series,root,tables,joinpath(out,"warmup"),254,1,1,0.;reuse=true)
    for (offset,n) in enumerate((254,260,292))
        for (order,tag) in enumerate(circshift(["strict","guard","reuse"],offset-1))
            folder=joinpath(out,"$tag-$n-1")
            GC.gc()
            t=@timed radhydro(series,root,tables,folder,n,1,1,tag=="guard" ? 1e-6 : 0.;reuse=tag=="reuse")
            Experiment.append_row(joinpath(out,"timings.csv"),(;n,order,tag,t.time,t.bytes,t.gctime,t.compile_time))
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    if length(ARGS)==5 && ARGS[5]=="time"
        timings(ARGS[1:4]...)
    elseif length(ARGS)==6 && ARGS[6]=="reuse"
        n=parse(Int,ARGS[5])
        for N in (1,2,4)
            radhydro(ARGS[1:3]...,joinpath(ARGS[4],"reuse-$n-$N"),n,N,N,0.;reuse=true)
        end
    elseif length(ARGS)==5
        n=parse(Int,ARGS[5])
        for N in (1,2,4), (tag,allowance) in (("strict",0.),("guard",1e-6))
            radhydro(ARGS[1:3]...,joinpath(ARGS[4],"$tag-$n-$N"),n,N,N,allowance)
        end
    elseif length(ARGS)==8 || (length(ARGS)==9 && ARGS[9]=="reuse")
        radhydro(ARGS[1:4]...,parse.(Int,ARGS[5:7])...,parse(Float64,ARGS[8]);reuse=length(ARGS)==9)
    else
        error("Expected SERIES BOUNDARY TABLES NEW_OUT STEP [reuse] or timing mode")
    end
end
