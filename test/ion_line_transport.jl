include("ion_transport.jl")
include(joinpath(dirname(Base.active_project()),"scripts/ion_line_transport.jl"))
import .IonLineTransport as Lines

function save_line_pass(out,key,a)
    (;pass,result,stats,check,ws)=a
    row=(;key...,pass,result.iter,stats.niters,stats.max_dp,stats.rays,stats.bins,
         check.relative,check.thermal,check.closure,check.L,central=result.state.gas[1].T,
         continuum=sum(result.t.power[:,end]))
    println(row)
    flush(stdout)
    Experiment.append_row(joinpath(out,"iterations.csv"),row)
    for (k,s) in enumerate(result.state.gas)
        extra=hasproperty(result,:m) ? (volume=result.m.volume[k],) : (;)
        Experiment.append_row(joinpath(out,"power.csv"),(;key...,pass,k,s.pressure,extra...,
            held=a.held[k],emission=ws.Λ_net[k],absorption=ws.Λ_cont[k],
            collisional=ws.Λ_coll[k],inner=ws.luminosity[k],outer=ws.luminosity[k+1]))
    end
end

function line_transport(series,root,tables,out,n,N,allowance;inspect=nothing)
    m,state,duration,cfg,data=transport_initial(series,root,tables,n)
    lines=Lines.H2Coupling(data,length(m.mass))
    save_initial(out,m,state)
    dt=duration/N
    held=zeros(length(m.mass))
    for i in 1:N
        key=(;n,i,N,dt)
        observe(a)=Experiment.append_row(joinpath(out,"newton.csv"),(;key...,a...))
        report(a)=save_line_pass(out,key,a)
        coupled=Lines.step(m,state,dt,lines,cfg,held;allowance,report,observe)
        save_transport(out,key,coupled.result)
        isnothing(inspect) || inspect(key,lines,coupled)
        state=coupled.result.state
        held=coupled.power
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    line_transport(ARGS[1:4]...,parse(Int,ARGS[5]),parse(Int,ARGS[6]),parse(Float64,ARGS[7]))
end
