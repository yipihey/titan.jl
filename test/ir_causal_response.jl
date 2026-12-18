# Check the same prepared input used in an implicit residual evaluation.
# Test both extinction and emission response, including shell pressure.
using ForwardDiff
include("ir_causal_restart.jl")

function measure(geo,old,s,bath,mode)
    prepared=CT.Exposure(geo.disk)
    time=@elapsed CT.prepare!(prepared,old,s.h)
    # Independent logarithmic variations in all extinctions and all
    # emissivities. Both directions are propagated in one sweep.
    x=ForwardDiff.Dual.(s.χ,s.χ,0.)
    q=ForwardDiff.Dual.(s.q,0.,s.q)
    result=CT.Trial(geo.disk,eltype(x))
    pressure=CT.Pressure(geo,eltype(x))
    evaluate()=CT.evaluate!(result,prepared,x,q,bath;pressure,projection=Val(:moment))
    evaluate()
    trial=@timed evaluate()
    fields=trial.value
    (;mode,pieces=length(old.pieces),exposed=length(prepared.input.pieces),prepare=time,
     seconds=trial.time,bytes=trial.bytes,fields...,pressure=pressure.terminal,
     mean_pressure=pressure.average)
end

function compare_trial(a,b,bath)
    check=Float64[]
    for component in (identity,x->ForwardDiff.partials(x)[1],x->ForwardDiff.partials(x)[2])
        worst=0.
        for k in (:power_c,:energy,:average,:pressure,:mean_pressure)
            x=getproperty(a,k)
            y=getproperty(b,k)
            if k==:power_c
                @assert reinterpret(UInt8,x)==reinterpret(UInt8,y)
            else
                for (p,q) in zip(x,y)
                    worst=max(worst,abs(ForwardDiff.value(component(p)-component(q)))/
                        (bath+abs(ForwardDiff.value(p))))
                end
            end
        end
        @assert worst<=eps(1.)
        push!(check,worst)
    end
    check
end

function check_trials(folder,out)
    @assert !ispath(out) && Threads.nthreads()==BLAS.get_num_threads()==1
    open(out,"w") do io
        println(io,"anchor,mode,pieces,exposed,prepare_s,trial_s,bytes,value,chi,q")
        for (anchor,last) in ((360,364),(576,1021))
            key=tag(4,false,anchor)
            root=joinpath(folder,key)
            a=unpack(joinpath(root,"past.h5"),"past",key,last)
            b=unpack(joinpath(root,"future.h5"),"future",key,last)
            g=Rays.geometry(a.r)
            w=RW.restore(g.disk,a.bath,a.slabs,duration(b.slabs))
            old,next=CT.Field(g.disk),CT.Field(g.disk)
            for s in a.slabs
                CT.advance!(next,old,g.disk,s.χ,s.q,s.h,a.bath;projection=Val(:moment))
                old,next=next,old
            end
            s=first(b.slabs)
            v=measure(g,old,s,a.bath,"original")
            t=measure(g,w.current,s,a.bath,"window")
            for f in (v,t)
                checks=compare_trial(v,f,a.bath)
                println(io,join((anchor,f.mode,f.pieces,f.exposed,f.prepare,f.seconds,f.bytes,checks...),','))
                flush(io)
            end
        end
    end
end

check_trials(ARGS...)
