include("ir_causal_reference.jl")
include("../scripts/ir_stream_restart.jl")
include("../scripts/ir_window.jl")
import .RayWindow as RW

# Checkpoint contains only the preceding coefficient sequence. Choose the
# duration of each replay separately and round up to a binary64 length.
function duration(intervals)
    exact=sum(s->Rational{BigInt}(s.h),intervals)
    RW.upper(exact)
end

function trial(path,out,n,cut,first,last;prune=true)
    data,r,bath=escape_inputs(path)
    geo=Rays.geometry(r)
    events=inputs(data,n,cut)
    past=[LightSlab(u.h,u.medium...) for u in events if u.step<first]
    future=[LightSlab(u.h,u.medium...) for u in events if first<=u.step<last]
    replay(geo,bath,out,n,cut,first,last,past,future;prune)
end

function replay(geo,bath,out,n,cut,first,last,past,future;prune=true)
    h=duration(future)
    file=joinpath(out,"window-$n-$(Int(cut))-$first-$last")
    @assert !ispath(file*".csv") && !ispath(file*".bin")
    t=@timed RW.restore(geo.disk,bath,past,h;prune)
    window=t.value
    pressure=CT.Pressure(geo)
    open(file*".bin","w") do raw
        open(file*".csv","w") do io
            println(io,"index,pieces,h,seconds,allocated,rss")
            println(io,join((length(past),length(window.current.pieces),h,t.time,t.bytes,Sys.maxrss()),','))
            for (i,u) in enumerate(future)
                v=@timed RW.advance!(window,u;pressure)
                a=v.value
                for vector in (a.power_c,a.energy,a.average,pressure.terminal,pressure.average)
                    write(raw,vector)
                end
                println(io,join((length(past)+i,length(a.pieces),u.h,v.time,v.bytes,Sys.maxrss()),','))
            end
        end
    end
    @assert 0<=window.remaining<eps(h)
    println(file," ready")
    flush(stdout)
end

const cases=((1,false,360,1021),(4,false,360,364),(4,true,360,364),
             (4,false,576,1021),(4,true,576,1021))

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS) in (2,3) || error("Expected HISTORY OUT [--unpruned]")
    path,out=ARGS[1:2]
    prune=length(ARGS)==2
    prune || ARGS[3]=="--unpruned" || error("Unknown option")
    mkdir(out)
    for (n,cut,first,last) in cases
        trial(path,out,n,cut,first,last;prune)
    end
end
