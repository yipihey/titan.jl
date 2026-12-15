# Compare accepted ray histories and time both directions of a stage
# replay. Never write a solver checkpoint from these prescribed states.
using Titan, HDF5, ForwardDiff, LinearAlgebra
import Titan.TimeRays as Rays
include("../scripts/experiment.jl")
include("../scripts/ir_characteristics.jl")
include("../scripts/ir_stream_restart.jl")
include("../scripts/ir_thin_polynomials.jl")
const Original=Characteristics
const Short=ShortRays.Characteristics

function check_threshold()
    for name in (:RAMP,:SECOND,:NEAR,:FAR)
        c=getproperty(Original,name)
        @assert c==getproperty(Short,name)
        limit=0x1p-16
        for t in (0.,eps(),prevfloat(limit),limit,nextfloat(limit),0.25,0.5)
            x=ForwardDiff.Dual(-t,1.)
            y=Short.flight_polynomial(x,c)
            @assert isequal(y,evalpoly(x,c))
            high=evalpoly(BigFloat(-t),c)
            deriv=evalpoly(BigFloat(-t),ntuple(i->i*BigFloat(c[i+1]),15))
            # Horner rounding at positive depths and the derivative
            # recurrence are bounded by two operations per coefficient.
            @assert abs(ForwardDiff.value(y)-high)<=32eps()*abs(high)
            @assert abs(ForwardDiff.partials(y)[1]-deriv)<=32eps()*abs(deriv)
        end
    end
end

function setup(C,geo,old,a,T)
    exposure=C.Exposure(geo.disk)
    C.prepare!(exposure,old,a["h"])
    seed(x)=T===Float64 ? x : ForwardDiff.Dual(x,x)
    (;input=exposure.input,field=C.Field(geo.disk,T),pressure=C.Pressure(geo,T),
      χ=seed.(a["χ"]),q=seed.(a["q"]),h=a["h"],bath=a["bath"])
end
function sweep!(f,C)
    C.advance!(f.field,f.input,f.field.grid,f.χ,f.q,f.h,f.bath;
               pressure=f.pressure,projection=Val(:moment))
end
function same(a,b)
    for k in (:energy,:average,:power_c,:ends,:pieces)
        @assert reinterpret(UInt8,getproperty(a,k))==reinterpret(UInt8,getproperty(b,k))
    end
end
function timed!(run,step,part,geo,old,trial,stage,T)
    a=setup(Original,geo,old,stage,T)
    b=setup(Short,geo,trial,stage,T)
    sweep!(a,Original)
    sweep!(b,Short)
    same(a.field,b.field)
    for key in (:terminal,:average)
        @assert isequal(getproperty(a.pressure,key),getproperty(b.pressure,key))
    end
    # Alternate order for equal warm-cache opportunities within each pair.
    for i in 1:8
        if isodd(i)
            direct=@elapsed sweep!(a,Original)
            short=@elapsed sweep!(b,Short)
        else
            short=@elapsed sweep!(b,Short)
            direct=@elapsed sweep!(a,Original)
        end
        Experiment.append_row(joinpath(run,"timings.csv"),
            (;step,part,dual=T!==Float64,repeat=i,direct,short))
    end
end

function replay(series,out,stop,sample)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    @assert all(k->1<=k<=stop,sample)
    check_threshold()
    mkdir(out)
    readstep(k)=h5open(read,joinpath(series,"step-$k.h5"))
    r=readstep(1)["r"]
    geo=Rays.geometry(r)
    g=geo.disk
    old,next=Original.Field(g),Original.Field(g)
    trial,new=Short.Field(g),Short.Field(g)
    p,q=Original.Pressure(geo),Short.Pressure(geo)
    for k in 1:stop
        data=readstep(k)
        @assert data["r"]==r
        for part in ("1","2")
            a=data[part]
            @assert a["stored"]==old.energy
            if k in sample
                timed!(out,k,part,geo,old,trial,a,Float64)
                timed!(out,k,part,geo,old,trial,a,typeof(ForwardDiff.Dual(1.,1.)))
            end
            for (C,x,y,pressure) in ((Original,next,old,p),(Short,new,trial,q))
                C.advance!(x,y,g,a["χ"],a["q"],a["h"],a["bath"];pressure,projection=Val(:moment))
                @assert isequal(pressure.average,a["pressure"])
                for name in (:energy,:average,:power_c)
                    @assert isequal(getproperty(x,name),a[string(name)])
                end
                C.reduce_history!(x,128)
                @assert length(x.pieces)==a["pieces"]
            end
            same(next,new)
            @assert isequal(p.terminal,q.terminal)
            old,next=next,old
            trial,new=new,trial
        end
        Experiment.append_row(joinpath(out,"history.csv"),(;step=k,angular=angular_digest(trial)))
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && replay(ARGS[1],ARGS[2],parse(Int,ARGS[3]),parse.(Int,ARGS[4:end]))
