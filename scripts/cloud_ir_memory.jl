# Standalone prescribed-material comparison. Never resume a managed run.
include("cloud_ir_characteristics.jl")

function replay(file,out,capacity,method)
    mkdir(out)
    data=h5open(read,file)
    r,bath=data["r_cm"],data["bath_erg_cm3"]
    geo=Rays.geometry(r)
    g=geo.disk
    old,current=CT.Field(g),CT.Field(g)
    pressure=CT.Pressure(geo)
    hs=data["cdt_cm"]
    opacity,source=data["chi_cm_inv"],data["emit_erg_cm4"]
    repeat=if data["format"]=="titan-prescribed-ir-v1"
        1
    elseif data["format"]=="titan-endpoint-ir-v1"
        2
    else
        error("Unexpected source record")
    end
    n=length(g.volume)
    count=length(hs)
    size(opacity)==size(source)==(n,count÷repeat) && count%repeat==0 || error("Wrong source size")
    capacity>=0 || error("Negative capacity")
    E,J,P,K,W=[zeros(n,count) for _ in 1:5]
    net=escaped=raw=0.
    for (i,h) in enumerate(hs)
        j=cld(i,repeat)
        χ,q=view(opacity,:,j),view(source,:,j)
        projection=method isa Int ? CT.Layer.(χ,method) : method
        timing=@timed CT.advance!(current,old,g,χ,q,h,bath;pressure,projection)
        E[:,i]=current.energy
        J[:,i]=current.average
        P[:,i]=view(current.power_c,2:n+1)
        K[:,i]=pressure.terminal
        W[:,i]=pressure.average
        check=residuals(g,old,current,h,χ,q)
        raw+=h*sum(g.volume.*q)
        net+=h*sum(g.volume.*(q.-χ.*current.average))
        escaped+=h*current.power_c[end]
        stored=sum(g.volume.*current.energy)
        before=length(current.pieces)
        reduction=@timed if capacity>0
            CT.reduce_history!(current,capacity)
        end
        pieces=length(current.pieces)
        Experiment.append_row(joinpath(out,"steps.csv"),(;i,before,pieces,
            raw,net,escaped,stored,gap=(stored+escaped-net)/raw,shell=check.peak,
            worst=check.worst,absolute=check.total/raw))
        Experiment.append_row(joinpath(out,"cost.csv"),(;i,sweep=timing.time,
            reduce=reduction.time,allocated=timing.bytes+reduction.bytes,
            field_bytes=Base.summarysize(current),rss=Sys.maxrss()))
        if i%100==0 || i==count
            println((;i,pieces,escaped,rss=Sys.maxrss()))
            flush(stdout)
        end
        old,current=current,old
    end
    h5open(joinpath(out,"result.h5"),"w") do f
        f["r_cm"]=r
        f["cdt_cm"]=hs
        f["capacity"]=capacity
        f["energy"]=E
        f["average"]=J
        f["power_c"]=P
        f["pressure"]=K
        f["pressure_average"]=W
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==4 || error("Expected SOURCES OUTPUT CAPACITY secant|moment|PARTS")
    p=ARGS[4]
    method=p in ("secant","moment") ? Val(Symbol(p)) : parse(Int,p)
    replay(ARGS[1:2]...,parse(Int,ARGS[3]),method)
end
