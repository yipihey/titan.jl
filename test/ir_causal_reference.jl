# Retain every ray boundary on the same Run 100 history as the compression test.
include("ir_escape_sweep.jl")
include("../scripts/ir_characteristics.jl")
import .Characteristics as CT

function inputs(data,n,cut)
    parent=collect(eachindex(data[1].q))
    [(;step=a.step,j,h=C_LIGHT*(((b.time-a.time)+(b.lo-a.lo))/n),
        medium=escape_source(a,b,(j-.5)/n,cut,parent))
     for (a,b) in zip(data,data[2:end]) for j in 1:n]
end

function control(data,r,bath,n,cut,out)
    geo=Rays.geometry(r)
    g=geo.disk
    old,current=CT.Field(g),CT.Field(g)
    pressure=CT.Pressure(geo)
    prefix=joinpath(out,"full-$n-$(Int(cut))")
    open(prefix*".bin","w") do raw
        open(prefix*".csv","w") do io
            println(io,"step,j,h,pieces,flux,seconds,allocated,rss")
            for (;step,j,h,medium) in inputs(data,n,cut)
                chi,q=medium
                t=@timed CT.advance!(current,old,g,chi,q,h,bath;pressure,projection=Val(:moment))
                for v in (current.power_c,current.energy,current.average,pressure.terminal,pressure.average)
                    write(raw,v)
                end
                surface=C_LIGHT*current.power_c[end]/(4*sum(g.area))
                println(io,join((step,j,h,length(current.pieces),surface,t.time,t.bytes,Sys.maxrss()),','))
                flush(io)
                old,current=current,old
            end
        end
    end
end

function controls(path,out)
    data,r,bath=escape_inputs(path)
    mkdir(out)
    for n in (1,4), cut in (false,true)
        control(data,r,bath,n,cut,out)
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && controls(ARGS...)
