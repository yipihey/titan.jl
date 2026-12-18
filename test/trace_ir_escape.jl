# Trace the first premature surface difference through the outer faces.
include("ir_escape_sweep.jl")
include("../scripts/ir_characteristics.jl")
import .Characteristics as CT

function trace(path,out,merge)
    data,r,bath=escape_inputs(path)
    g=Rays.disk(r)
    parent=collect(1:length(g.volume))
    full,cut=CT.Field(g),CT.Field(g)
    nextfull,nextcut=CT.Field(g),CT.Field(g)
    scale=C_LIGHT./(4π.*r[2:end].^2)
    reached=zeros(Bool,101)
    distance=0.
    n=4
    open(out,merge ? "w" : "a") do io
        merge && println(io,"merge,from_step,substep,k,distance_cm,travel_cm,possible,full,cut,relative")
        for (a,b) in zip(data,data[2:end])
            h=C_LIGHT*(((b.time-a.time)+(b.lo-a.lo))/n)
            for j in 1:n
                chi,q=escape_source(a,b,(j-.5)/n,false,parent)
                CT.advance!(nextfull,full,g,chi,q,h,bath;projection=Val(:moment))
                (merge || a.step<360) && CT.reduce_history!(nextfull,8;reserve_fronts=true)
                full,nextfull=nextfull,full
                if a.step<360
                    continue
                end
                if a.step==360 && j==1
                    # Start both histories from the same archived strips.
                    # Only pieces and ends are read from the old field.
                    copyto!(resize!(cut.pieces,length(nextfull.pieces)),nextfull.pieces)
                    copyto!(cut.ends,nextfull.ends)
                end
                distance+=h
                q[1:90].=0.
                CT.advance!(nextcut,cut,g,chi,q,h,bath;projection=Val(:moment))
                merge && CT.reduce_history!(nextcut,8;reserve_fronts=true)
                cut,nextcut=nextcut,cut
                for k in 91:101
                    f,c=full.power_c[k+1],cut.power_c[k+1]
                    gap=r[k+1]-r[91]
                    if (f!=c && !reached[k]) || (b.step==1021 && j==n) || (!merge && j==2)
                        println(io,join((Int(merge),a.step,j,k,gap,distance,Int(distance>=gap),
                            scale[k]*f,scale[k]*c,(c-f)/f),','))
                        reached[k]=true
                    end
                end
                !merge && j==2 && return
            end
        end
    end
end

@assert !ispath(ARGS[2])
trace(ARGS...,true)
trace(ARGS...,false)
