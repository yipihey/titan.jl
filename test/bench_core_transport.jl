# Compare the actual two incoming fields at each archived step. Do not
# extrapolate full-field costs to the compact Newton or derivative sweeps.
using LinearAlgebra, ForwardDiff
include("check_ir_mixed_history.jl")
include("../scripts/ir_flight.jl")
include("../scripts/ir_piece_storage.jl")

function same_field(a,b)
    for key in (:energy,:average,:power_c,:pieces,:ends)
        @assert reinterpret(UInt8,getproperty(a.out,key))==reinterpret(UInt8,getproperty(b.out,key))
    end
    for key in (:terminal,:average)
        @assert reinterpret(UInt8,getproperty(a.p,key))==reinterpret(UInt8,getproperty(b.p,key))
    end
end

function sweep(kind,geo,old,chi,q,h,bath,reuse)
    T=eltype(q)
    out=isnothing(reuse) ? CT.Field(geo.disk,T) : reuse
    p=CT.Pressure(geo,T)
    for pass in 1:3
        pressure=pass==1 ? nothing : p
        if kind===:base
            CT.advance!(out,old,geo.disk,chi,q,h,bath;pressure,projection=Val(:moment))
        else
            projection=kind===:flight ? IRFlight.Cache() : Val(:moment)
            IRPieceStorage.advance!(out,old,geo.disk,chi,q,h,bath;pressure,projection)
        end
    end
    (;out,p)
end

function pairs(io,n,i,geo,input,chi,q,h,bath,full,repeats)
    T=eltype(q)
    old=if full
        input
    else
        exposure=CT.Exposure(geo.disk)
        CT.prepare!(exposure,input,h)
        exposure.input
    end
    # Full sweeps must return independent buffers. Newton reuses its
    # workspace across calls. Prime each path before collecting data.
    kinds=full ? (:base,:reserve,:flight) : (:base,:flight)
    buffers=[full ? nothing : CT.Field(geo.disk,T) for k in kinds]
    ref=sweep(:base,geo,old,chi,q,h,bath,buffers[1])
    for k in eachindex(kinds)
        test=sweep(kinds[k],geo,old,chi,q,h,bath,buffers[k])
        same_field(test,ref)
    end
    for trial in 1:repeats, j in eachindex(kinds)
        k=mod1(j+trial-1,length(kinds))
        measure=@timed sweep(kinds[k],geo,old,chi,q,h,bath,buffers[k])
        @assert measure.compile_time==0
        result=measure.value
        same_field(result,ref)
        println(io,join((n,i,full,T!==Float64,trial,j,kinds[k],length(old.pieces),
            length(result.out.pieces),measure.time,measure.bytes,measure.gctime),','))
    end
    ref
end

function bench(parent,leg,start,last,out)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1 && !ispath(out)
    (;old,bath,r,geo)=replay_parent(parent,leg,start)
    open(out,"w") do io
        println(io,"step,stage,full,dual,repeat,position,mode,input,output,time,bytes,gc")
        for n in start+1:last
            data=h5open(read,joinpath(leg,"step-$n.h5"))
            @assert data["r"]==r
            for i in 1:2
                a=data[string(i)]
                χ,q,h=a["χ"],a["q"],a["h"]
                @assert old.energy==a["stored"] && a["bath"]==bath
                ref=pairs(io,n,i,geo,old,χ,q,h,bath,true,3)
                pairs(io,n,i,geo,old,χ,q,h,bath,false,4)
                pairs(io,n,i,geo,old,ForwardDiff.Dual.(χ,χ),ForwardDiff.Dual.(q,-q),h,bath,false,4)
                @assert ref.out.energy==a["ray"] && ref.out.average==a["average"]
                @assert ref.out.power_c==a["power_c"] && ref.p.average==a["pressure"]
                old=ref.out
                @assert project_increment!(old,a["shift"],bath)
                @assert old.energy==a["energy"]
                CT.reduce_history!(old,128)
                @assert length(old.pieces)==a["pieces"]
                flush(io)
            end
            @assert angular_digest(old)==bundle(leg,n)["angular_sha256"]
        end
    end
end
if abspath(PROGRAM_FILE)==(@__FILE__)
    bench(ARGS[1],ARGS[2],parse(Int,ARGS[3]),parse(Int,ARGS[4]),ARGS[5])
end
