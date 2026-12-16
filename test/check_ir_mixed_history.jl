# Replay the complete angular state from the original checkpoint and
# the ordered mixed interval files. Test each checkpoint independently
# of the new driver's reader and of its checkpointed shift history.
using HDF5, SHA
import Titan.TimeRays as Rays
include("../scripts/ir_characteristics.jl")
const CT=Characteristics
include("../scripts/ir_mixed_increment.jl")
include("../scripts/ir_stream_restart.jl")

function bundle(folder,n)
    path=joinpath(folder,"checkpoint-$n")
    file=joinpath(path,"stream.h5")
    @assert bytes2hex(open(sha256,file))==chomp(read(joinpath(path,"sha256"),String))
    packet=h5open(read,file)
    @assert packet["step"]==n
    packet
end

function replay_parent(parent,folder,start)
    packet=bundle(parent,start)
    # A later restart may already contain mixed angular increments.
    mixed=haskey(packet,"shift")
    @assert !mixed || size(packet["shift"])==size(packet["χ"])
    bath=packet["bath"]
    r=h5read(joinpath(folder,"step-$(start+1).h5"),"r")
    geo=Rays.geometry(r)
    old,next=CT.Field(geo.disk),CT.Field(geo.disk)
    history=NamedTuple[]
    for i in eachindex(packet["h"])
        shift=mixed ? packet["shift"][:,i] : zeros(length(r)-1)
        a=(;h=packet["h"][i],χ=packet["χ"][:,i],q=packet["q"][:,i],shift)
        CT.advance!(next,old,geo.disk,a.χ,a.q,a.h,bath;projection=Val(:moment))
        mixed && @assert project_increment!(next,a.shift,bath)
        CT.reduce_history!(next,128)
        old,next=next,old
        push!(history,a)
    end
    @assert angular_digest(old)==packet["angular_sha256"]
    (;old,next,bath,r,geo,history)
end

function check(parent,folder,start,last,out)
    (;old,next,bath,r,geo,history)=replay_parent(parent,folder,start)
    lines=["step,slabs,pieces,angular"]
    for n in start+1:last
        data=h5open(read,joinpath(folder,"step-$n.h5"))
        @assert data["r"]==r
        for i in ("1","2")
            a=data[i]
            @assert old.energy==a["stored"] && a["bath"]==bath
            p=CT.Pressure(geo)
            CT.advance!(next,old,geo.disk,a["χ"],a["q"],a["h"],bath;pressure=p,projection=Val(:moment))
            @assert next.energy==a["ray"] && next.average==a["average"]
            @assert next.power_c==a["power_c"] && p.average==a["pressure"]
            @assert project_increment!(next,a["shift"],bath)
            @assert next.energy==a["energy"]
            CT.reduce_history!(next,128)
            @assert length(next.pieces)==a["pieces"]
            @assert all(x->bath+x.mean>=abs(x.half),next.pieces)
            old,next=next,old
            a["h"]>2*r[end] && empty!(history)
            push!(history,(;h=a["h"],χ=a["χ"],q=a["q"],shift=a["shift"]))
        end
        packet=bundle(folder,n)
        @assert packet["bath"]==bath && length(history)==length(packet["h"])
        for (j,x) in enumerate(history)
            @assert packet["h"][j]==x.h
            for key in (:χ,:q,:shift)
                @assert packet[string(key)][:,j]==getproperty(x,key)
            end
        end
        digest=angular_digest(old)
        @assert digest==packet["angular_sha256"]
        push!(lines,join((n,length(history),length(old.pieces),digest),','))
    end
    ispath(out) && error("Output exists")
    write(out,join(lines,'\n')*"\n")
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==5 || error("Expected ORIGINAL TRIAL PARENT LAST NEW_CSV")
    check(ARGS[1],ARGS[2],parse(Int,ARGS[3]),parse(Int,ARGS[4]),ARGS[5])
end
