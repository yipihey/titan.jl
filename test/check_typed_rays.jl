# Independent read-back of a streaming cloud. No solver hooks.
using HDF5, SHA, LinearAlgebra
import Titan.Characteristics as CT
import Titan.TimeRays as Rays

function angular_sha(f)
    ctx=SHA2_256_CTX()
    for x in (f.ends,f.pieces,f.energy)
        SHA.update!(ctx,reinterpret(UInt8,x))
    end
    bytes2hex(SHA.digest!(ctx))
end

function read_packet(root,k)
    folder=joinpath(root,"checkpoint-$k")
    path=joinpath(folder,"stream.h5")
    @assert bytes2hex(open(sha256,path))==chomp(read(joinpath(folder,"sha256"),String))
    data=h5open(read,path)
    @assert data["step"]==k && !haskey(data,"shift")
    data
end

# Both trials use the identical, compacted incident profile. Only the
# complete sweep retains the terminal strips needed for the next stage.
function compare!(prepared,trial,work,p,t,old,a)
    g=old.grid
    χ,q,h,bath=a["χ"],a["q"],a["h"],a["bath"]
    CT.prepare!(prepared,old,h)
    CT.advance!(work,prepared.input,g,χ,q,h,bath;pressure=p)
    values=CT.evaluate!(trial,prepared,χ,q,bath;pressure=t)
    for name in keys(values)
        @assert isequal(getproperty(work,name),values[name])
    end
    @assert isequal(p.terminal,t.terminal) && isequal(p.average,t.average)
    @assert isempty(trial.scratch.pieces) && isempty(trial.scratch.ends)
    (;compact=length(prepared.input.pieces),retained=length(work.pieces),
      terminal_bytes=sizeof(work.pieces)+sizeof(work.ends))
end

function run(parent,leg,prior,laststep,output)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    @assert prior<laststep && !ispath(output)
    data=read_packet(parent,prior)
    bath=data["bath"]
    r=h5read(joinpath(leg,"step-$(prior+1).h5"),"r")
    geo=Rays.geometry(r)
    g=geo.disk
    old,next,work=CT.Field(g),CT.Field(g),CT.Field(g)
    trial=CT.Trial(g)
    prepared=CT.Exposure(g)
    p,t=CT.Pressure(geo),CT.Pressure(geo)
    slabs=NamedTuple[]
    for i in eachindex(data["h"])
        s=(;h=data["h"][i],χ=data["χ"][:,i],q=data["q"][:,i])
        CT.advance!(next,old,g,s.χ,s.q,s.h,bath)
        CT.reduce_history!(next,128)
        old,next=next,old
        push!(slabs,s)
    end
    @assert angular_sha(old)==data["angular_sha256"]
    result=["step,stage,slabs,pieces,angular,compact,retained,terminal_bytes"]
    for k in prior+1:laststep
        step=h5open(read,joinpath(leg,"step-$k.h5"))
        @assert step["r"]==r
        for i in 1:2
            a=step[string(i)]
            @assert a["stored"]==old.energy && a["bath"]==bath
            size=compare!(prepared,trial,work,p,t,old,a)
            CT.advance!(next,old,g,a["χ"],a["q"],a["h"],bath;pressure=p)
            @assert isequal(next.energy,a["energy"]) && isequal(next.average,a["average"])
            @assert isequal(next.power_c,a["power_c"]) && isequal(p.average,a["pressure"])
            CT.reduce_history!(next,128)
            @assert length(next.pieces)==a["pieces"]
            @assert all(x->bath+x.mean>=abs(x.half),next.pieces)
            old,next=next,old
            a["h"]>2*r[end] && empty!(slabs)
            push!(slabs,(;h=a["h"],χ=a["χ"],q=a["q"]))
            push!(result,join((k,i,length(slabs),length(old.pieces),angular_sha(old),size...),','))
        end
        packet=read_packet(leg,k)
        @assert packet["bath"]==bath && angular_sha(old)==packet["angular_sha256"]
        @assert length(packet["h"])==length(slabs)
        for (j,s) in enumerate(slabs)
            @assert s.h==packet["h"][j] && s.χ==packet["χ"][:,j] && s.q==packet["q"][:,j]
        end
    end
    write(output,join(result,'\n')*"\n")
    println(last(result))
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==5 || error("Expected PARENT LEG PRIOR LAST NEW_CSV")
    run(ARGS[1:2]...,parse.(Int,ARGS[3:4])...,ARGS[5])
end
