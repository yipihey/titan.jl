# Use the actual first stage after a restart. Run outside simulation timings.
using ForwardDiff
include("check_typed_rays.jl")

function measure(io,geo,prepared,χ::Vector{T},q,bath) where T
    g=geo.disk
    work,trial=CT.Field(g,T),CT.Trial(g,T)
    p,t=CT.Pressure(geo,T),CT.Pressure(geo,T)
    function repeat(full,n)
        for _ in 1:n
            if full
                CT.advance!(work,prepared.input,g,χ,q,prepared.h,bath;pressure=p)
            else
                CT.evaluate!(trial,prepared,χ,q,bath;pressure=t)
            end
        end
    end
    function check(a,b)
        @assert isequal(a,b)
        T===Float64 && return
        @assert all(isequal.(ForwardDiff.partials.(a),ForwardDiff.partials.(b)))
    end
    repeat(true,1)
    repeat(false,1)
    for name in (:energy,:average,:power_c)
        check(getproperty(work,name),getproperty(trial.scratch,name))
    end
    check(p.average,t.average)
    check(p.terminal,t.terminal)
    @assert isempty(trial.scratch.pieces) && isempty(trial.scratch.ends)
    for i in 1:8, full in (isodd(i),iseven(i))
        n=10
        r=@timed repeat(full,n)
        @assert iszero(r.compile_time)
        bytes=full ? sizeof(work.pieces)+sizeof(work.ends) : 0
        println(io,join((T===Float64 ? "primal" : "dual",i,full,n,r.time,r.bytes,bytes),','))
    end
end

function bench(root,k,out)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    @assert !ispath(out)
    packet=read_packet(root,k)
    snapshot=h5open(read,joinpath(root,"step-$(k+1).h5"))
    a=snapshot["1"]
    geo=Rays.geometry(snapshot["r"])
    g=geo.disk
    old,next=CT.Field(g),CT.Field(g)
    bath=packet["bath"]
    for i in eachindex(packet["h"])
        CT.advance!(next,old,g,packet["χ"][:,i],packet["q"][:,i],packet["h"][i],bath)
        CT.reduce_history!(next,128)
        old,next=next,old
    end
    @assert angular_sha(old)==packet["angular_sha256"] && old.energy==a["stored"] && bath==a["bath"]
    prepared=CT.prepare!(CT.Exposure(g),old,a["h"])
    open(out,"w") do io
        println(io,"lane,pair,history,iterations,seconds,allocated,terminal_bytes")
        measure(io,geo,prepared,a["χ"],a["q"],bath)
        # Representative signed perturbations in all shells. Zero
        # opacity remains unperturbed at its physical boundary.
        χ=[ForwardDiff.Dual(x,x*sin(k)) for (k,x) in enumerate(a["χ"])]
        q=[ForwardDiff.Dual(x,x*cos(k)) for (k,x) in enumerate(a["q"])]
        measure(io,geo,prepared,χ,q,bath)
    end
end
length(ARGS)==3 || error("Expected LEG STEP NEW_CSV")
bench(ARGS[1],parse(Int,ARGS[2]),ARGS[3])
