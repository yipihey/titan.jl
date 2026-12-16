# Load last with -L in a fresh mixed refinement process. Record time
# inside transport! separately from preparation of gas coefficients.
using Profile
const sweep_times = NamedTuple[]
const stream_steps = Ref(0)

function transport!(s,guess,bath::Float64,dt::Float64,theta::Float64,chi,q,scatter,sink)
    calls=s.calls
    start=sum(k*v for (k,v) in enumerate(scatter_counts))
    x=@timed invoke(transport!,Tuple{Any,Any,Any,Float64,Any,Any,Any,Any,Any},
                    s,guess,bath,dt,theta,chi,q,scatter,sink)
    sweeps=sum(k*v for (k,v) in enumerate(scatter_counts))-start
    @assert s.calls==calls+1 && sweeps>=2
    old=theta==0.5 ? s.old : s.midpoint
    N=isnothing(sink) ? length(s.prepared.input.pieces) : length(old.pieces)
    push!(sweep_times,(;call=s.calls,theta,lanes=sizeof(eltype(q))÷8-1,history=!isnothing(sink),
        input=N,output=length(first(x.value).pieces),sweeps,x.time,x.bytes,x.compile_time,x.gctime))
    x.value
end

function record_work(dir::String,n::Int,s)
    @assert length(sweep_times)==s.calls
    invoke(record_work,Tuple{Any,Any,Any},dir,n,s)
    stream_steps[]+=1
    for r in sweep_times
        Experiment.append_row(joinpath(dir,"sweep_times.csv"),(;step=n,r...))
    end
    empty!(sweep_times)
    if stream_steps[]==1
        Profile.init(n=10^7,delay=.005)
        Profile.clear()
        Profile.start_timer()
    elseif n==parse(Int,ARGS[6])
        Profile.stop_timer()
        for format in (:flat,:tree)
            open(joinpath(dir,"profile-$format.txt"),"w") do io
                Profile.print(IOContext(io,:displaysize=>(100,220));format,mincount=30,sortedby=:count)
            end
        end
    end
end
