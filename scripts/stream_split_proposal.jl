# Load before cloud_stream_observe.jl to subdivide one proposed
# timestep on a copy. The parent replay and controller stay unchanged.
function split_proposal end

function split_schedule(st,contract,resume,stop)
    @assert st.step==parse(Int,ARGS[7])
    parts=stop-st.step
    @assert parts>1 && ispow2(parts)
    dt=st.dt_next/parts
    clock=_clock(st)
    rows=fill("",st.step)
    for i in 1:parts
        clock=Titan.State.clock_after(clock...,dt)
        push!(rows,join((st.step+i,st.step+1,clock...,dt),','))
    end
    @assert clock==Titan.State.clock_after(_clock(st)...,st.dt_next)
    contract["methods"][basename(@__FILE__)]=Experiment.digest(@__FILE__)
    contract["trial"]=Dict("parent"=>Experiment.digest(joinpath(resume,"stream.h5")),
                            "proposal"=>st.dt_next,"subdivisions"=>parts)
    rows
end

function run_cloud(lit,root,pin,schedule,dir::String,capacity,ray_rows,stop,path)
    @assert basename(PROGRAM_FILE)=="cloud_stream_observe.jl"
    args=(lit,root,pin,schedule,dir,capacity,ray_rows,stop,path)
    if dir!=ARGS[6]
        @assert stop==parse(Int,ARGS[7])
        return invoke(run_cloud,NTuple{9,Any},args...)
    end
    # Reuse the observer's verified driver and its exact clock checks.
    start=first(findfirst("function run_cloud(",body))
    loop=body[start:last(findnext("\nend\n",body,start))]
    hook="st,s,history=read_stream(resume,cfg,initial,contract)"
    @assert count(hook,loop)==1 && ray_rows
    Base.include_string(Main,replace(loop,
        "function run_cloud("=>"function split_proposal(",
        hook=>hook*"\n        records=split_schedule(st,contract,resume,stop)"),driver)
    Base.invokelatest(split_proposal,args...)
end
