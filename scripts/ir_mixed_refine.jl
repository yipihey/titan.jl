# Load before ir_mixed_trial.jl in a separate Julia process. Limit
# the timestep with the reference schedule. Never edit the state or
# its controller. Refuse comparisons if either clock word disagrees.
@assert basename(PROGRAM_FILE)=="ir_mixed_trial.jl"
const refinement_source=popfirst!(ARGS)
const subdivisions=parse(Int,popfirst!(ARGS))
@assert subdivisions>1 && ispow2(subdivisions)
function refined_leg end

function matched_substeps(st,contract,stop)
    lines=readlines(refinement_source)
    @assert startswith(first(lines),"step,time,time_lo,dt,") && length(lines)>1
    @assert stop==st.step+subdivisions*(length(lines)-1)
    schedule=fill("",st.step)
    clock=_clock(st)
    for (j,line) in enumerate(lines[2:end])
        step,time,lo,dt=split(line,',')[1:4]
        @assert parse(Int,step)==st.step+j
        cap=parse(Float64,dt)/subdivisions
        for i in 1:subdivisions
            clock=Titan.State.clock_after(clock...,cap)
            push!(schedule,join((length(schedule)+1,step,clock...,cap),','))
        end
        @assert clock==(parse(Float64,time),parse(Float64,lo))
    end
    contract["refinement"]=Dict("reference"=>Experiment.digest(refinement_source),
        "parts"=>subdivisions,"driver"=>Experiment.digest(@__FILE__))
    schedule
end

function run_cloud(lit,root,pin,schedule,dir::String,capacity,ray_rows,stop,resume)
    # Reuse the exact adaptive driver's acceptance, recording and
    # checkpoint paths. Change only the vector of time caps after load.
    @assert Experiment.digest(joinpath(resume,"stream.h5")) in values(inputs)
    start=first(findfirst("function run_cloud(",baseline))
    loop=baseline[start:last(findnext("\nend\n",baseline,start))]
    load_fragment("cloud_ir_coupled.jl",amend(loop,
        "function run_cloud("=>"function refined_leg(",
        "st,s,history=read_stream(resume,cfg,initial,contract)"=>"""
            st,s,history=trial_read(resume,cfg,initial,contract)
            records=matched_substeps(st,contract,stop)"""))
    Base.invokelatest(refined_leg,lit,root,pin,schedule,dir,capacity,ray_rows,stop,resume)
end
