# Subdivide the original proposal at a native Run 66 checkpoint.
# Only publish a comparison when every substep lands as requested.
using SHA
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use an isolated process")
length(ARGS)==8 || error("Expected TABLES RUN PIN SCHEDULE SERIES OUT FIRST DIVISOR")
const parts=parse(Int,pop!(ARGS))
@assert parts>1

# Load the pinned one-step methods without running their final call.
endpoint=joinpath(@__DIR__,"cloud_lw_endpoint.jl")
code=read(endpoint,String)
@assert bytes2hex(sha256(code))=="bcccd99b82f43369a5d6a50eea9249d9bb4dc9eb777bfc75ef66d194c4e8a362"
entry="Base.include_string(Main,replace(text,"
@assert count(entry,code)==1
Base.include_string(Main,replace(code,
    "abspath(PROGRAM_FILE)==(@__FILE__) || error(\"Use an isolated process\")"=>"",
    entry=>"text=first(split(text,\"Base.include_string(Main,String(run_tail),trial)\"))\n"*entry),
    endpoint)
use_ray_rows!(ARGS[2])
insert_lw(ARGS[2])

function interval(st,contract)
    @assert st.step+1==parse(Int,ARGS[7]) && st.step+1>=length(readlines(ARGS[4]))
    dt=st.dt_next/parts
    goal=Titan.State.clock_after(st.time,st.time_lo,st.dt_next)
    cursor=(st.time,st.time_lo)
    for _ in 1:parts
        cursor=Titan.State.clock_after(cursor...,dt)
    end
    @assert cursor==goal
    mark_lw!(contract)
    contract["methods"][basename(@__FILE__)]=Experiment.digest(@__FILE__)
    contract["trial"]["subdivisions"]=parts
    dt
end

# Replay the same driver loop. Bind the new cap after validating the
# parent, and check the actual accepted duration before recording it.
start=first(findfirst("function run_cloud(",body))
loop=body[start:last(findnext("\nend\n",body,start))]
@assert count(resume,loop)==count("cap=Inf",loop)==count("r.ok &&",loop)==1
Base.include_string(Main,replace(loop,
    resume=>resume*"\n        fixed=interval(st,contract)",
    "cap=Inf"=>"cap=fixed",
    "r.ok &&"=>"st.dt==fixed && r.ok &&"),driver)
first_step=parse(Int,ARGS[7])
Base.invokelatest(run_cloud,ARGS[1:4]...,folder,128,true,first_step+parts-1,
                  joinpath(ARGS[5],"checkpoint-$(first_step-1)"))
