# Replay the same active-set trial with the accepted reference duration
# imposed from the start. The free trial and its restart contract remain
# reproducible independently. Abort if the solver cannot reach that clock.
using SHA
abspath(PROGRAM_FILE)==(@__FILE__) || error("Run in a fresh process")

function control_schedule(control)
    rows=readlines(joinpath(control,"steps.csv"))[2:end]
    records=String[]
    for line in rows
        k,t,lo,dt=split(line,',')[1:4]
        step=parse(Int,k)
        isempty(records) && append!(records,fill("",step-1))
        step==length(records)+1 || error("Discontinuous control")
        push!(records,join((k,k,t,lo,dt),','))
    end
    for k in parse.(Int,ARGS[7:end])
        isempty(records[k]) && error("No matching step")
    end
    records
end

file=joinpath(@__DIR__,"cloud_stream_wien.jl")
program=read(file,String)
bytes2hex(sha256(program))=="a1ebf4eaba311bab2599c48c4086fa2148d3b29f5ffc5da0e4d832af8c235844" ||
    error("Review active-set trial")
# Use the driver's prescribed schedule and exact clock check. The
# original checkpoint still uses the initial comparison schedule.
program=replace(program,
    "abspath(PROGRAM_FILE)==(@__FILE__) || error(\"Run in a fresh process\")"=>"",
    "resume=>resume*"=>"\"records=readlines(schedule)[2:end]\"=>\"records=control_schedule(ARGS[5])\",\n    resume=>resume*",
    "for name in (\"cloud_stream_wien.jl\","=>"for name in (\"cloud_stream_wien_matched.jl\",\"cloud_stream_wien.jl\",")
Base.include_string(Main,program,file)
