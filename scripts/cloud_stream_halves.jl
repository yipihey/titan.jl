# Refine every accepted interval independently in duration, continuously
# evolving both the gas and the rays. Abort on any controller subdivision.
using SHA
abspath(PROGRAM_FILE)==(@__FILE__) || error("Run in a fresh process")
length(ARGS)==8 || error("Expected TABLES RUN PIN SCHEDULE OUT STEP73 STEPS TARGET")
const target=parse(Int,ARGS[8])
target>73 || error("No steps to refine")

function halves!(contract,st)
    st.step==73 || error("Expected step 73")
    for name in ("cloud_stream_halves.jl","ir_flight.jl")
        contract["methods"][name]=Experiment.digest(joinpath(@__DIR__,name))
    end
    contract["trial"]=Dict("policy"=>"halves","steps"=>Experiment.digest(ARGS[7]),"target"=>target)
    records=fill("",st.step)
    clock=_clock(st)
    step=st.step
    for row in readlines(ARGS[7])[2:end]
        n,t,lo,dt=split(row,',')[1:4]
        k=parse(Int,n)
        st.step<k<=target || continue
        k==step+1 || error("Reference gap")
        step=k
        half=parse(Float64,dt)/2
        for i in 1:2
            clock=Titan.State.clock_after(clock...,half)
            push!(records,join((length(records)+1,k,clock...,half),','))
        end
        clock==(parse(Float64,t),parse(Float64,lo)) || error("Inexact subdivision at $k")
    end
    step==target || error("Missing target")
    records
end

driver=joinpath(@__DIR__,"cloud_ir_coupled.jl")
src=read(driver,String)
bytes2hex(sha256(src))=="d61fdbbc7f7b7c8731f935ab1b1f9ed2ce937812589f8fc92aada63504cfecde" ||
    error("Review transport and schedule hooks")
body=first(split(src,"if ARGS==[\"--test\"]"))
resume="st,s,history=read_stream(resume,cfg,initial,contract)"
sweep="projection=Val(:moment)"
count(sweep,body)==2 && count(resume,body)==1 || error("Unexpected driver")
Base.include_string(Main,replace(body,
    "abspath(PROGRAM_FILE)==(@__FILE__) || error(\"Use a fresh Julia process\")"=>"",
    sweep=>"projection=IRFlight.Cache()",
    resume=>resume*"\n        records=halves!(contract,st)"),driver)
include("ir_flight.jl")
use_ray_rows!(ARGS[2])
Base.invokelatest(run_cloud,ARGS[1:5]...,128,true,73+2*(target-73),ARGS[6])
