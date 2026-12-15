# Matched continuation experiment. Preserve the original restart reader
# and accepted-state sweep, and label all resulting bundles separately.
using SHA
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use a fresh Julia process")
length(ARGS)==7 || error("Expected TABLES ROOT PIN SCHEDULE OUT STEP40 LAST")
driver=joinpath(@__DIR__,"cloud_ir_coupled.jl")
src=read(driver,String)
bytes2hex(sha256(src))=="d61fdbbc7f7b7c8731f935ab1b1f9ed2ce937812589f8fc92aada63504cfecde" ||
    error("Recheck the transport and restart entry points")
body=first(split(src,"if ARGS==[\"--test\"]"))
# Only use the shortcut inside Newton. Both sweeps of a recorded
# stage always follow the reference path, including its positivity test.
key="CT.advance!(out,input,g,χ,q,h,bath;"
resume="st,s,history=read_stream(resume,cfg,initial,contract)"
count(key,body)==2 && count(resume,body)==1 || error("Different cloud driver")
source=replace(body,
    "abspath(PROGRAM_FILE)==(@__FILE__) || error(\"Use a fresh Julia process\")"=>"",
    key=>"trial_sweep!(sink,out,input,s.geometry,χ,q,h,bath;",
    resume=>resume*"\n        mark_trial!(contract,st)")
Base.include_string(Main,source,driver)
include("ir_fluence.jl")

function mark_trial!(contract,st)
    st.step==40 || error("Expected Run 66 checkpoint 40")
    for name in ("cloud_fluence_trial.jl","ir_fluence.jl")
        contract["methods"][name]=Experiment.digest(joinpath(@__DIR__,name))
    end
end

function trial_sweep!(sink,out,input,geo,χ,q,h,bath;projection,pressure=nothing)
    projection===Val(:moment) || error("Unknown projection")
    if isnothing(sink)
        IRFluence.advance!(out,input,geo,χ,q,h,bath;pressure)
    else
        CT.advance!(out,input,geo.disk,χ,q,h,bath;pressure,projection)
    end
end

use_ray_rows!(ARGS[2])
Base.invokelatest(run_cloud,ARGS[1:5]...,128,true,parse(Int,ARGS[7]),ARGS[6])
