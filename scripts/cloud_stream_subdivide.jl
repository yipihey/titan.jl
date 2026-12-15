# Local refinement study. Read the unmodified angular history at k-1,
# then cap each advance at a fraction of the original accepted duration.
using SHA
abspath(PROGRAM_FILE)==(@__FILE__) || error("Run in a fresh process")
length(ARGS)>=8 || error("Expected TABLES RUN PIN SCHEDULE CONTROL OUT PARTS STEP...")
const parts=parse(Int,ARGS[7])
ispow2(parts) && parts>1 || error("Use a power of two greater than one")

function substeps!(contract,st,stop)
    k=st.step+1
    stop==st.step+parts || error("Unexpected anchor")
    file=joinpath(ARGS[5],"steps.csv")
    row=only(filter(x->startswith(x,"$k,"),readlines(file)))
    t,lo,dt=parse.(Float64,split(row,',')[2:4])
    contract["methods"][basename(@__FILE__)]=Experiment.digest(@__FILE__)
    contract["trial"]=Dict("parts"=>parts,"step"=>k,"reference"=>bytes2hex(sha256(row)))
    records=fill("",st.step)
    clock=_clock(st)
    for i in 1:parts
        clock=Titan.State.clock_after(clock...,dt/parts)
        push!(records,join((st.step+i,k,clock...,dt/parts),','))
    end
    clock==(t,lo) || error("Inexact subdivision")
    records
end

driver=joinpath(@__DIR__,"cloud_ir_coupled.jl")
src=read(driver,String)
bytes2hex(sha256(src))=="d61fdbbc7f7b7c8731f935ab1b1f9ed2ce937812589f8fc92aada63504cfecde" ||
    error("Review transport and schedule hooks")
body=first(split(src,"if ARGS==[\"--test\"]"))
resume="st,s,history=read_stream(resume,cfg,initial,contract)"
count(resume,body)==1 || error("Unexpected driver")
Base.include_string(Main,replace(body,
    "abspath(PROGRAM_FILE)==(@__FILE__) || error(\"Use a fresh Julia process\")"=>"",
    resume=>resume*"\n        records=substeps!(contract,st,stop)"),driver)

use_ray_rows!(ARGS[2])
mkdir(ARGS[6])
for k in parse.(Int,ARGS[8:end])
    k>=length(readlines(ARGS[4])) || error("Select an adaptive step")
    Base.invokelatest(run_cloud,ARGS[1:4]...,joinpath(ARGS[6],string(k)),128,true,
                      k-1+parts,joinpath(ARGS[5],"checkpoint-$(k-1)"))
end
