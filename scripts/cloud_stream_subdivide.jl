# Local refinement study. Read the unmodified angular history at k-1,
# then target each subdivision without overriding a smaller controller step.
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
    contract["methods"]["cloud_refinement.jl"]=Experiment.digest(joinpath(@__DIR__,"cloud_refinement.jl"))
    contract["trial"]=Dict("parts"=>parts,"step"=>k,"reference"=>bytes2hex(sha256(row)))
    records=Tuple{Float64,Float64}[]
    clock=_clock(st)
    for i in 1:parts
        clock=Titan.State.clock_after(clock...,dt/parts)
        push!(records,clock)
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
loop="for step in st.step+1:last_step"
count(resume,body)==count(loop,body)==count("cap=Inf",body)==1 || error("Unexpected driver")
Base.include_string(Main,replace(body,
    "abspath(PROGRAM_FILE)==(@__FILE__) || error(\"Use a fresh Julia process\")"=>"",
    resume=>resume*"\n        targets=substeps!(contract,st,stop)",
    loop=>"while !isempty(targets)\n        goal=first(targets)\n        step=st.step+1",
    "cap=Inf"=>"cap=refinement_cap(_clock(st),goal,st.dt_next,cfg.solver.dt_min,true)",
    "        s.old=s.endpoint"=>"        _clock(before)<_clock(st)<=goal || error(\"Unmatched subdivision\")\n"*
        "        _clock(st)==goal && popfirst!(targets)\n        s.old=s.endpoint"),driver)

use_ray_rows!(ARGS[2])
mkdir(ARGS[6])
for k in parse.(Int,ARGS[8:end])
    k>=length(readlines(ARGS[4])) || error("Select an adaptive step")
    Base.invokelatest(run_cloud,ARGS[1:4]...,joinpath(ARGS[6],string(k)),128,true,
                      k-1+parts,joinpath(ARGS[5],"checkpoint-$(k-1)"))
end
