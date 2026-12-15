# Isolate the proposed growth rule on the original Run 66 transport.
# Replay the anchor step too, so that current stage counts and Cauchy
# decisions (including fallback) are measured rather than inferred.
using SHA
abspath(PROGRAM_FILE)==(@__FILE__) || error("Run in a fresh process")
length(ARGS)==8 || error("Expected TABLES RUN PIN SCHEDULE OUT BUNDLE STEPS TARGET")
source=joinpath(@__DIR__,"cloud_stream_growth.jl")
text=read(source,String)
bytes2hex(sha256(text))=="1f022513b681ebec91d8831350348844467718884c6064db401f6d1e1f678613" ||
    error("Review controller experiment")
# Reuse the archived implementation, keeping the previous experiment's
# checkpoint contract and source digest unchanged.
prefix=first(split(text,"mkdir(ARGS[5])"))
prefix=replace(prefix,
    "abspath(PROGRAM_FILE)==(@__FILE__) || error(\"Run in a fresh process\")"=>"",
    "Expected step 73 before target"=>"Expected adaptive start before target",
    "sweep=>\"projection=IRFlight.Cache()\","=>"",
    "include(\"ir_flight.jl\")"=>"",
    "st.step==73"=>"length(readlines(ARGS[4]))<=st.step<target-1",
    "cloud_stream_growth.jl\",\"ir_flight.jl"=>"cloud_stream_growth.jl\",\"cloud_stream_growth_window.jl")
Base.include_string(Main,prefix,source)
policy[]=:growth
Base.invokelatest(run_cloud,ARGS[1:4]...,ARGS[5],128,true,target,ARGS[6])
