# Read actual bundles in isolation using only the initial state and
# each bundle's retained source intervals. The independent chronological
# replay checks every stage in the complete time series.
using SHA
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use a fresh Julia process")
length(ARGS)>=5 || error("Expected RUN PIN SCHEDULE OUT BUNDLE...")
driver=joinpath(@__DIR__,"../scripts/cloud_ir_coupled.jl")
src=read(driver,String)
bytes2hex(sha256(src))=="d61fdbbc7f7b7c8731f935ab1b1f9ed2ce937812589f8fc92aada63504cfecde" ||
    error("Review restart interface")
body=first(split(src,"if ARGS==[\"--test\"]"))
Base.include_string(Main,replace(body,
    "include(\""=>"include(\"../scripts/",
    "abspath(PROGRAM_FILE)==(@__FILE__) || error(\"Use a fresh Julia process\")"=>""),driver)

function check_history(root,pin,schedule,out,bundles)
    verify_cloud_inputs(root,pin,0,23)
    _,cfg,_=Experiment.restore(root;exact_runtime=true)
    initial=archived_cloud_state(root,cfg,0)
    contract=stream_contract(root,pin,schedule,128,true)
    ispath(out) && error("Choose a new output")
    for path in bundles
        st,s,slabs=read_stream(path,cfg,initial,contract)
        @assert basename(path)=="checkpoint-$(st.step)"
        record=(;st.step,st.time,st.time_lo,st.dt,st.dt_next,slabs=length(slabs),
            pieces=length(s.old.pieces),angular=angular_digest(s.old))
        Experiment.append_row(out,record)
    end
end
check_history(ARGS[1:4]...,ARGS[5:end])
