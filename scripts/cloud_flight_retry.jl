# Replay the first sustained retries of Run 66 with cached fixed flights.
# Load the same pinned cloud driver used by the integrated-arrival
# experiment. The observation hook runs after writing each accepted step.
using SHA
abspath(PROGRAM_FILE)==(@__FILE__) || error("Run in a fresh process")
length(ARGS)==7 || error("Expected TABLES RUN PIN SCHEDULE OUT STEP73 LAST")
include("cloud_error_terms.jl")
driver=joinpath(@__DIR__,"cloud_ir_coupled.jl")
src=read(driver,String)
bytes2hex(sha256(src))=="d61fdbbc7f7b7c8731f935ab1b1f9ed2ce937812589f8fc92aada63504cfecde" ||
    error("Review the transport and recording hooks")
body=first(split(src,"if ARGS==[\"--test\"]"))
# Only the two moment sweeps inside transport! change. The step 73
# angular reconstruction uses the original code and contract.
resume="st,s,history=read_stream(resume,cfg,initial,contract)"
record="record!(dir,st,stage,before,L,r,s,measured,nk.gmres_total-gm,cfg,bc)"
sweep="projection=Val(:moment)"
count(resume,body)==count(record,body)==1 && count(sweep,body)==2 || error("Unrecognized driver")
source=replace(body,
    "abspath(PROGRAM_FILE)==(@__FILE__) || error(\"Use a fresh Julia process\")"=>"",
    sweep=>"projection=IRFlight.Cache()",
    resume=>resume*"\n        identify!(contract,st)",
    record=>record*"\n        save_attempts(dir,st,r)")
Base.include_string(Main,source,driver)
include("ir_flight.jl")

function identify!(contract,st)
    st.step==73 || error("Expected step 73")
    for name in ("cloud_flight_retry.jl","ir_flight.jl","cloud_error_terms.jl")
        contract["methods"][name]=Experiment.digest(joinpath(@__DIR__,name))
    end
end

function save_attempts(dir,st,r)
    @assert !isempty(history) && all(x->x.step==st.step,history)
    @assert last(history).emax==r.err_est && last(history).dt==st.dt
    for row in history
        Experiment.append_row(joinpath(dir,"errors.csv"),row)
    end
    empty!(history)
    for (stage,line) in ((:midpoint,r.h2.midpoint),(:endpoint,r.h2.endpoint))
        Experiment.append_row(joinpath(dir,"lines.csv"),
            (;step=st.step,stage,line.solves,line.newton,line.gmres,line.relative,line.thermal))
    end
end
use_ray_rows!(ARGS[2])
install_error_trace()
Base.invokelatest(run_cloud,ARGS[1:5]...,128,true,parse(Int,ARGS[7]),ARGS[6])
