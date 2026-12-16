# Run the pinned mixed driver with the solver's optional midpoint log.
# Preserve the archived method digests and leave the solver unchanged.
using SHA
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use a fresh Julia process")
function log_midpoints(dir,step,checks,limiter)
    for (i,check) in enumerate(checks)
        Experiment.append_row(joinpath(dir,"midpoints.csv"),(;step,attempt=i,check...,limiter))
    end
end
let path=normpath(joinpath(@__DIR__,"..","ir_mixed_trial.jl"))
    driver=read(path,String)
    @assert bytes2hex(sha256(driver))=="a251d328fb9a7544c570b95a8f8221bca7ced7296fe590b0e343c00c42abb35a"
    hook="    load_fragment(\"cloud_ir_coupled.jl\",amend(driver,start=>\"\","
    @assert count(hook,driver)==1
    source=replace(driver,"abspath(PROGRAM_FILE)==(@__FILE__) || error(\"Use a fresh Julia process\")"=>"";count=1)
    source=replace(source,hook=>hook*raw"""
        "measured=@timed advance_step!"=>"checks=NamedTuple[]; measured=@timed advance_step!",
        "dt_cap=cap,st_g_out=stage)"=>"dt_cap=cap,st_g_out=stage,midpoint_log=checks)",
        "r=measured.value"=>"r=measured.value\n        log_midpoints(dir,step,checks,nk.next_limiter)",
    """)
    # Resolve nested includes relative to the archived driver.
    task_local_storage(:SOURCE_PATH,path) do
        Base.include_string(Main,source,path)
    end
end
