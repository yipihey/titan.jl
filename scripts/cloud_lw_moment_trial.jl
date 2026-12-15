# Isolated numerical experiment using the same material exchange in
# the transfer and energy equations. No new rate or momentum opacity.
using SHA
abspath(PROGRAM_FILE)==(@__FILE__) || error("Run in a fresh process")
length(ARGS)==7 || error("Expected TABLES RUN PIN SCHEDULE SERIES OUT STEP")
pushfirst!(ARGS,"--iterate")
trial_file=joinpath(@__DIR__,"cloud_stream_lw_trial.jl")
trial_source=read(trial_file,String)
@assert bytes2hex(sha256(trial_source))=="d1d214fc2348b17dfafbd603174f388b8ccb439997ae7abe09abfc232adb36c9"
pre,run_tail=split(trial_source,"use_ray_rows!(ARGS[2])")
Base.include_string(Main,replace(pre,
    "abspath(PROGRAM_FILE)==(@__FILE__) || error(\"Use a fresh process\")"=>"",
    "include(\"stream_lw_response.jl\")"=>"",
    "contract[\"trial\"]=Dict(\"iterate\"=>repeat_lw)"=>"identify_moment!(contract)"),trial_file)
include("lw_moment_test.jl")
function identify_moment!(contract)
    contract["trial"]=Dict("iterate"=>true,"moment"=>true)
    for file in ("cloud_lw_moment_trial.jl","lw_moment_test.jl")
        contract["methods"][file]=Experiment.digest(joinpath(@__DIR__,file))
    end
end

# The local Jv already contains the derivatives of the material rates.
# Use those same derivatives to seed the angular sweep.
response_file=joinpath(@__DIR__,"stream_lw_response.jl")
response_source=read(response_file,String)
@assert Experiment.digest(response_file)=="ebd464b3748fbe6e6bc189108e784e45c2beac27497b893cfa5e29d1c2ed2c90"
start=first(findfirst("coeff=[_angular_coefficients",response_source))
stop=first(findfirst(" for k in 1:n]",response_source))
Base.include_string(Main,response_source[1:start-1]*"coeff=[moment_coeff(w,k)"*response_source[stop:end],response_file)
install_moment_test(ARGS[2])
Base.include_string(Main,String(run_tail),trial_file)
