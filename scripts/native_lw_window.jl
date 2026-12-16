# Load with -L before cloud_lw_native.jl. Continue autonomously from a
# reference checkpoint, changing only the stopping step. The first step
# must reproduce the single-step experiment. Compare elapsed times only
# at matching two-word clocks and report where the controller diverges.
length(ARGS)==8 || error("Expected TABLES RUN PIN SCHEDULE SERIES OUT FIRST LAST")
const last_native_step=parse(Int,pop!(ARGS))
last_native_step>parse(Int,last(ARGS)) || error("Expected more than one step")

function read_reference(path::String,cfg,initial,contract)
    data=invoke(read_reference,NTuple{4,Any},path,cfg,initial,contract)
    contract["methods"][basename(@__FILE__)]=Experiment.digest(@__FILE__)
    contract["trial"]["last_step"]=last_native_step
    data
end

function run_cloud(lit,root,pin,schedule,dir::String,capacity,ray_rows,first_step,resume_path)
    @assert basename(PROGRAM_FILE)=="cloud_lw_native.jl" && dir==folder
    @assert basename(resume_path)=="checkpoint-$(first_step-1)"
    invoke(run_cloud,NTuple{9,Any},lit,root,pin,schedule,dir,capacity,ray_rows,
           last_native_step,resume_path)
end
