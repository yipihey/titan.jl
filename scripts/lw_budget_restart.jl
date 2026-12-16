# Load before cloud_lw_native.jl, in a fresh process. Append LAST,
# the original reference checkpoint and the input stream SHA-256.
# The original reference is required even when resuming a child.
include("lw_stage_energy.jl")
length(ARGS)==10 || error("Expected TABLES RUN PIN SCHEDULE SERIES OUT FIRST LAST ORIGIN SHA256")
const lw_input_sha=pop!(ARGS)
const lw_origin=pop!(ARGS)
const lw_stop=parse(Int,pop!(ARGS))
lw_stop>=parse(Int,last(ARGS)) || error("Empty window")

lw_budget_source(cfg)="integrated"

function run_cloud(lit,root,pin,schedule,dir::String,capacity,ray_rows,first_step,resume_path)
    @assert basename(PROGRAM_FILE)=="cloud_lw_native.jl" && dir==folder
    @assert basename(resume_path)=="checkpoint-$(first_step-1)"
    invoke(run_cloud,NTuple{9,Any},lit,root,pin,schedule,dir,capacity,ray_rows,
           lw_stop,resume_path)
end

function validate_lw_budget(b,cfg,n,step)
    Set(keys(b))==Set(("step","dose","energy")) && b["step"]===step ||
        error("Unexpected budget record")
    d,v=b["dose"],b["energy"]
    d isa Float64 && 0<=d<=cfg.solver.h2_coupling_tol || error("Invalid LW dose")
    v isa Vector{Float64} && length(v)==n && all(x->0<=x<=cfg.solver.newton_tol,v) ||
        error("Invalid LW shell energy")
    b
end

function write_stream(path::String,st,cfg,s,history,contract)
    # One atomic publication with the native state and angular history.
    b=Dict("step"=>st.step,"dose"=>predicted_dose[],"energy"=>copy(skipped_band))
    child=copy(contract)
    child["lw_budget"]=validate_lw_budget(b,cfg,st.nz,st.step)
    invoke(write_stream,NTuple{6,Any},path,st,cfg,s,history,child)
end

function read_reference(path::String,cfg::Titan.TitanConfig,initial::Titan.SimState,contract::Dict)
    file=joinpath(path,"stream.h5")
    Experiment.digest(file)==lw_input_sha || error("LW input digest mismatch")
    # Derive the entire expected contract from the original authenticated
    # cloud and the current code. Never trust solver options from a child.
    origin=invoke(read_reference,Tuple{String,Titan.TitanConfig,Any,Dict},
                  lw_origin,cfg,initial,contract)
    contract["methods"][basename(@__FILE__)]=Experiment.digest(@__FILE__)
    contract["trial"]["lw_budget_source"]=lw_budget_source(cfg)
    prior=parse(Int,last(ARGS))-1
    if prior==origin[1].step
        lw_input_sha==contract["trial"]["parent"] || error("Wrong LW origin")
        return origin
    end
    prior>origin[1].step || error("Restart precedes LW origin")
    b=h5open(file,"r") do f
        TOML.parse(read(f,"contract"))["lw_budget"]
    end
    validate_lw_budget(b,cfg,initial.nz,prior)
    expected=copy(contract)
    expected["lw_budget"]=b
    state=read_stream(path,cfg,initial,expected)
    state[1].step==prior && Experiment.digest(file)==lw_input_sha || error("Wrong LW step or digest")
    # Commit only after the complete native and angular replay succeeds.
    predicted_dose[]=b["dose"]
    copyto!(skipped_band,b["energy"])
    state
end
