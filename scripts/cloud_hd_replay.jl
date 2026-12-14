# Independent one-interval probes, never a continuation of the managed run.
# julia --project=SOLVER scripts/cloud_hd_replay.jl TABLES RUN PIN NEW_DIR control|association|reverse|product STEP...
include("refine_cloud_step.jl")
include("verified_cloud.jl")

include("cloud_hd_probe.jl")

function hd_intervals(lit,root,pin,out,model,steps)
    isempty(steps) && error("Missing step numbers")
    inputs = sort!(unique(vcat(steps.-1,steps)))
    verify_cloud_inputs(root,pin,inputs)
    tables = replay_tables(lit,root)
    mkdir(out)
    sha = hd_probe(model)
    Experiment.toml(joinpath(out,"probe.toml"),Dict("model"=>model,"steps"=>steps,
        "kinetics_sha256"=>sha,"prefix_sha256"=>Experiment.digest(pin)))
    for k in steps
        # Cap the cost of abrupt rate switches that force very short retries.
        # An incomplete interval supplies no endpoint for comparison.
        limit = model == "control" ? nothing : 8
        Base.invokelatest(refine_cloud_step,tables,root,joinpath(out,string(k)),k,[1];
                          shells=true,sensitivity_limit=limit)
    end
    verify_cloud_inputs(root,pin,inputs)
end

if abspath(PROGRAM_FILE) == @__FILE__
    hd_intervals(ARGS[1:5]...,parse.(Int,ARGS[6:end]))
end
