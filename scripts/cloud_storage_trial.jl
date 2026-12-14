# Use an independent free step for each one-step reference, then
# require its exact recovery before subdividing the interval.
include("cloud_gravity_refinement.jl")

function storage_trial(lit,root,pin,dir)
    steps = [240,229]
    verify_cloud_inputs(root,pin,sort!(unique(vcat(steps.-1,steps))))
    tables = replay_tables(lit,root)
    trial = mkdir(joinpath(dir,"trial"))
    for k in steps
        refine_cloud_step(tables,root,joinpath(trial,string(k)),k,[1];sensitivity_limit=8)
    end
    gravity_refinement(lit,root,pin,joinpath(dir,"refinement"),steps;trial,save_substeps=true)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    storage_trial(ARGS...)
end
