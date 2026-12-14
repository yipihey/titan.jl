# Reproduce each accepted state before retaining the intermediate TR state.
include("refine_cloud_step.jl")
include("verified_cloud.jl")
function save_stages(lit,root,pin,out,steps)
    inputs = sort!(unique(vcat(steps.-1,steps)))
    verify_cloud_inputs(root,pin,inputs)
    tables = replay_tables(lit,root)
    mkdir(out)
    for k in steps
        refine_cloud_step(tables,root,joinpath(out,string(k)),k,[1];save_stage=true)
    end
    verify_cloud_inputs(root,pin,inputs)
end
if abspath(PROGRAM_FILE)==(@__FILE__)
    save_stages(ARGS[1:4]...,parse.(Int,ARGS[5:end]))
end
