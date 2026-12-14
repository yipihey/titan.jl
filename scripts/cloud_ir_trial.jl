# One fresh, fully coupled solve from each pinned starting state. A
# missed clock, exhausted work budget or failed step is a failed trial.
include("refine_cloud_step.jl")
include("verified_cloud.jl")
function ir_trials(lit,root,pin,out,steps)
    inputs = sort!(unique(vcat(steps.-1,steps)))
    verify_cloud_inputs(root,pin,inputs)
    tables = replay_tables(lit,root)
    mkdir(out)
    file = joinpath(pkgdir(Titan),"src/hydro/ResidualAssembly.jl")
    Experiment.toml(joinpath(out,"trial.toml"),Dict("steps"=>steps,
        "prefix_sha256"=>Experiment.digest(pin),"assembly_sha256"=>Experiment.digest(file)))
    for k in steps
        refine_cloud_step(tables,root,joinpath(out,string(k)),k,[1];shells=true,
                          momentum_face=13,sensitivity_limit=8,save_stage=true)
    end
    verify_cloud_inputs(root,pin,inputs)
end
if abspath(PROGRAM_FILE)==(@__FILE__)
    ir_trials(ARGS[1:4]...,parse.(Int,ARGS[5:end]))
end
