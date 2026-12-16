# Append the line predictor depth to the budget-restart arguments.
# Keep the two experiments in separate processes and restart contracts.
length(ARGS)==11 || error("Expected the LW restart inputs followed by 1 or 2")
const line_depth=parse(Int,pop!(ARGS))
line_depth in (1,2) || error("Expected one or two H₂ directions")
include("lw_budget_restart.jl")
include("h2_depth.jl")
use_two_directions() = line_depth==2
line_report_dir() = folder

function stage_source(root::String)
    depth_stage(invoke(stage_source,Tuple{Any},root)...)
end

function lw_budget_source(cfg::Titan.TitanConfig)
    @assert cfg.solver.h2_iteration===:secant
    Dict("depth"=>line_depth,"driver"=>Experiment.digest(@__FILE__),
         "predictor"=>Experiment.digest(joinpath(@__DIR__,"h2_depth.jl")))
end
