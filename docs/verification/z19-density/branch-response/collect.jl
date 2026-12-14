# Use one process per solver revision to amortize compilation of the residual.
# Only archived states are read. No time steps or checkpoints are generated.
include("../../../../scripts/branch_capacity.jl")

function study(label,root,pin,steps,zones,interval;replay=nothing)
    out = mkdir(joinpath(ENV["OUT"],label))
    args = (ENV["TABLES"],root,pin)
    println("Checking $label")
    @time compare54(args...,joinpath(out,"raw"),steps;replay)
    @time forced_history(args...,joinpath(out,"capacity"),zones,interval;replay)
end

include("histories.jl")
histories(study,only(ARGS),ENV["OUT"])
