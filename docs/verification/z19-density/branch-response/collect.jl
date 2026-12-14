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

d = "docs/verification/z19-density"
f = joinpath(d,"nested199/pulse")
if only(ARGS)=="red"
    study("red",ENV["RED"],"docs/verification/continuum/angular/continued/prefix.sha256",
          27:41,[119,120],27:41)
elseif only(ARGS)=="z19"
    study("fine",ENV["FINE"],joinpath(d,"ir-response/fine/prefix.sha256"),
          [0;23;34;43;49:106],[137,138,139],49:106)
    study("short",ENV["FINE"],joinpath(f,"pin/prefix.sha256"),
          35:115,[113,114,115],35:115;
          replay=(ENV["TRIAL"],joinpath(f,"matched/longer/cold/replay.sha256")))
    study("dense",ENV["RUN"],joinpath(ENV["OUT"],"57.sha256"),
          [0;23;34;41;42;43;49;54;60;70;100;120;160;180;200;210:240;260],
          [1,2,16,17],210:240)
else
    error("Expected red or z19")
end
