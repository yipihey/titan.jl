# Compare the complete deserialized state including the timestep controller
# and angular fields. Different HDF5 creation times need not match.
using Titan, HDF5, TOML
include("../scripts/experiment.jl")
include("../scripts/stream_checkpoint.jl")

function compare_states(control,trial)
    extra="reuse_frozen_ir.jl"
    for k in 231:234
        input=joinpath(control,"checkpoint-$k","stream.h5")
        config=TOML.parse(h5read(input,"contract"))
        a=native_trial(control,k,config)
        @assert !haskey(config["methods"],extra)
        config["methods"][extra]=Experiment.digest(joinpath(@__DIR__,"..","scripts",extra))
        b=native_trial(trial,k,config)
        @assert a.cfg==b.cfg && isequal(a.st,b.st)
        @assert keys(a.data)==keys(b.data)
        for key in setdiff(keys(a.data),("contract","native"))
            @assert isequal(a.data[key],b.data[key])
        end
        println("Matched step ",k," including controller and angular state")
    end
end

compare_states(ARGS...)
