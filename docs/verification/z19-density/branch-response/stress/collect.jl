include("../../../../../scripts/cloud_buoyancy.jl")
include("../histories.jl")
function collect_stress(label,root,pin,steps,zones,interval;replay=nothing)
    @time stress_history(ENV["TABLES"],root,pin,steps,joinpath(ENV["OUT"],label);replay)
end
histories(collect_stress,only(ARGS),ENV["OUT"])
