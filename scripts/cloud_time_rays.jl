# Keep archived solver checkouts usable as replay projects.
import Titan
if isdefined(Titan, :TimeRays)
    const CloudTimeRays = Titan.TimeRays
else
    using Titan: BezierVEF, MeshMotion, State
    include("../src/radiation/TimeRays.jl")
    const CloudTimeRays = TimeRays
end
