# Replay with the pinned exchange solver. Only substitute the treatment
# of the previous intensity on the half chord. Keep the flux matching,
# history update, gas equations, acceptance checks and controller intact.
module HistoryTrial
using Titan
import Titan.TimeRays as Rays
include("../scripts/ir_profile.jl")

function install(method)
    @assert method in ("shape","fit")
    path = joinpath(pkgdir(Titan),"src","hydro","ResidualAssembly.jl")
    @assert Main.Experiment.digest(path)=="fec71132b27e1c045e33c4283cbfca4f8a4428c3e23863198ecca2c68fab03f7"
    src = read(path,String)
    body = src[first(findfirst("function _ir_advance!",src)):first(findfirst("# Only the history",src))-1]
    old = "TimeRays.advance!(out,old,grid,χ,emit,h,0.;exits)"
    @assert count(old,body)==1
    fit = method=="fit" ? "Main.HistoryTrial.inferred_emission" : "nothing"
    code = "Main.HistoryTrial.shaped_sweep!(out,old,grid,χ,emit,h,0.,bath,$fit;exits)"
    Base.include_string(Titan.Residuals,replace(body,old=>code),path)
end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    include("cloud_retry_window.jl")
    HistoryTrial.install(ARGS[1])
    instrument(false)
    Base.invokelatest(retry_window,ARGS[2:4]...,194,196,"matched","half","quarter")
end
