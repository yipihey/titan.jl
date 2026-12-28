# One process per path. Leave the archived solver and configuration untouched.
include("../replay.jl")
import Titan.Trbdf2: _peak
const optical_factor = Dict("reference"=>1., "trial"=>4., "intermediate"=>2., "fine"=>0.5)[ARGS[4]]
function _peak(old,family::Symbol,k,component,value,weight,scale,before,mid,after)
    factor = family===:E && component==2 ? optical_factor : 1.
    invoke(_peak,Tuple{Vararg{Any,10}},old,family,k,component,value/factor,weight/factor,
           scale,before,mid,after)
end
run_pulse(ARGS[1:3]...,ARGS[4]=="reference" ? "reference" : "trial";
          first_step=4777,last_step=4812,target=136594537194000.)
