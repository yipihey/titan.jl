# Numerical experiment only. Prescribed material, no solver overrides.
include("cloud_ir_stationarity.jl")
include("ir_profile.jl")

shaped(bath) = (args...)->shaped_sweep!(args...,bath)

if abspath(PROGRAM_FILE)==(@__FILE__)
    prescribed(ARGS[1:5]...,parse.(Int,ARGS[6:end])...;make_sweep=shaped)
end
