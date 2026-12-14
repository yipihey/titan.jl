# Compute all three histories from a single set of prescribed material
# coefficients and the same input angular distribution.
include("../scripts/ir_history_fit.jl")

lit,root,pin,window,dir = ARGS
mkdir(dir)
cases = ((joinpath(dir,"constant.csv"),b->Rays.advance!),
         (joinpath(dir,"shape.csv"),shaped),
         (joinpath(dir,"fit.csv"),b->(args...)->fit_sweep!(args...,b)))
prescribed_cases(lit,root,pin,window,259,33,cases)
read(joinpath(dir,"constant.csv"))==read(joinpath(window,"angular","frozen.csv")) ||
    error("Reference angular history changed")
