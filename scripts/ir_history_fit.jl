# Alternative numerical reconstruction on the same angular mesh.
include("ir_history_shape.jl")

fit_sweep!(out,old,g,χ,q,h,boundary,bath=0.) =
    shaped_sweep!(out,old,g,χ,q,h,boundary,bath,inferred_emission)

comparison_sweeps() = ((:constant,Rays.advance!),(:shape,shaped(0.)),(:fit,fit_sweep!))

if abspath(PROGRAM_FILE)==(@__FILE__)
    prescribed(ARGS[1:5]...,parse.(Int,ARGS[6:end])...;
               make_sweep=bath->(args...)->fit_sweep!(args...,bath))
end
