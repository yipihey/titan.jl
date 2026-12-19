# Record held H2 losses and stage states without changing any solver equation.
include("native_surface_window.jl")
include("held_line_rows.jl")

function capture(dir,before,stage,st,cfg,L,lines,res)
    Titan.save_checkpoint(joinpath(dir,"tr-only-$(st.step).h5"),stage,cfg)
    record_lines(dir,st,L,lines,res)
end

function run_window(lit,root,out,start,counts)
    refine_window(lit,root,out,start,start+1,32,counts;radiation_budget=true,observe_step=capture)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    observe_lines()
    Base.invokelatest(run_window,ARGS[1:3]...,parse(Int,ARGS[4]),parse.(Int,ARGS[5:end]))
end
