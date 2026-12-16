# Offline two-direction H₂ predictor. The transfer, final unmixed
# verification, timestepper and budgets remain those of the pinned code.
include("cloud_line_window.jl")
include("cloud_gas_rows.jl")
using LinearAlgebra: BLAS

include("h2_depth.jl")
use_two_directions() = accelerate[]
line_report_dir() = dirname(steps_file[])

function install_depth(root)
    file,body = depth_stage(stage_source(root)...)
    Base.include_string(Titan.Trbdf2,body,file)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==6 || error("Expected TABLES RUN PIN OUT ANCHOR STOP")
    Threads.nthreads()==BLAS.get_num_threads()==1 || error("Use one thread")
    load_config(joinpath(ARGS[2],"config.toml")).solver.h2_iteration===:secant ||
        error("Expected a secant archive")
    install_depth(ARGS[2])
    Base.invokelatest(line_window,ARGS[1:4]...,parse.(Int,ARGS[5:6])...)
end
