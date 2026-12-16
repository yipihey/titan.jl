include("finite_ion_pulse.jl")
include("../scripts/lw_shell_mean.jl")

function pulse_columns(out)
    mkdir(out)
    for (name,cell) in (("full",+),("mid",(outer,width)->outer+width/2),
                        ("mean",LWShellMean.Column))
        illumination(joinpath(out,name),(args...)->trace_step(args...;column=cell))
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && pulse_columns(only(ARGS))
