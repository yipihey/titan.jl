# Run only in a fresh process. The two-sided interface and joint
# preconditioner replace methods in this process for the offline trial.
include("native_surface_window.jl")
include("../scripts/cloud_gas_rows.jl")
include("install_ir_interface.jl")
include("ir_interface_factor.jl")

function record_ir_trial(dir,before,stage,st,cfg,L,lines,res)
    Titan.save_checkpoint(joinpath(dir,"tr-only-$(st.step).h5"),stage,cfg)
    @assert !isempty(factor_probes)
    for build in factor_probes
        Experiment.append_row(joinpath(dir,"factors.csv"),(;step=st.step,build...))
    end
    empty!(factor_probes)
end

install_interface()
install_factor()
finish=parse(Int,ARGS[4])
Base.invokelatest(refine_window,ARGS[1:3]...,finish-1,finish,32,parse.(Int,ARGS[5:end]);
                  control=false,radiation_budget=true,observe_step=record_ir_trial)
