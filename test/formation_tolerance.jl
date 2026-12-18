# Same archived step and H2 stopping criterion in all four cells of the comparison.
include("formation_density.jl")
include("held_line_rows.jl")

function tolerance_config(name,base)
    @assert base.solver.newton_tol == 1e-6
    startswith(name,"tight_") || return base
    d = Titan.Config.config_to_dict(base)
    d["solver"]["newton_tol"] = 1e-7
    cfg = Titan.Config.config_from_dict(d)
    @assert isequal(Titan.Config.config_to_dict(cfg),d)
    @assert cfg.solver.newton_tol == 1e-7
    @assert cfg.solver.h2_coupling_tol == base.solver.h2_coupling_tol
    cfg
end

if abspath(PROGRAM_FILE)==@__FILE__
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    install_density()
    observe_lines()
    cases = (("control",false,1),("area",true,1),("tight_control",false,1),("tight_area",true,1))
    Base.invokelatest(replay_density,ARGS...,624;cases,settings=tolerance_config,capture=record_lines)
end
