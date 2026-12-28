# Isolate the first-iteration stopping rule from f9823f8d on archived f441d875.
using Titan
function install()
    file = joinpath(dirname(pathof(Titan)), "solver", "NewtonKrylov.jl")
    source = read(file,String)
    body = split(split(source,"function newton_solve!(")[2],"include(\"JacobianChecks.jl\")")[1]
    body = "function newton_solve!(" * body
    for (old,new) in (
        "if step_conv || qs_conv || res_conv" => """
        fast = !is_rescue_step && it == 1 && α_acc == 1.0 &&
               dmax_acc <= min(1.0e-3,50*tol) && merit1_acc <= min(0.02*tol,1.0e-8)
        if step_conv || qs_conv || fast || res_conv""",
        "if tr_f <= tr_cap" => """
        if fast && !step_conv
            tr_cap = min(0.02*tol,1.0e-8)
        end
        if tr_f <= tr_cap""",
        "if step_conv && cfg.solver.correct_thermal_groups" => """
        if fast && !step_conv
            println("first exit ", (;dmax_acc,tr_f,tol))
        end
        if step_conv && cfg.solver.correct_thermal_groups""")
        @assert count(old,body)==1
        body = replace(body,old=>new)
    end
    Base.include_string(Titan.NewtonKrylov,body,file)
end
install()
include("../compare.jl")
