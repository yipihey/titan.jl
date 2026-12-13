# Run only in a fresh diagnostic process. Insert observations at both
# successful nonlinear exits of the historical solver. The instrumented
# method exists only in memory. No edits to a solver checkout or run.
include("refine_cloud_step.jl")

function observe_exits(out)
    src = joinpath(pkgdir(Titan),"src","solver","NewtonKrylov.jl")
    Experiment.digest(src) == "3a987f951d67f656b17d4dee1de6ae69c6160fe6670a424b0f691d7458520d6d" ||
        error("Expected the Run 36 Newton solver")
    code = read(src,String)
    body = code[first(findfirst("function newton_solve!",code)):prevind(code,first(findfirst("include(\"JacobianChecks.jl\")",code)))]
    function record(kind, residual, bound)
        """
        let
            values = [abs(nk.R0[i]) * w_row[i] / (row_mer[i] > 0 ? row_mer[i] : 1) for i in 1:n]
            peak, j = findmax(values)
            block, equation = divrem(j-1, L.neqn)
            Main.Experiment.append_row($(repr(abspath(out))),
                (;dt,theta=θ,it,ncauchy,exit=:$kind,initial_residual=trueres,
                  tested_residual=$residual,limit=$bound,peak,block=block+1,
                  equation=equation+1,temperature_row=L.it,speed_row=L.iw,
                  raw=nk.R0[j],scale=row_mer[j],weight=w_row[j]))
        end
        """
    end
    for (line, report) in (("return (converged = true, niters = it, dmax = min(",
                             record("no_descent","trueres","max(0.5*tol,1.0e-10)")),
                            ("return (converged = true, niters = it, dmax = (qs_conv",
                             record("accepted","tr_f","tr_cap")))
        count(line,body)==1 || error("Unexpected convergence path")
        body = replace(body,line=>report*line)
    end
    Base.include_string(Titan.NewtonKrylov,body,src)
end

if abspath(PROGRAM_FILE) == @__FILE__
    tables,run,out,step = ARGS
    ispath(out) && error("Expected a new analysis directory")
    exits = joinpath(out,"exits.csv")
    observe_exits(exits)
    # The enclosing top-level conditional still sees the original method.
    Base.invokelatest(refine_cloud_step,Experiment.H2Inputs.load(tables),run,out,parse(Int,step),[1])
    isfile(exits) && countlines(exits) >= 3 || error("Missing TR-BDF2 exits")
end
