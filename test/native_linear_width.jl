# Single-step experiment. The input proposal, all physics and tolerances
# are fixed. Change only the dimension of the unrestarted Krylov solve.
using Titan
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include("../scripts/cloud_gas_rows.jl")
include("../scripts/verified_cloud.jl")

function instrument(root)
    file,body = source_function(root,"solver/GMRES.jl","gmres_solve!";
        supported=("e57bea8c4a64eae64d7d915761609d9ce15819387f89326cc7ffa9d5466de3d2",))
    marker = "if relres <= rtol || hn == 0.0"
    @assert count(marker,body)==1
    # Record the 40-dimensional residual as well as the final one.
    event = """
    if k==40 || k==maxit || relres<=rtol || hn==0.0
        Main.record(nk.gmres_total,dt,θ,k,relres,rtol,β)
    end
    """
    Base.include_string(Titan.NewtonKrylov,replace(body,marker=>event*marker),file)
end

const results = NamedTuple[]
function record(total,dt,theta,k,relres,rtol,beta)
    row = (;total,dt,theta,k,relres,rtol,beta)
    push!(results,row)
    println(row)
    flush(stdout)
end

function trial(root,lit,pin,out,step,width)
    step,width = parse.(Int,(step,width))
    verify_cloud_inputs(root,pin,step-1,step)
    _,base,bc = Experiment.restore(root;exact_runtime=true)
    s = archived_cloud_state(root,base,step-1)
    base.solver.gmres_max_iter==40 && width>=40 || error("Expected 40-vector control")
    d = Titan.Config.config_to_dict(base)
    d["solver"]["gmres_max_iter"] = width
    cfg = Titan.Config.config_from_dict(d)
    tables = Experiment.H2Inputs.load(lit)
    Experiment.CIAInputs.prepare(lit,cfg,tables)
    lines = Experiment.H2Coupling(tables,s.nz)
    prob = (;st=s,cfg,bc)
    mkdir(out)
    mkdir(joinpath(out,"ck"))
    Experiment.initialize(out,prob)
    Experiment.run(out,prob,1,5400.,1,1,3.15576e14;lines)
    for row in results
        Experiment.append_row(joinpath(out,"linear.csv"),row)
    end
    verify_cloud_inputs(root,pin,step-1,step)
end

instrument(ARGS[1])
Base.invokelatest(trial,ARGS...)
