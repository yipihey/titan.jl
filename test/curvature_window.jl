# At a change in the leading time-error term, a smaller current error
# need not warrant a large increase in dt. An offline controller trial
# uses the larger of the last two curvature estimates, err/dt².
using Titan
using Titan.Trbdf2: H2Coupling
using Titan.EnergyLedger: check_trbdf2_energy
using LinearAlgebra: BLAS
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include("../scripts/replay_tables.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_refinement.jl")
include("../scripts/cloud_window_steps.jl")
include("lw_error_terms.jl")

function curvature_cap(a,b)
    @assert a.step+1==b.step && a.r==b.r && a.dt>0 && b.dt>0
    e,f = a.ctrl.err_prev,b.ctrl.err_prev
    @assert min(e,f)>0
    # Existing controller safety factor. Never increase its proposal.
    0.9*min(a.dt/sqrt(e),b.dt/sqrt(f))
end

function replay_cap(lit,root,out,start,stop)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1 && stop>start
    cfg = Titan.load_config(joinpath(root,"config.toml"))
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    load(i) = archived_cloud_state(root,cfg,i)
    a,s = load(start-1),load(start)
    goal = _clock(load(stop))
    mkdir(out)
    initial_cap = curvature_cap(a,s)
    @assert cfg.solver.dt_min <= initial_cap < s.dt_next
    next_cap(prev,stage,current,result) = curvature_cap(prev,current)
    advance_window(lit,root,out,s,cfg,bc,[goal],i->false;
                   initial_cap,next_cap,balanced=true)
    @assert _clock(s)==goal
    for row in history
        Experiment.append_row(joinpath(out,"errors.csv"),row)
    end
end

install_error_trace()
Base.invokelatest(replay_cap,ARGS[1:3]...,parse.(Int,ARGS[4:5])...)
