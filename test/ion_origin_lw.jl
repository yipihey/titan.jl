# Compare identical physical intervals without changing the iteration path
# until the existing weak-LW stopping rule actually permits an early exit.
include("ion_origin.jl")

function test_interval(a,out,dt,allowance;exposure=0.)
    state=a.balanced
    @assert isfinite(dt) && dt>0 && isfinite(exposure) && exposure>=0
    pt=a.base.cells[1].pt
    @assert pt.g_lw==3
    added=exposure/Exchange.lw_exposure(pt,dt)
    if exposure>0
        E=copy(state.E)
        E[pt.g_lw,:].+=added
        state=merge(state,(;E))
    end
    save_initial(out,a.base,state)
    Experiment.append_row(joinpath(out,"input.csv"),(;dt,allowance,exposure,added))
    n=length(state.gas)
    key=(n=0,i=1,N=1,dt=dt)
    try
        timing=@timed moving_attempt(out,key,a.base,state,Lines.H2Coupling(a.data,n),
                                      a.cfg,zeros(n);allowance)
        s=first(timing.value)
        println((;dt,exposure,allowance,T=s.gas[1].T,u=s.u[2],seconds=timing.time,bytes=timing.bytes))
    catch e
        e isa Moving.NoDescent || rethrow()
        Experiment.append_row(joinpath(out,"failure.csv"),(;key...,e.reason,
                row=e.index[1],k=e.index[2],e.score))
        println((;dt,exposure,allowance,e.reason,e.index,e.score))
    end
    flush(stdout)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==3 || error("Expected ORIGINAL TABLES NEW_OUT")
    a=origin_seed(ARGS[1],ARGS[2])
    mkdir(ARGS[3])
    # Use the same sequence of proposals as a sequence of startup retries.
    rate=IonClock.mechanical_rate(a.base,a.balanced)
    proposed=IonClock.propose(IonClock.initial,rate.peak,a.contract["limit"],floatmax())
    for halves in 3:9
        test_interval(a,joinpath(ARGS[3],"half-$halves"),proposed/2^halves,a.cfg.solver.h2_coupling_tol)
    end
    for (name,allowance) in (("strict",0.),("guarded",a.cfg.solver.h2_coupling_tol))
        test_interval(a,joinpath(ARGS[3],name),a.dt,allowance;exposure=0.1)
    end
end
