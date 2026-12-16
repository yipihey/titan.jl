# Fixed-duration refinement of the first accepted strict z=19 interval.
include("ion_origin.jl")

function sequence(a,out,N,guarded;prior=nothing)
    rate=IonClock.mechanical_rate(a.base,a.balanced)
    # The first accepted startup interval followed eight bisections.
    duration=IonClock.propose(IonClock.initial,rate.peak,a.contract["limit"],floatmax())/2^8
    dt=duration/N
    allowance=guarded ? a.cfg.solver.h2_coupling_tol : 0.
    contract=deepcopy(a.contract)
    contract["driver"]["ion_origin_pair"]=Experiment.digest(@__FILE__)
    contract["allowance"]=allowance
    contract["duration"]=duration
    contract["parts"]=N
    n=length(a.base.mass)
    state,held,start=a.balanced,zeros(n),0
    lines=Lines.H2Coupling(a.data,n)
    if prior!==nothing
        point=IonCheckpoint.read_checkpoint(prior,contract)
        @assert point.mass==a.base.mass && point.dt==dt && 0<point.start<N
        (;state,held,start)=point
    end
    mkdir(out)
    for i in start+1:N
        trial=joinpath(out,"attempt")
        i==1 ? save_initial(trial,a.base,state) : mkdir(trial)
        key=(n=0,i=i,N=N,dt=dt)
        try
            state,held=moving_attempt(trial,key,a.base,state,lines,a.cfg,held;allowance)
        catch e
            e isa Moving.NoDescent || rethrow()
            Experiment.append_row(joinpath(trial,"failure.csv"),(;key...,e.reason,
                row=e.index[1],k=e.index[2],e.score))
            mv(trial,joinpath(out,"failed-$i"))
            println((;guarded,i,N,e.reason,e.index,e.score))
            return
        end
        point=(;state,held,start=i,dt,mass=a.base.mass)
        path=joinpath(trial,"checkpoint")
        IonCheckpoint.write_checkpoint(path,contract,point)
        @assert isequal(point,IonCheckpoint.read_checkpoint(path,contract))
        mv(trial,joinpath(out,"step-$i"))
        println((;guarded,i,N,T=state.gas[1].T))
        flush(stdout)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS) in (3,6) || error("Expected ORIGINAL TABLES NEW_OUT [PARTS GUARDED PRIOR]")
    a=origin_seed(ARGS[1],ARGS[2])
    if length(ARGS)==3
        mkdir(ARGS[3])
        for N in (2,4), guarded in (true,false)
            name=guarded ? "guarded" : "strict"
            sequence(a,joinpath(ARGS[3],"$name-$N"),N,guarded)
        end
    else
        sequence(a,ARGS[3],parse(Int,ARGS[4]),parse(Bool,ARGS[5]);prior=ARGS[6])
    end
end
