# Free propagation from one checkpoint at the recorded durations.
# Only dt is read from subsequent checkpoints. No state is replaced.
include("ion_lw_sweep.jl")

function window(root,tables,run,out,first,last)
    a=origin_seed(root,tables)
    a.contract["driver"]["ion_chemical_clock"]=Experiment.digest(joinpath(@__DIR__,"ion_chemical_clock.jl"))
    a.contract["limit"]=.01
    allowance=a.cfg.solver.h2_coupling_tol
    a.contract["allowance"]=allowance
    readpoint(n)=IonCheckpoint.read_checkpoint(joinpath(run,"step-$n","checkpoint"),a.contract)
    prior=readpoint(first-1)
    @assert first<=last && prior.mass==a.base.mass && prior.start==first-1
    mkdir(out)
    Experiment.toml(joinpath(out,"parent.toml"),Dict("first"=>first,"last"=>last,
        "sha256"=>Experiment.digest(joinpath(run,"step-$(first-1)","checkpoint","state.toml")),
        "predictor"=>Experiment.digest(joinpath(@__DIR__,"ion_lw_sweep.jl")),
        "window"=>Experiment.digest(@__FILE__)))
    function evolve(n,dt,state,held,lines,folder)
        pass=0
        function solve(base,old,step;kwargs...)
            pass+=1
            predict(base,old,step,joinpath(folder,"sweep.csv"),pass;kwargs...)
        end
        moving_attempt(folder,(n=n-1,i=1,N=1,dt=dt),a.base,state,lines,a.cfg,held;allowance,solve)
    end
    fresh()=Lines.H2Coupling(a.data,length(a.base.mass))
    # Reproduce the archived bright pulse, with no illumination after t=0.
    pt=a.base.cells[1].pt
    E=copy(a.balanced.E)
    E[pt.g_lw,:].+=.1/Exchange.lw_exposure(pt,a.dt)
    pulse=merge(a.balanced,(;E))
    folder=joinpath(out,"bright")
    save_initial(folder,a.base,pulse)
    evolve(1,a.dt,pulse,zeros(length(a.base.mass)),fresh(),folder)
    state,held=prior.state,prior.held
    lines=fresh()
    for n in first:last
        folder=joinpath(out,"step-$n")
        mkdir(folder)
        state,held=evolve(n,readpoint(n).dt,state,held,lines,folder)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==6 || error("Expected ORIGINAL TABLES VERIFIED_RUN OUTPUT FIRST LAST")
    window(ARGS[1:4]...,parse.(Int,ARGS[5:6])...)
end
