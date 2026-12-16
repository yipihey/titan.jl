# Use the hydrodynamic solver's arithmetic midpoint T and p with the
# same local chemical balances. The internal energy constraint applies
# at the reconstructed state. This is a single-step comparison only.
include("ion_thermal.jl")
function arithmetic(x,cols,z,target)
    prior=TR.ion_pair(z)
    a=TR.attempt(x,cols,z,x.E,x.E;target,retry=true)
    @assert !isnothing(a.history)
    tr=a.tr
    function f(y)
        T=(x.T+y[11])/2
        r=Cell.residual(Cell.at_temperature(tr.trial,T),cols,prior,y[SVector{10}(1:10)];both_endpoints=true)
        mid=TR.inventory(r.d,r.ions)
        internal=mid+(mid-z)
        all(v->0<v<Inf,internal) || throw(MI.InvalidKineticScale())
        thermal=properties(x,cols,internal,y[11],target.nn)
        defect=(thermal.energy-target.energy)*x.rho/(r.d.nH_tot*K_BOLTZ*x.T)
        (;r...,T,internal,thermal,Tgamma=y[11],raw=SVector(r.raw...,defect),defects=SVector(r.defects...,defect))
    end
    guess=internal_thermo(x,cols,a.internal,target)
    r=MI.invert(f,SVector(Cell.densities(tr.result.d)...,guess.T),64eps();polish=true)
    hist=TR._cb.(r.internal,z)
    bdf=TR.stage(x,cols,hist,r.internal,TR.C2*x.interval[1],x.E,64eps();retry_from=z,target)
    (;r,bdf,old=a)
end

function midpoint_test(series,path)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    mkdir(path)
    for step in 279:292, k in 1:2
        x,cols,nn=ion_inputs(series,step,k;with_neutrons=true)
        z=TR.inventory(x.d,(nHm=0.,nH2p=0.))
        start=properties(x,cols,z,x.T,nn)
        a=arithmetic(x,cols,z,(;nn,start.energy))
        r=a.r
        tr=a.old.tr
        part=(trial=Cell.at_temperature(tr.trial,r.T),prior=tr.prior,result=r,z=TR.inventory(r.d,r.ions))
        key=(;step,k)
        stage_record(path,key,:midpoint,part)
        stage_record(path,key,:endpoint,a.bdf)
        internal=r.internal
        Experiment.append_row(joinpath(path,"internal.csv"),(;key...,r.Tgamma,r.thermal.energy,
            r.thermal.pressure,NamedTuple{TR.SPECIES}(Tuple(internal))...))
        result=a.bdf.result
        Experiment.append_row(joinpath(path,"pressures.csv"),(;key...,T0=x.T,p0=start.pressure,
            Tmid=r.T,pmid=(start.pressure+r.thermal.pressure)/2,Tend=result.T,pend=result.pressure))
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && midpoint_test(ARGS...)
