# Local response with gas energy held fixed throughout both chemical
# stages. No radiation energy, hydrodynamic work or material transport.
include("ion_adaptive.jl")

function properties(x,cols,z,T,nn;neutral_reference=false)
    Cell.thermo(merge(x,(;T)),cols,TR.material(x.d,z),TR.ion_pair(z),nn;neutral_reference)
end

# Check that an independent positive T exists at the reconstructed
# internal composition. This state is distinct from the rate midpoint.
# Use the same factor-two search window as check_ion_pressure.jl.
function internal_thermo(x,cols,z,target;neutral_reference=false)
    f(T)=properties(x,cols,z,T,target.nn;neutral_reference)
    lo,hi=x.T/2,2x.T
    left,right=f(lo),f(hi)
    @assert left.energy<target.energy<right.energy
    while nextfloat(lo)<hi
        mid=(lo+hi)/2
        gas=f(mid)
        if gas.energy<target.energy
            lo,left=mid,gas
        else
            hi,right=mid,gas
        end
    end
    T,g=target.energy-left.energy<right.energy-target.energy ? (lo,left) : (hi,right)
    @assert g.pressure>0
    (;T,g.energy,g.pressure,lower=left.energy,upper=right.energy)
end

function record_energy(path,key,x,cols,target,offset,width,a)
    label=(;key...,offset,width)
    for (phase,part) in ((:midpoint,a.tr),(:endpoint,a.bdf))
        (;T,energy,pressure)=part.result
        g=properties(x,cols,part.z,T,target.nn)
        @assert (energy,pressure)==(g.energy,g.pressure) && pressure>0
        stage_record(path,(;label...,T,energy,pressure,rates(T,part)...),phase,part)
    end
    gas=internal_thermo(x,cols,a.internal,target)
    Experiment.append_row(joinpath(path,"internal.csv"),(;label...,gas...,
        NamedTuple{TR.SPECIES}(Tuple(a.internal))...))
end

function fixed_energy(path,series,n,k,hot;check_internal=false)
    x,cols,nn=ion_inputs(series,n,k;with_neutrons=true)
    d=x.d
    z=hot ? TR.inventory(d,(nHm=0.,nH2p=0.)) : steady_ion_inventory(x)
    initial=properties(x,cols,z,x.T,nn)
    target=(;initial.energy,nn)
    Experiment.append_row(joinpath(path,"start.csv"),(;step=n,k,x.T,x.rho,nn,initial...,
        dt=x.interval[1],d.nH_tot,d.nD_tot,d.nHe_tot,NamedTuple{TR.SPECIES}(Tuple(z))...))
    for tolerance in (check_internal ? (1.e-4,1.e-6) : (nothing,1.e-4,1.e-6))
        key=(;step=n,k,mode=string(tolerance))
        record=(t,w,a)->record_energy(path,key,x,cols,target,t,w,a)
        r=LS.advance(x,cols,z;tolerance,maxdepth=80,record,target,check_internal)
        (;attempts,failed,inaccurate,accepted,deepest)=r.work
        Experiment.append_row(joinpath(path,"work.csv"),(;key...,attempts,failed,inaccurate,accepted,deepest))
    end
end

function study_energy(series,path;check_internal=false)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    mkdir(path)
    for n in (check_internal ? (279,292) : 279:292),k in 1:2
        fixed_energy(path,series,n,k,true;check_internal)
    end
    for (n,k) in ((234,1),(242,22),(246,22),(238,27),(281,23))
        fixed_energy(path,series,n,k,false;check_internal)
    end
end
if abspath(PROGRAM_FILE)==(@__FILE__)
    check_internal=first(ARGS)=="--internal"
    check_internal && popfirst!(ARGS)
    study_energy(ARGS...;check_internal)
end
