# Test the stored internal TR state against integrations terminating
# exactly at that physical time. Probe small intervals from the initial
# instant directly, without adding sub-ulp times to the cloud clock.
include("ion_thermal.jl")

function at_gamma(x,cols,z,target,dt,N)
    y=merge(x,(interval=(GAMMA*dt/N,x.interval[2:3]...),))
    current=z
    for i in 1:N
        a=TR.attempt(y,cols,current,x.E,x.E;retry=true,target)
        if isnothing(a.bdf)
            return (;phase=isnothing(a.tr) ? "midpoint" : isnothing(a.history) ? "nonpositive" : "endpoint",
                      failed=i,T="",p="",mp="")
        end
        current=a.bdf.z
        if i==N
            result=a.bdf.result
            return (;phase="resolved",failed=0,T=result.T,p=result.pressure,mp=current[12])
        end
    end
end

function internal_scan(series,path)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    mkdir(path)
    for n in (279,292),k in 1:2
        x,cols,nn=ion_inputs(series,n,k;with_neutrons=true)
        z=TR.inventory(x.d,(nHm=0.,nH2p=0.))
        s=properties(x,cols,z,x.T,nn)
        target=(;s.energy,nn)
        for level in 0:2:80
            dt=ldexp(x.interval[1],-level)
            y=merge(x,(interval=(dt,x.interval[2:3]...),))
            a=TR.attempt(y,cols,z,x.E,x.E;target,retry=true)
            key=(;step=n,k,level,dt)
            if isnothing(a.history)
                reason=isnothing(a.tr) ? :midpoint : :nonpositive
                Experiment.append_row(joinpath(path,"failed.csv"),(;key...,reason))
                continue
            end
            gas=internal_thermo(x,cols,a.internal,target)
            Experiment.append_row(joinpath(path,"reconstruction.csv"),(;key...,gas...,
                mp=a.internal[12],Tmid=a.tr.result.T,Tend=isnothing(a.bdf) ? "" : a.bdf.result.T))
            for N in (1,8,16)
                ref=at_gamma(x,cols,z,target,dt,N)
                Experiment.append_row(joinpath(path,"direct.csv"),(;key...,N,ref...))
            end
        end
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && internal_scan(ARGS...)
