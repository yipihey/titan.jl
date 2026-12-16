# Compare two ways to close the neutral and charged HD cycles in the
# isolated finite-inventory verification solver. Never load in Titan runs.
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use an isolated process")
include("ion_thermal.jl")
using Titan.Constants: D0_H2_ERG, D0_HD_ERG

# Equilibrium quotient required by the native H2 and HD associations.
# Leave D + H+ <-> D+ + H unchanged. This does not enforce equilibrium
# in either population or reconcile the EOS partition functions.
ratio_hd(T)=exp((D0_HD_ERG-D0_H2_ERG)/(K_BOLTZ*T))
ion_ratio(T)=ratio_hd(T)*Net.hd_k51(T)/Net.hd_k50(T)

const policy=Symbol(ARGS[1])
if policy==:keep_forward
    Net.hd_k55(T::Real)=Net.hd_k54(T)/ratio_hd(T)
    Net.hd_k53(T::Real)=Net.hd_k52(T)/ion_ratio(T)
elseif policy==:keep_reverse
    Net.hd_k54(T::Real)=Net.hd_k55(T)*ratio_hd(T)
    Net.hd_k52(T::Real)=Net.hd_k53(T)*ion_ratio(T)
elseif policy!=:native
    error("Unknown HD pair comparison")
end

function quotient(T)
    k50,k51,k52,k53,k54,k55=map(f->f(T),
        (Net.hd_k50,Net.hd_k51,Net.hd_k52,Net.hd_k53,Net.hd_k54,Net.hd_k55))
    @assert all(>(0.),(k50,k51,k52,k53,k54,k55))
    (;T,k50,k51,k52,k53,k54,k55,association=ratio_hd(T),
      neutral=k54/k55,charged=k50*k52/(k51*k53))
end

function probe(dir,series,n,k)
    x,cols,nn=ion_inputs(series,n,k;with_neutrons=true)
    z=TR.inventory(x.d,(nHm=0.,nH2p=0.))
    old=properties(x,cols,z,x.T,nn)
    target=(;old.energy,nn)
    dt=x.interval[1]
    key=(;step=n,shell=k,dt)
    Experiment.append_row(joinpath(dir,"initial.csv"),(;key...,quotient(x.T)...,
        x.rho,old.energy,old.pressure,NamedTuple{TR.SPECIES}(Tuple(z))...))
    for N in (1,2,4)
        state=z
        y=x
        for i in 1:N
            part=TR.stage(y,cols,state,state,dt/N,x.E,64eps();retry_from=state,target)
            state=part.z
            (;result,trial)=part
            (;T,d,pressure,energy)=result
            @assert all(v->0<v<Inf,state) && pressure>0
            Cell.validate(merge(trial,(;d)),cols,TR.ion_pair(state),64eps())
            @assert properties(x,cols,state,T,nn)==(;energy,pressure)
            check=flux_error(trial,part.prior,result)
            fr,nx=Net._hd_exchange(T,d.nD,d.nDp,d.nHD,d.nH,d.nHp,d.nH2)
            Experiment.append_row(joinpath(dir,"stages.csv"),(;key...,N,i,quotient(T)...,
                energy,pressure,defect=maximum(abs,result.defects),result.iter,part.retried,
                check...,fr,nx,NamedTuple{TR.SPECIES}(Tuple(state))...))
            y=Cell.at_temperature(x,T)
        end
    end
end

function trial_hd(dir,series)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    mkdir(dir)
    for n in 292:303, k in (1,2,13,14,15,16)
        probe(dir,series,n,k)
    end
end
trial_hd(ARGS[3],ARGS[2])
