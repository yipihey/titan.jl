# Couple the inventory residuals to the saved specific energy in a single
# shell. The far column and radiation are fixed. No checkpoint is updated.
include("compare_hydrogen_inventory.jl")
using StaticArrays, ForwardDiff
using Titan.FreeEnergyEOS: eos_nonlte_dens
using Titan.Constants: K_BOLTZ

function thermal(x,cols,ref,y,oscillator)
    T=y[5]
    b=similar(x.b,typeof(T))
    planck_group_fracs!(b,T,x.pt.ng,x.pt.edges_ev)
    r=HI.residual(merge(x,(;T,b)),cols,y,true)
    d=x.d
    u,pressure=eos_nonlte_dens(ref.rho,T,r.m,r.h,r.p,d.nHe,d.nHep,d.nHepp;
        nHm=r.ions.nHm,nH2p=r.ions.nH2p,nD=d.nD,nDp=d.nDp,nHD=d.nHD,n_n=ref.nn,
        cr_E_exc=r.cr.E_exc,cr_P_ub=r.cr.P_ub)
    # Compare the existing rotor energy with the derivative of the
    # kinetic oscillator sum. This does not correct nonideal screening.
    extra=oscillator ? T*ForwardDiff.derivative(t->log(Net.Zint_H2p(t)),T)-1 : zero(T)
    energy=u+r.ions.nH2p*K_BOLTZ*T*extra/ref.rho
    error=(energy-ref.u)*ref.rho/(d.nH_tot*K_BOLTZ*x.T)
    raw=SVector(r.raw...,error)
    defects=SVector(r.defects...,error)
    (;r...,raw,defects,T,pressure,energy,extra)
end

function energy_check(path,series)
    mkdir(path)
    target=readlines(joinpath(IONS,"equilibrium/targets.csv"))[2:end]
    cols=zeros(3)
    replay(series) do n,k,x,trace
        n>=279 || return
        d=x.d
        k==100 && fill!(cols,0.)
        h=cols[1]
        cols .+= x.interval[3] .* (d.nH,d.nHe,d.nHep)
        k<=13 || return
        values=split(target[100*(n-279)+k],',')
        @assert (n,k)==Tuple(parse.(Int,values[1:2]))
        rho,u,p,nn=parse.(Float64,values[[5,6,7,19]])
        @assert parse(Float64,values[4])==x.T && parse(Float64,values[8])==d.nH_tot
        ref=(;rho,u,p,nn)
        columns=(h,cols[2],cols[3])
        fixed=HI.solve(x,columns)
        for oscillator in (false,true)
            f(y)=thermal(x,columns,ref,y,oscillator)
            y=SVector(fixed.h,fixed.e,fixed.m,fixed.p,x.T)
            try
                r=MI.invert(f,y,64eps())
                @assert r.pressure>0 && maximum(abs,r.defects)<=64eps()
                row=(;step=n,k,oscillator,T0=x.T,p0=p,u0=u,r.T,r.pressure,r.energy,
                     r.h,r.e,r.m,r.p,hm=r.ions.nHm,mp=r.ions.nH2p,r.extra,r.iter,err=maximum(abs,r.defects))
                Experiment.append_row(joinpath(path,"results.csv"),row)
            catch ex
                if ex isa MI.NoConvergence
                    Experiment.append_row(joinpath(path,"failures.csv"),(;step=n,k,oscillator,ex.reason,ex.error))
                else
                    @error "Energy response" n k oscillator
                    rethrow()
                end
            end
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    energy_check(ARGS...)
end
