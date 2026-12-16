# Local conservation audit with explicit history of the two molecular ions.
include("compare_hydrogen_inventory.jl")
include("molecular_fluxes.jl")
include("ion_affinities.jl")
include(joinpath(dirname(Base.active_project()),"scripts/primordial_cell.jl"))
import .PrimordialCell as Cell
using StaticArrays, ForwardDiff
using Titan.FreeEnergyEOS: eos_nonlte_dens
using Titan.Constants: K_BOLTZ

function flux_error(x,prior,r,equilibrium=Net.equilibrium_constants;column=+)
    d=r.d
    a=(;h=d.nH,e=d.ne,m=d.nH2,r.ions)
    balances(merge(x,(;d)),a;history=(;x.d,ions=prior,r.atomic,r.gross),equilibrium,column)
end

function thermal_stage(x,cols,prior,ref,y,excitation,equilibrium=Net.equilibrium_constants)
    T=y[11]
    b=similar(x.b,typeof(T))
    planck_group_fracs!(b,T,x.pt.ng,x.pt.edges_ev)
    r=Cell.residual(merge(x,(;T,b)),cols,prior,y[SVector{10}(1:10)],equilibrium)
    d=r.d
    u,pressure=eos_nonlte_dens(x.rho,T,d.nH2,d.nH,d.nHp,d.nHe,d.nHep,d.nHepp;
        nHm=r.ions.nHm,nH2p=r.ions.nH2p,nD=d.nD,nDp=d.nDp,nHD=d.nHD,n_n=ref.nn,
        cr_E_exc=r.excitation,cr_P_ub=r.unbounding)
    extra=excitation(T)
    energy=u+r.ions.nH2p*K_BOLTZ*T*extra/x.rho
    error=(energy-ref.u)*x.rho/(d.nH_tot*K_BOLTZ*x.T)
    (;r...,raw=SVector(r.raw...,error),defects=SVector(r.defects...,error),
      T,pressure,energy,extra)
end

function hot_cells(path,series,levels)
    mkdir(path)
    models=spectra(levels)
    models[1]=IE.Spectrum(:legacy)
    targets=readlines(joinpath(IONS,"equilibrium/targets.csv"))[2:end]
    prior=(nHm=0.,nH2p=0.)
    cols=zeros(3)
    replay(series) do n,k,x,trace
        n>=279 || return
        k==100 && fill!(cols,0.)
        width=x.interval[3]
        d=x.d
        columns=Tuple(cols)
        cols .+= width .* (d.nH,d.nHe,d.nHep)
        k<=13 || return
        values=split(targets[100*(n-279)+k],',')
        @assert (n,k)==Tuple(parse.(Int,values[1:2]))
        rho,u,p,nn=parse.(Float64,values[[5,6,7,19]])
        @assert rho==x.rho && d.nH_tot==parse(Float64,values[8])
        ref=(;u,nn)
        # The archived composition omits both ions from the inventory.
        # Start with zero stored ions. Never modify a checkpoint.
        cold=Cell.advance(x,columns,prior)
        for model in models
            equilibrium(args...)=adjusted_constants(model,args...)
            f(y)=thermal_stage(x,columns,prior,ref,y,t->excitation(t,model),equilibrium)
            y=SVector(Cell.densities(cold.d)...,x.T)
            r=MI.invert(f,y,64eps())
            @assert r.pressure>0 && maximum(abs,r.defects)<=64eps()
            z=r.d
            err=flux_error(merge(x,(;r.T)),prior,r,equilibrium)
            delta=agreement(r,ref,model)
            row=(;step=n,k,case=model.name,T0=x.T,p0=p,u0=u,r.T,r.pressure,r.energy,
                h=z.nH,e=z.ne,m=z.nH2,p=z.nHp,hm=r.ions.nHm,mp=r.ions.nH2p,
                z.nD,z.nDp,z.nHD,z.nHe,z.nHep,z.nHepp,r.extra,r.iter,
                err=maximum(abs,r.defects),err...,delta...)
            Experiment.append_row(joinpath(path,"results.csv"),row)
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==3 || error("Expected SERIES LEVELS NEW_DIRECTORY")
    hot_cells(ARGS[3],ARGS[1],ARGS[2])
end
