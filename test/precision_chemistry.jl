# Reconstruct the six rates and ion densities from managed Run 99 states.
include("../scripts/hot_chemistry.jl")
include("ion_spectra.jl")
include("ion_volumes.jl")
using LinearAlgebra: BLAS

function pressure_cases(out,models,row,w,cfg,nD,nn)
    (;step,k,T,rho,nH2,nH,nHp,nHe,nHep,nHepp,nDp,nHD,nH_tot)=row
    a=w.cr_trips[k]
    cr_E_exc=a.H.E_exc+a.He1.E_exc+a.He2.E_exc
    cr_P_ub=a.H.P_ub+a.He1.P_ub+a.He2.P_ub
    (;par)=chemistry_parameters(cfg)
    u,p=Titan.FreeEnergyEOS.eos_nonlte_dens(rho,T,nH2,nH,nHp,nHe,nHep,nHepp;
        nD,nDp,nHD,n_n=nn,cr_E_exc,cr_P_ub,par)
    @assert (u,p)==(w.eθ[k],w.pθ[k])
    r=(;T,rho,u,p,nH_tot,nH2,nH,nHp,nHe,nHep,nHepp,nD,nDp,nHD,nn,par)
    for model in models
        model.name===:original && continue
        volumes=model.name===:omitted ? nothing : ion_penalties(1.,par)
        t=IE.solve(r,model;volumes)
        Experiment.append_row(out,(;step,k,model=model.name,T=t.T,p=t.p,t.gas...,
           t.gamma,t.err,t.pressure_error,t.energy_error))
    end
end

function extract_species(tables,root,levels,out,steps)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1 && !ispath(out)
    mkdir(out)
    models=levels=="--native" ? nothing : spectra(levels)
    pin=joinpath(root,"pin","prefix.sha256")
    latest,cfg,bc=verified_replay_context(root,pin,steps)
    @assert cfg.microphysics.h2_spectrum===:racppk && cfg.microphysics.include_deuterium
    replay_tables(tables,cfg)
    L=Experiment.check_layout(latest,cfg)
    pt=get_photo_table(L.ng,cfg.radiation.edges_ev)
    for step in steps
        st=archived_cloud_state(root,cfg,step)
        (;w,sink)=cloud_snapshot(st,cfg,bc,L)
        @assert w.Eθ==st.E && w.xθ==st.x_chem && w.Tθ==st.T && w.dθ==st.rho
        for k in 1:st.nz
            endpoint=endpoint_chemistry(st,cfg,w,sink,pt,k)
            row=molecule_row(st,cfg,w,sink,pt,k;endpoint)
            Experiment.append_row(joinpath(out,"species.csv"),(;row...,pressure=w.pθ[k],energy=w.eθ[k]))
            # Adjacent shells on both sides of all 18 interior core faces.
            if !isnothing(models) && k<=19
                pressure_cases(joinpath(out,"cases.csv"),models,row,w,cfg,endpoint.sp.nD,endpoint.nn)
            end
        end
    end
    verify_cloud_inputs(root,pin,steps)
end

extract_species(ARGS[1:4]...,parse.(Int,ARGS[5:end]))
