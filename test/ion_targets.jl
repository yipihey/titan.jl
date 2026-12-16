# Reconstruct the native energy targets for a local equilibrium test.
# This is read-only. Include cool shells so the test domain is explicit.
include("../scripts/hot_chemistry.jl")

function ion_targets(lit,root,pin,schedule,series,out,origin,lo,hi)
    verify_cloud_inputs(root,pin,0,23)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    contract=mixed_trial_contract(stream_contract(root,pin,schedule,128,true),origin)
    @assert !ispath(out) && origin<lo<=hi
    for n in lo:hi
        packet=native_trial(series,n,contract)
        st=packet.st
        @assert st.step==n && packet.cfg==cfg
        L=Experiment.check_layout(st,cfg)
        (;w,sink)=cloud_snapshot(st,cfg,bc,L)
        @assert w.Tθ==st.T && w.dθ==st.rho && w.xθ==st.x_chem
        for k in eachindex(st.T)
            rho=st.rho[k]
            X,Y,d_over_h,nn=_chem_comp_from_nuc(Float64,rho,cfg,view(w.Yθ,:,k))
            x=view(st.x_chem,:,k)
            d=Net.species_densities(rho,X,Y,x[Net.I_HP],x[Net.I_H2],x[Net.I_HEP],x[Net.I_HEPP];
                xDp=x[Net.I_DP],xHD=x[Net.I_HD],include_D=true,d_over_h)
            @assert d.ne==sink[:ne][k] && d.nH_tot==sink[:nH_tot][k]
            a=w.cr_trips[k]
            cr_E_exc=a.H.E_exc+a.He1.E_exc+a.He2.E_exc
            cr_P_ub=a.H.P_ub+a.He1.P_ub+a.He2.P_ub
            (;nH2,nH,nHp,nHe,nHep,nHepp,nD,nDp,nHD,ne,nH_tot)=d
            u,p=Titan.FreeEnergyEOS.eos_nonlte_dens(rho,st.T[k],nH2,nH,nHp,nHe,nHep,nHepp;
                nD,nDp,nHD,n_n=nn,cr_E_exc,cr_P_ub)
            @assert (u,p)==(w.eθ[k],w.pθ[k])
            Experiment.append_row(out,(;step=n,k,checkpoint=packet.digest,T=st.T[k],rho,u,p,
                nH_tot,nH2,nH,nHp,nHe,nHep,nHepp,nD,nDp,nHD,ne,nn,cr_E_exc,cr_P_ub))
        end
    end
    verify_cloud_inputs(root,pin,0,23)
end

length(ARGS)==9 || error("Expected TABLES ROOT PIN SCHEDULE SERIES NEW_CSV ORIGIN FIRST LAST")
ion_targets(ARGS[1:6]...,parse.(Int,ARGS[7:9])...)
