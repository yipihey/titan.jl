# Compare fixed temperature and fixed energy at frozen composition
# and atomic excitation after the offline chemistry test. These
# equilibrium mixtures are diagnostic, never loaded into the solver.
include("../scripts/hot_chemistry.jl")
using Titan.FreeEnergyEOS: eos_nonlte_dens

function energy_match(eos,T,target)
    # Use a factor-of-two search bracket around the saved T. Refuse
    # extrapolation outside it. Keep the closer bracketing Float64.
    lo,hi=T/2,T*2
    @assert first(eos(lo))<target<first(eos(hi))
    while nextfloat(lo)<hi
        mid=(lo+hi)/2
        if first(eos(mid))<target
            lo=mid
        else
            hi=mid
        end
    end
    a,b=eos(lo),eos(hi)
    @assert a[1]<=target<=b[1]
    target-a[1]<b[1]-target ? (lo,a...) : (hi,b...)
end

function ion_pressure(lit,root,pin,schedule,series,ionfile,out,origin,step)
    verify_cloud_inputs(root,pin,0,23)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    contract=mixed_trial_contract(stream_contract(root,pin,schedule,128,true),origin)
    packet=native_trial(series,step,contract)
    st=packet.st
    @assert st.step==step && packet.cfg==cfg && st.dt>0
    L=Experiment.check_layout(st,cfg)
    (;w,sink)=cloud_snapshot(st,cfg,bc,L)
    header,records...=readlines(ionfile)
    @assert header=="step,k,T,case,Z,above_limit,H,Hp,H2,Hm,H2p,e"
    @assert !ispath(out)
    for line in records
        fields=split(line,',')
        parse(Int,fields[1])==step || continue
        k=parse(Int,fields[2])
        T,rho=st.T[k],st.rho[k]
        @assert T==parse(Float64,fields[3])
        X,Y,d_over_h,nn=_chem_comp_from_nuc(Float64,rho,cfg,view(w.Yθ,:,k))
        x=view(st.x_chem,:,k)
        d=Net.species_densities(rho,X,Y,x[Net.I_HP],x[Net.I_H2],x[Net.I_HEP],x[Net.I_HEPP];
            xDp=x[Net.I_DP],xHD=x[Net.I_HD],include_D=true,d_over_h)
        @assert d.ne==sink[:ne][k]
        a=w.cr_trips[k]
        cr_E_exc=a.H.E_exc+a.He1.E_exc+a.He2.E_exc
        cr_P_ub=a.H.P_ub+a.He1.P_ub+a.He2.P_ub
        eos(t,h,hp,m,hm,mp)=eos_nonlte_dens(rho,t,m,h,hp,d.nHe,d.nHep,d.nHepp;
            nHm=hm,nH2p=mp,nD=d.nD,nDp=d.nDp,nHD=d.nHD,n_n=nn,cr_E_exc,cr_P_ub)
        e0,p0=eos(T,d.nH,d.nHp,d.nH2,0.,0.)
        @assert p0==w.pθ[k] && e0==w.eθ[k]
        h,hp,m,hm,mp,ne=parse.(Float64,fields[7:12]).*d.nH_tot
        @assert abs(h+hp+m+hm+mp+d.nHD-d.nH_tot)<=32eps(d.nH_tot)
        @assert abs(hp+mp/2-hm+d.nHep+2*d.nHepp+d.nDp-ne)<=32eps(ne+hm)
        mixture(t)=eos(t,h,hp,m/2,hm,mp/2)
        e,p=mixture(T)
        match_T,match_e,match_p=energy_match(mixture,T,e0)
        @assert p>0 && isfinite(p) && isfinite(e)
        Experiment.append_row(out,(;step,k,case=fields[4],T,rho,p0,p,e0,e,
            pressure_ratio=p/p0,delta_energy=(e-e0)*rho/p0,
            match_T,match_e,match_p,match_ratio=match_p/p0))
    end
    verify_cloud_inputs(root,pin,0,23)
end

length(ARGS)==9 || error("Expected TABLES ROOT PIN SCHEDULE SERIES IONS NEW_CSV ORIGIN STEP")
ion_pressure(ARGS[1:7]...,parse.(Int,ARGS[8:9])...)
