# Re-evaluate the coupled chemistry at authenticated endpoints. No timestep,
# projection onto equilibrium or modification of the restart is performed.
include("stream_lw_exposure.jl")
import Titan.PrimordialNet as Net
using Titan.Residuals: _chem_comp_from_nuc, planck_group_fracs!
using Titan.FreeEnergyEOS: lnZ_H2

# Historical solver builds used only the default spectrum. Pass the same
# parameter set as the coupled zone on builds supporting table selection.
chemistry_parameters(cfg) = isdefined(Titan.FreeEnergyEOS,:eos_parameters) ?
    (;par=Titan.FreeEnergyEOS.eos_parameters(cfg.microphysics)) : (;)

function endpoint_chemistry(st,cfg,w,sink,pt,k)
    rho,T=st.rho[k],st.T[k]
    X,Y,d_over_h,nn=_chem_comp_from_nuc(Float64,rho,cfg,view(w.Yθ,:,k))
    x=view(st.x_chem,:,k)
    args=(;xDp=x[Net.I_DP],xHD=x[Net.I_HD],include_D=true,d_over_h)
    comp=(x[Net.I_HP],x[Net.I_H2],x[Net.I_HEP],x[Net.I_HEPP])
    sp=Net.species_densities(rho,X,Y,comp...;args...)
    (;nH,nH2,nHp,ne,nHe,nHep,nHepp,nH_tot)=sp
    @assert nH_tot==sink[:nH_tot][k] && ne==sink[:ne][k]
    b=zeros(pt.ng)
    planck_group_fracs!(b,T,pt.ng,cfg.radiation.edges_ev)
    sources=Ref{Any}()
    rhs=Net.primordial_rhs(rho,T,comp...,view(st.E,:,k),b,pt;X,Y,args...,
        N_H2_col=w.N_H2_col[k],dr=st.r[k+1]-st.r[k],N_col_H=w.N_col_H_n[k],
        N_col_He1=w.N_col_He1_n[k],N_col_He2=w.N_col_He2_n[k],
        cr_trip=w.cr_trips[k],h2_sources=sources,chemistry_parameters(cfg)...)
    # The native diagnostic does not export H2+. Require all six molecular
    # sources, the net rate and H- to match before trusting this replay.
    @assert rhs.nHm==sink[:nHm][k] && rhs.dx_H2==sink[:dxH2_dt][k]
    @assert sources[]==sink[:h2_sources][k]
    (;rho,T,X,Y,d_over_h,nn,sp,rhs,b,sources=sources[])
end

function molecule_row(st,cfg,w,sink,pt,k;endpoint=endpoint_chemistry(st,cfg,w,sink,pt,k))
    (;rho,T,X,Y,d_over_h,sp,rhs,sources)=endpoint
    (;nH,nH2,nHp,ne,nHe,nHep,nHepp,nH_tot)=sp
    opts=chemistry_parameters(cfg)
    eq=Net.equilibrium_constants(T,nH2,nH,nHp,nHe,nHep,nHepp,ne;opts...)
    row=(;step=st.step,k,T,rho,X,Y,d_over_h,nH_tot,nH,nHp,nH2,nHe,nHep,nHepp,
         ne,nHD=sp.nHD,nDp=sp.nDp,nHm=rhs.nHm,nH2p=rhs.nH2p,
         lnK=eq.lnK_H2,lnK_H=eq.lnK_H,lnK_Hm=eq.lnK_Hm,lnK_H2p=eq.lnK_H2p,
         muH2=eq.dμ[1],muH=eq.dμ[2],lnZH=eq.lnZH_id,lnZH2=lnZ_H2(T,0.;opts...),
         dxdt=rhs.dx_H2,sources...)
    @assert all(isfinite,values(row))
    row
end

function hot_chemistry(lit,root,pin,schedule,series,out,origin,lo,hi)
    verify_cloud_inputs(root,pin,0,23)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    contract=mixed_trial_contract(stream_contract(root,pin,schedule,128,true),origin)
    @assert origin<lo<=hi && cfg.microphysics.include_deuterium
    mkdir(out)
    for n in lo:hi
        packet=native_trial(series,n,contract)
        st=packet.st
        @assert st.step==n && packet.cfg==cfg && st.dt>0
        L=Experiment.check_layout(st,cfg)
        @assert L.ng==6 && st.nspecies==6
        pt=get_photo_table(L.ng,cfg.radiation.edges_ev)
        (;w,sink)=cloud_snapshot(st,cfg,bc,L)
        @assert w.Eθ==st.E && w.xθ==st.x_chem && w.Tθ==st.T && w.dθ==st.rho
        for k in 1:st.nz
            row=molecule_row(st,cfg,w,sink,pt,k)
            Experiment.append_row(joinpath(out,"species.csv"),row)
        end
        Experiment.append_row(joinpath(out,"sources.csv"),
            (;step=n,dt=st.dt,checkpoint=packet.digest))
    end
    verify_cloud_inputs(root,pin,0,23)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==9 || error("Expected TABLES ROOT PIN SCHEDULE SERIES OUT ORIGIN FIRST LAST")
    hot_chemistry(ARGS[1:6]...,parse.(Int,ARGS[7:9])...)
end
