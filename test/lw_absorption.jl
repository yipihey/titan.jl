# Independently accumulate the contributions to the true energy mean.
# Keep photon storage separate from the local gas heating diagnostic.
include("../scripts/hot_chemistry.jl")
import Titan.MultigroupOpacity as M
using Titan.Constants: K_BOLTZ, CHI_HM_ERG, A_RAD
using LinearAlgebra: BLAS

function contributions(o,c,g)
    (;rho,T,X,Y,sp,rhs)=c
    (;ne,nH,nH2,nHp,nHe,nHep,nHepp)=sp
    cr=rhs.cr_trip
    p=o.pt
    first=p.g_start[g]
    thermal=K_BOLTZ*T
    nc=ne+nH+nH2+nHe+nHep
    deg=(1+M.FF_B*2.7e11*M.electron_mass_density(ne,X,Y)/T^2)^(-M.FF_P)
    par=M.DEFAULT_HSPAR
    weight=ion_ff=hm_ff=hm_abs=hm_stim=dissolved=0.
    @assert isempty(o.cia.groups[g]) # no group-mean CIA in this band
    for q in first:p.g_start[g+1]-1
        nu=p.ν_nodes[q]
        # Planck weight scaled by a common exponential to retain cold bands.
        stim=-expm1(-H_PLANCK*nu/thermal)
        w=p.w_dν[q]*nu^3*exp(-H_PLANCK*(nu-p.ν_nodes[first])/thermal)/stim
        weight+=w
        gaunt(z)=M.gaunt_ff_eval(M.gaunt_ff_table(z),z,T,nu)
        ion_ff+=w*stim*M.FF_KRAMERS*ne*deg/(sqrt(T)*nu^3)*
                ((nHp+nHep)*gaunt(1)+4nHepp*gaunt(2))
        hm_ff+=w*nH*ne*thermal*M.k_hm_ff(nu,T)
        hm_abs+=w*rhs.nHm*p.σ_hm[q]
        hm_stim+=w*p.σ_hm[q]*Net._scx(-rhs.lnK_Hm1-(H_PLANCK*nu-CHI_HM_ERG)/thermal,
                                          cr.H.n_sh[1],ne)
        for (charge,entries,volume,levels,atom) in (
                (1,o.dis_h[g],par.α_ub_H^3,M.HI_DATA,cr.H),
                (2,o.dis_he2[g],par.α_ub_He^3,M.HEII_DATA,cr.He2))
            for de in entries
                de.q==q || continue
                dv=M._potekhin_v_cont(de.n_eff,charge)-levels[de.n][3]
                dissolved+=w*stim*(-expm1(-nc*volume*max(dv,0.)))*atom.n_sh[de.n]*de.σ_edge
            end
        end
    end
    norm=weight*rho
    (;ion_ff=ion_ff/norm,hm_ff=hm_ff/norm,hm_abs=hm_abs/norm,hm_stim=-hm_stim/norm,
      dissolved=dissolved/norm,H_bf=cr.H.α_bf_net_g[g]/rho,
      He_bf=cr.He1.α_bf_net_g[g]/rho,Heplus_bf=cr.He2.α_bf_net_g[g]/rho)
end

function measure(st,cfg,bc,o,L)
    g=o.pt.g_lw
    @assert g==3 && cfg.radiation.edges_ev[2:3]==[11.2,13.58993546844375]
    (;w,sink)=cloud_snapshot(st,cfg,bc,L)
    @assert w.Eθ==st.E && w.Tθ==st.T && w.dθ==st.rho && w.xθ==st.x_chem
    map(1:st.nz) do k
        c=endpoint_chemistry(st,cfg,w,sink,o.pt,k)
        terms=contributions(o,c,g)
        # Differences of products and separate summation of up to hundreds
        # of quadrature terms. Use gross opacity for the roundoff scale.
        opacity=w.kap_E[g,k]
        scale=sum(abs,values(terms))
        mismatch=abs(sum(values(terms))-opacity)
        @assert mismatch<=8*(o.pt.g_start[g+1]-o.pt.g_start[g])*eps()*scale (k,mismatch,scale)
        (;step=st.step,k,dt=st.dt,T=c.T,rho=c.rho,cs=w.csθ[k],E=st.E[g,k],
          blackbody=A_RAD*c.T^4*c.b[g],opacity,terms...,emiss=w.emiss[g,k],
          line=w.Λ_line[g,k]/c.rho,net_lw=c.sources.lw,nH2=c.sp.nH2)
    end
end

function audit(lit,out,inputs)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    mkdir(out)
    reference=Titan.load_config(joinpath(inputs[1][1],"config.toml"))
    replay_tables(lit,reference)
    for (root,first,last) in inputs
        steps=parse(Int,first):parse(Int,last)
        pin=joinpath(root,"pin","prefix.sha256")
        latest,cfg,bc=verified_replay_context(root,pin,steps)
        @assert cfg==reference
        L=Experiment.check_layout(latest,cfg)
        o=M.get_opacity_table(L.ng,cfg.radiation.edges_ev,cfg.microphysics.cia_tables_sha256)
        for step in steps
            st=archived_cloud_state(root,cfg,step)
            base=measure(st,cfg,bc,o,L)
            trial=copy(st)
            trial.E[3,:].*=1+cfg.solver.newton_tol
            trial.F[3,:].*=1+cfg.solver.newton_tol
            probe=measure(trial,cfg,bc,o,L)
            for (a,b) in zip(base,probe)
                Experiment.append_row(joinpath(out,"bands.csv"),(;a...,E1=b.E,opacity1=b.opacity,
                    emiss1=b.emiss,line1=b.line,net_lw1=b.net_lw))
            end
            println("measured ",step)
            flush(stdout)
        end
        verify_cloud_inputs(root,pin,steps)
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)>=5 && (length(ARGS)-2)%3==0 || error("Expected TABLES NEW_OUT [SLICE FIRST LAST]...")
    audit(ARGS[1],ARGS[2],collect(Iterators.partition(ARGS[3:end],3)))
end
