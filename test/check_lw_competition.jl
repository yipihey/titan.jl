# Offline local competition between the neutral three-body and LW pairs.
# Read only the original mixed checkpoints. Never pass these fixed-coefficient
# rates or abundances back to a solver.
include("../scripts/stream_lw_exposure.jl")
include("../scripts/cloud_colliders.jl")
import Titan.PrimordialNet as Net

function compete(st,cfg,w,sink,k,c)
    sp=colliders(st,cfg,k)
    (;nH,nHp,nH2,nHe,nHep,nHepp,ne,nH_tot)=sp
    T=st.T[k]
    @assert 0<T<1e5 && nH>0 && nH2>0 && nH_tot==sink[:nH_tot][k]
    eq=Net.equilibrium_constants(T,nH2,nH,nHp,nHe,nHep,nHepp,ne)
    limit=1e6*Net._scx(-eq.lnK_H,nHp,ne)+1e3*nH_tot*exp(-25*(T*1e-6)^2)
    available=Net._smooth_min4(nH,limit)
    k4=Net.k4_pss(T)
    m=k4*nH+(0.125*k4)*nH2+Net.k32_ga08(T)*nHe
    a=sink[:h2_sources][k]
    @assert a.neutral==m*(available*available-Net._xexp(eq.lnK_H2,nH2))
    column=w.N_H2_col[k]
    f=h2_lw_shield(column,T)
    @assert 0<f<=1
    # In molecules per unit volume let z denote an increase in H₂.
    # Two H atoms disappear per H₂ molecule. Hold the collider prefactor,
    # availability ratio, equilibrium constant and photon field fixed.
    # Removing shielding changes the source by D. The implicit response
    # obeys z/dt = D - L*z + 4*A*z^2. All other rates retain their old
    # values. This diagnostic isolates stiff relaxation of these pairs.
    gross=m*available^2
    diss=c*st.E[3,k]
    # Recover the reverse product directly. Subtracting the forward
    # term from a net rate can erase it in the cold exterior.
    edges=cfg.radiation.edges_ev
    kT=Net.K_BOLTZ*T
    lo,hi=edges[2]*EV_ERG,edges[3]*EV_ERG
    bs=Net.planck_frac_scaled(lo/kT,hi/kT)
    reverse=(Net.A_RAD*T^4*bs)*Net._scx(-eq.lnK_H2_noexp-(lo-Net.D0_H2_ERG)/kT,available,available)
    delta=reverse-st.E[3,k]*nH2
    @assert a.lw==(f*c)*delta
    free=c*delta
    setprecision(BigFloat,256) do
        r=BigFloat(available)/nH
        rev=BigFloat(c)*reverse
        @assert rev>=0
        A=BigFloat(m)*r^2+rev/BigFloat(nH)^2
        λ=BigFloat(m)*(4*r^2*nH+exp(BigFloat(eq.lnK_H2)))
        D=BigFloat(free)-a.lw
        B=inv(BigFloat(st.dt))+λ+4*rev/nH+diss
        z=2*D/(B+sqrt(B^2-16*A*D))
        @assert -nH2<z<nH/2
        @assert abs(B*z-4*A*z^2-D)<=32*eps(BigFloat)*abs(D)
        (;step=st.step,k,T,st.dt,nH_tot,nH,nH2,column,shield=f,gross,neutral=a.neutral,
          lw=a.lw,free,unshielded_forward=diss*nH2,collisional_loss=m*exp(eq.lnK_H2)*nH2,
          neutral_s=Float64(inv(λ)),frozen=Float64(st.dt*D/nH2),implicit=Float64(z/nH2),
          dx=Float64(2*z/nH_tot))
    end
end

function competition(lit,root,pin,schedule,series,out,origin,first_step,last_step)
    verify_cloud_inputs(root,pin,0,23)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    contract=mixed_trial_contract(stream_contract(root,pin,schedule,128,true),origin)
    edges=cfg.radiation.edges_ev
    @assert cfg.microphysics.include_deuterium && edges[2:3]==[11.2,13.58993546844375]
    c=1.38e-12*C_LIGHT/(4π*1e-21*((edges[3]-edges[2])*EV_ERG/H_PLANCK))
    mkdir(out)
    for n in first_step:last_step
        packet=native_trial(series,n,contract)
        st=packet.st
        L=Experiment.check_layout(st,cfg)
        @assert packet.cfg==cfg && L.ng==6 && st.step==n && st.dt>0
        (;w,sink)=cloud_snapshot(st,cfg,bc,L)
        @assert st.T==w.Tθ && st.rho==w.dθ && st.E[3,:]==w.Eθ[3,:]
        for k in 1:st.nz
            row=compete(st,cfg,w,sink,k,c)
            Experiment.append_row(joinpath(out,"pairs.csv"),row)
        end
    end
    verify_cloud_inputs(root,pin,0,23)
end

if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)==9 || error("Expected TABLES ROOT PIN SCHEDULE SERIES OUT ORIGIN FIRST LAST")
    competition(ARGS[1:6]...,parse.(Int,ARGS[7:9])...)
end
