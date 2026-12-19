# Reconstruct the speed balance at an interior face of a saved stage.
using Titan.TDC: TDCGeom,TDCBack,_tdc_par,tdc_exchange,tdc_gas_exchange,tdc_facew

mass(dm,j) = (dm[j-1]+dm[j])/2

function stage_data(st,old,cfg,bc,L,dt,theta,j;
                    sink=_line_snapshot(st,old,cfg,bc,L,dt,theta,nothing))
    w=_resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    @assert st.w==w.wn && w.rθ==st.r && w.uθ==w.ur && w.has_g_tdc[j]
    p=_tdc_par(cfg)
    @assert p.A_s==p.A_d==1 && iszero(cfg.convection.fb_eps)
    geo=TDCGeom(st.nz,st.r,w.Azθ,w.dmn,old.dm,w.dmdt,w.dVdt_tdc)
    back=TDCBack(w.a_if,w.U_if,w.sup_if,w.ell_if,w.dθ,w.ell_z)
    v=w.wθ
    Q,t=tdc_exchange(st.w,old.w,geo,back,dt,p;wθ=v,Ptc=w.Ptθ)
    @assert tdc_gas_exchange(Q)==sink[:Q_gas]
    # Outward is positive. Use the two donor fluxes relative to the
    # local stage speed so uniform advection is identically zero.
    phi(i)=(w.dmdt[i]+w.dmdt[i+1])/2
    flow(i)=phi(i)*(tdc_facew(phi(i),v[i],v[i+1])-v[j])
    h(i)=p.α_t*w.Azθ[i]*w.dθ[i]*w.ell_z[i]*((v[i+1]-v[i])/(st.r[i+1]-st.r[i]))
    M=mass(w.dmθ,j)
    adv=(flow(j-1)-flow(j))/M
    diffusion=(v[j+1]*h(j)-v[j-1]*h(j-1))/M
    sup=w.sup_if[j]
    ell=w.ell_if[j]
    a=w.a_if[j]
    drive=a^2*sup/ell
    cooling=-2*a*w.U_if[j]*v[j]/ell
    drag=-v[j]^2/ell
    m0,m1=mass(old.dm,j),mass(w.dmn,j)
    time=((st.w[j]-v[j])*m1-(old.w[j]-v[j])*m0)/(dt*M)
    F=sink[:F_tdc][j]
    row=sink[:residual][(j-1)*L.neqn+L.iw]
    @assert row==Titan.TDC.fb_smooth(st.w[j],F,0.)
    values=(;theta,dt,M,m0,m1,history=old.w[j],speed=st.w[j],v=v[j],sup,drive,cooling,drag,
            adv,diffusion,time,F,row,lum=w.Aθ[j]*sink[:F_conv][j],mix=sink[:D_if][j],
            Q=Q[j],pdv=t.pdv[j],div=t.Fe[j]+t.Fd[j]-(t.Fe[j-1]+t.Fd[j-1]),
            gas=sum(sink[:Q_gas]),work=sum(t.pdv))
    (;values,dm=copy(w.dmn))
end
