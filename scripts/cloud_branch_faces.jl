# Offline comparison on the same saved microphysics and turbulent speeds.
# The alternative contains the historical floors for diagnostic use only.
include("cloud_parcel_limits.jl")
include("compare54.jl")
using Titan.Constants: A_RAD

# With chemistry out of equilibrium, compute Gamma directly from
# de = P drho/rho^2. Retain complex derivatives until projection.
function first_law_gamma(d,omega,wt)
    pr,pt,er,et = Comparison54.LinearResponse.lresp_derivs(d,omega;rad_wt=wt)
    P = d.p + wt*(A_RAD*d.T^4/3)
    q = P/d.ρ^2 - er
    (d.ρ/P)*(pr + pt*(q/et)).re
end

function zone54(st,w,sink,k,cfg,halo,p=parcel(w,k,cfg,halo,st.ngroups,st.nspecies))
    d = p.d
    m = (w.mθ[k]+w.mθ[k+1])/2
    # 54c5d2d, Residuals.jl 2132-2148. Photon trapping excludes conduction.
    function height(r,P)
        g = grav_accel(r,m+halo_mass(halo,r),d.ρ,P,d.u,cfg.hydro.gravity,true)
        g>0 || error("Expected positive gravity")
        h = P/(d.ρ*g)
        h*r/(h+r)
    end
    tau = sink[:kapR][k]*d.ρ*height(w.rcθ[k],w.pθ[k])
    wt = tau^2/(1+tau^2)
    P = d.p + wt*(A_RAD*d.T^4/3)
    mid = (w.rθ[k]+w.rθ[k+1])/2
    speed = (st.w[k]+st.w[k+1])/2
    omega = abs(speed)/(cfg.convection.alpha_mlt*height(mid,P))
    raw = Comparison54.LinearResponse.lresp(d,omega;rad_wt=wt)
    raw.P==P || error("Different parcel pressure")
    mapped = trial_response(raw)
    law = merge(raw,(;gam1=first_law_gamma(d,omega,wt)))
    (;native=p.full,tau,wt,omega,raw,mapped,law)
end

# Port the face assembly from 54c5d2d lines 2191-2237. The flux and
# velocity scales themselves are evaluated by the archived kernels.
function face54(w,k,x,y,cfg,halo,par;ambient=(x.P,y.P))
    j = k+1
    # A unit delta in the native geometry routine returns delta*sup.
    unit(t) = merge(t,(;del=1.0))
    (;rho,hp,g,sup) = parcel_geometry(w,k,unit(x),unit(y),cfg,halo;ambient)
    ell = cfg.convection.alpha_mlt*hp
    kap = (w.kap_z[k]+w.kap_z[j])/2
    T = (w.Tθ[k]+w.Tθ[j])/2
    cp = (x.cp+y.cp)/2
    minimum_cp = 1.5*((w.pθ[k]+w.pθ[j])/2)/(rho*T)
    function mapped(q)
        diff = q-minimum_cp
        minimum_cp+0.5*(diff+sqrt(diff*diff+(0.05*minimum_cp)^2))
    end
    a,U = Comparison54.TDC.tdc_a0_u(ell,g,hp,mapped(cp),rho,kap,T)
    q(t) = t.cp*(t.del/(t.del*t.del+1e-12))
    qh = (q(x)+q(y))/2
    u,v = w.dθ[k]*w.Tθ[k],w.dθ[j]*w.Tθ[j]
    Tf = (2u*v)/((u+v)*rho)
    flux = Comparison54.TDC.tdc_flux(w.wθ[j],a,U,sup,ell,rho,mapped(qh),Tf,hp,par)
    (;flux,sup,cp,qh,minimum_cp,cp_rad=mapped(cp),qflux=mapped(qh),Tf,a,U)
end

function survey54(st,cfg,bc,L,out)
    halo = bc.ext_halo
    cfg.hydro.gravity===:newtonian && cfg.convection.fb_eps==0 &&
        halo!==nothing || error("Expected the cloud with halo and exact complementarity")
    (;w,sink) = cloud_snapshot(st,cfg,bc,L)
    st.T==w.Tθ && st.rho==w.dθ && st.w==w.wθ && st.x_chem==w.xθ &&
        st.E==w.Eθ && w.F_conv==sink[:F_conv] || error("Snapshot drift")
    z = [zone54(st,w,sink,k,cfg,halo) for k in 1:st.nz]
    for (i,t) in enumerate(z)
        row = (;step=st.step,zone=i,time_s=st.time,time_lo_s=st.time_lo,
               rho=st.rho[i],T=st.T[i],pg=w.pθ[i],ambient=w.Pambient_z[i],
               t.tau,t.wt,t.omega,pressure=t.raw.P,cp=t.raw.cp,delta=t.raw.del,
               raw=t.raw.gam1,mapped=t.mapped.gam1,law=t.law.gam1)
        all(isfinite,values(row)) || error("Invalid zone response")
        Experiment.append_row(joinpath(out,"zones.csv"),row)
    end
    par = _tdc_par(cfg)
    alt = Comparison54.TDC.TDCPar(α_t=par.α_t,α_D=par.α_D)
    for k in 1:st.nz-1
        j = k+1
        x,y = z[k],z[j]
        b = face_response(w,k,x.native,y.native,cfg,halo,par)
        b.flux==w.F_conv[j] && b.sup==w.sup_if[j] || error("Inconsistent reference")
        speed = st.w[j]
        rho,T = (st.rho[k]+st.rho[j])/2,(st.T[k]+st.T[j])/2
        hp = b.ell/cfg.convection.alpha_mlt
        balance = Comparison54.TDC.tdc_flux(speed,b.a,b.U,b.sup,b.ell,rho,b.cp,T,hp,alt)
        harmonic = 2*(st.rho[k]*st.T[k])*(st.rho[j]*st.T[j])/
            (st.rho[k]*st.T[k]+st.rho[j]*st.T[j])/(rho*T)
        a = face54(w,k,x.mapped,y.mapped,cfg,halo,alt)
        raw = face54(w,k,x.raw,y.raw,cfg,halo,alt)
        law = face54(w,k,x.law,y.law,cfg,halo,alt)
        evolved = face54(w,k,x.mapped,y.mapped,cfg,halo,alt;
                          ambient=(w.Pambient_z[k],w.Pambient_z[j]))
        row = (;step=st.step,face=k,r=st.r[j],speed,dr=w.rcθ[j]-w.rcθ[k],
               native=b.flux,balance,harmonic=b.flux*harmonic,
               branch=a.flux,raw=raw.flux,law=law.flux,evolved=evolved.flux,
               drive=a.sup,raw_drive=raw.sup,law_drive=law.sup,base_drive=b.delta*b.sup,
               a.minimum_cp,a.qh,a.qflux,a.cp_rad,a.Tf,a.a,a.U)
        all(isfinite,values(row)) || error("Nonfinite face $k")
        Experiment.append_row(joinpath(out,"faces.csv"),row)
    end
end

function compare54(tables,root,pin,out,steps;replay=nothing)
    mkdir(out)
    pinned_snapshots(tables,root,pin,steps;replay) do s,cfg,bc,L
        survey54(s,cfg,bc,L,out)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    replay = ARGS[5]=="--replay" ? ARGS[6:7] : nothing
    compare54(ARGS[1:4]...,parse.(Int,ARGS[(isnothing(replay) ? 5 : 8):end]);replay)
end
