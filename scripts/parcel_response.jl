using Titan.Gravity: grav_accel, halo_mass
using Titan.LinearResponse: lresp, lresp_frozen, lresp_eval_lifted
using Titan.TDC: TDCPar, TDCGeom, TDCBack, tdc_F!, tdc_local, tdc_flux, tdc_ay
using Titan.Residuals: _resid_ws, _lresp_setup, _tdc_face_geom_sup, _tdc_par

# Keep the chemistry, radiation-dependent rates and turnover frequency fixed.
# Change only the explicit equilibrium radiation terms in the parcel response.
function parcel(ws,k,cfg,halo,ng,ns)
    r = ws.rθ
    f,ins,ex = _lresp_setup(ws.dθ[k],ws.Tθ[k],view(ws.xθ,:,k),view(ws.Eθ,:,k),
        ws.N_H2_col[k],ws.N_out_H_θ[k],ws.N_out_He1_θ[k],ws.N_out_He2_θ[k],
        r[k+1]-r[k],cfg,ng,ns,true,view(ws.Yθ,:,k))
    d = lresp_eval_lifted(f,ins,ns;ex,owner=cfg)
    P = lresp_frozen(d;include_rad=true).P
    ω = turnover_frequency(ws,k,cfg,halo,d,P)
    full = lresp(d,ω;include_rad=true)
    full.cp == ws.cp_z[k] && full.del == ws.del_z[k] && full.P == P &&
        full.gam1 == ws.gam1_z[k] || error("Inconsistent parcel at zone $k")
    (;full,gas=lresp(d,ω;include_rad=false),ω,d)
end

function turnover_frequency(ws,k,cfg,halo,d,P)
    rc = (ws.rθ[k]+ws.rθ[k+1])/2
    m = (ws.mθ[k]+ws.mθ[k+1])/2 + halo_mass(halo,rc)
    g = grav_accel(rc,m,d.ρ,P,d.u,cfg.hydro.gravity,true)
    hp = P/(d.ρ*g)
    ell = cfg.convection.alpha_mlt*(hp*rc/(hp+rc))
    abs((ws.wθ[k]+ws.wθ[k+1])/2)/ell
end

function parcel_geometry(ws,k,a,b,cfg,halo;ambient=nothing)
    j = k+1
    # Older solvers use the pressure of the chosen parcel here, so
    # switching to the gas-only response also changes that gradient.
    pl,pr = hasproperty(ws,:Pambient_z) ? (ws.Pambient_z[k],ws.Pambient_z[j]) : (a.P,b.P)
    if ambient !== nothing
        pl,pr = ambient
    end
    active,rho,_,g,hp,δ,sup = _tdc_face_geom_sup(
        ws.rθ[j],ws.rcθ[j]-ws.rcθ[k],ws.mθ[j],ws.dθ[k],ws.dθ[j],
        pl,pr,ws.eθ[k],ws.eθ[j],a.gam1,b.gam1,a.del,b.del,halo,cfg,true)
    active || error("Expected positive gravity")
    (;rho,g,hp,δ,sup)
end

function face_response(ws,k,a,b,cfg,halo,par;ambient=nothing)
    j = k+1
    (;rho,g,hp,δ,sup) = parcel_geometry(ws,k,a,b,cfg,halo;ambient)
    T = (ws.Tθ[k]+ws.Tθ[j])/2
    cp = (a.cp+b.cp)/2
    kap = (ws.kap_z[k]+ws.kap_z[j])/2
    ell = cfg.convection.alpha_mlt*hp
    v,U = tdc_ay(ell,g,δ,hp,cp,rho,kap,T)
    w = ws.wθ[j]
    flux = tdc_flux(w,v,U,sup,ell,rho,cp,T,hp,par)
    (;sup,loss=2U*w/v,flux,local_acc=tdc_local(w,v,U,sup,ell,par),ell,a=v,U,g,delta=δ,cp)
end
