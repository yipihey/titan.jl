# Frozen-state limits of parcel thermodynamics, using the same inputs as
# cloud_convection.jl. No state update or change of the radiation field.
include("cloud_convection.jl")
using Titan.Gravity: grav_accel, halo_mass
using Titan.LinearResponse: lresp, lresp_eval_lifted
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
    rc = (r[k]+r[k+1])/2
    m = (ws.mθ[k]+ws.mθ[k+1])/2 + halo_mass(halo,rc)
    P = ws.Ptot_z[k]
    g = grav_accel(rc,m,d.ρ,P,d.u,cfg.hydro.gravity,true)
    hp = P/(d.ρ*g)
    ell = cfg.convection.alpha_mlt*(hp*rc/(hp+rc))
    ω = abs((ws.wθ[k]+ws.wθ[k+1])/2)/ell
    full = lresp(d,ω;include_rad=true)
    full.cp == ws.cp_z[k] && full.del == ws.del_z[k] && full.P == P &&
        full.gam1 == ws.gam1_z[k] || error("Inconsistent parcel at zone $k")
    (;full,gas=lresp(d,ω;include_rad=false),ω)
end

function face_response(ws,k,a,b,cfg,halo,par)
    j = k+1
    active,rho,_,g,hp,δ,sup = _tdc_face_geom_sup(
        ws.rθ[j],ws.rcθ[j]-ws.rcθ[k],ws.mθ[j],ws.dθ[k],ws.dθ[j],
        a.P,b.P,ws.eθ[k],ws.eθ[j],a.gam1,b.gam1,a.del,b.del,halo,cfg,true)
    active || error("Expected positive gravity")
    T = (ws.Tθ[k]+ws.Tθ[j])/2
    cp = (a.cp+b.cp)/2
    kap = (ws.kap_z[k]+ws.kap_z[j])/2
    ell = cfg.convection.alpha_mlt*hp
    v,U = tdc_ay(ell,g,δ,hp,cp,rho,kap,T)
    w = ws.wθ[j]
    flux = tdc_flux(w,v,U,sup,ell,rho,cp,T,hp,par)
    (;sup,loss=2U*w/v,flux,local_acc=tdc_local(w,v,U,sup,ell,par))
end

function inspect_parcels(out,s,cfg,bc,sink)
    L = EqLayout(cfg)
    cfg.convection.fb_eps == 0 && L.ng > 0 && L.ns > 0 && bc.ext_halo !== nothing ||
        error("Expected coupled cloud with exact convective complementarity")
    ws = _resid_ws(Float64,s.nz,L.ng,L.ns,s.nnuc)
    ws.dθ == s.rho && ws.Tθ == s.T && ws.wθ == s.w && ws.F_conv == sink[:F_conv] ||
        error("Workspace differs from the saved endpoint")
    par = _tdc_par(cfg)
    props = [parcel(ws,k,cfg,bc.ext_halo,L.ng,L.ns) for k in 1:s.nz]
    # Measure the instantaneous velocity tendencies, first advection alone,
    # then advection plus turbulent diffusion. Identical input states cancel
    # the time term. One second converts the residual directly to acceleration.
    G = TDCGeom(s.nz,ws.rθ,ws.Azθ,ws.dmn,ws.dmn,ws.dmdt,ws.dVdt_tdc)
    B = TDCBack(ws.a_if,ws.U_if,ws.sup_if,ws.ell_if,ws.dθ,ws.ell_z)
    function transport(α_t)
        q = TDCPar(A_s=0.,A_d=0.,α_t=α_t)
        F = similar(s.w)
        tdc_F!(F,s.w,s.w,G,B,1.,q)
        -F
    end
    adv = transport(0.)
    dif = transport(par.α_t) .- adv
    for k in 1:s.nz-1
        j = k+1
        a,b = props[k],props[j]
        full = face_response(ws,k,a.full,b.full,cfg,bc.ext_halo,par)
        gas = face_response(ws,k,a.gas,b.gas,cfg,bc.ext_halo,par)
        full.flux == sink[:F_conv][j] && full.sup == sink[:sup_if][j] ||
            error("Face $j failed the original response check")
        row = (;step=s.step,zone=k,face=j,r_cm=s.r[j],omega_s=a.ω,
            cp=a.full.cp,gas_cp=a.gas.cp,delta=a.full.del,gas_delta=a.gas.del,
            w=s.w[j],adv=adv[j],diffusion=dif[j],full.local_acc,gas_local_acc=gas.local_acc,
            full.sup,gas_sup=gas.sup,full.loss,gas_loss=gas.loss,full.flux,gas_flux=gas.flux)
        Experiment.append_row(joinpath(out,"parcels.csv"),row)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    inspect_cloud(ARGS[1:3]...,parse.(Int,ARGS[4:end]);observe=inspect_parcels)
end
