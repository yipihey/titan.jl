# Evaluate the archived convection kernels on fixed v2 cloud states.
# Retain v2 chemistry, opacities, halo, radiation field and actual speeds.
# No model switch, correction of a saved state or new nonlinear solve.
include("cloud_contrast.jl")
include("parcel_response.jl")
include("replay_tables.jl")
module Archived
include("../archive/julia/TDC.jl")
end

function compare_face(st,cfg,bc,w,sink,k,x,y)
    j = k+1
    localpar = _tdc_par(cfg)
    active = face_response(w,k,x.full,y.full,cfg,bc.ext_halo,localpar)
    active.flux==w.F_conv[j] && active.sup==w.sup_if[j] || error("Production flux mismatch")
    rho,T = (st.rho[k]+st.rho[j])/2,(st.T[k]+st.T[j])/2
    kap = (w.kap_z[k]+w.kap_z[j])/2
    speed,r = st.w[j],st.r[j]
    pl,pr = w.Pambient_z[k],w.Pambient_z[j]
    p = (pl+pr)/2
    g = -sink[:momentum][:gravity][k]
    g==active.g && g>0 || error("Different gravity at face $k")
    area = face_area(r,true)
    mass = (w.dmθ[k]+w.dmθ[j])/2
    # TitanResidFast.jl TDC block. The momentum row here uses half the
    # adjacent masses, so its pressure drop is g M_dual / area.
    height = p/(rho*g)
    ell = cfg.convection.alpha_mlt/sqrt(1/height^2+1/r^2)
    jump = -g*mass/(area*p)
    delta0 = (lresp_frozen(x.d).del+lresp_frozen(y.d).del)/2
    omega = sqrt(g*delta0/(8height))
    a,b = lresp(x.d,omega),lresp(y.d,omega)
    frequency = face_response(w,k,a,b,cfg,bc.ext_halo,localpar)
    par = Archived.TDC.TDCPar(A_c=localpar.A_c,A_s=localpar.A_s,A_d=localpar.A_d)
    function old_geometry(left,right)
        gamma = (left.gam1+right.gam1)/2
        delta = (left.del+right.del)/2
        cp = (left.cp+right.cp)/2
        sup,_ = Archived.TDC.blob_sup(log(pr/pl),log(st.rho[j]/st.rho[k]),gamma,delta,jump)
        v,u = Archived.TDC.tdc_ay(ell,g,delta,height,cp,rho,kap,T,Titan.TDC.AC_CGS)
        flux = Archived.TDC.tdc_flux(speed,v,u,sup,ell,rho,cp,T,height,par)
        accel = Archived.TDC.tdc_local(speed,v,u,sup,ell,par)
        (;flux,accel,sup,delta,cp,gamma)
    end
    geometry = old_geometry(x.full,y.full)
    legacy = old_geometry(a,b)
    # Compare radiation stress gradients with the actual momentum force.
    # In particular a uniform radiation bath contributes to p but has
    # no pressure gradient. Do the difference before adding gas pressure.
    ml,mr = w.pθ[k],w.pθ[j]
    stress(i) = sum(w.f_edd[h,i]*st.E[h,i] for h in 1:st.ngroups)
    sl,sr = stress(k),stress(j)
    pl==ml+sl && pr==mr+sr || error("Different ambient pressure")
    row = (;step=st.step,face=k,r_cm=r,inner_K=st.T[k],outer_K=st.T[j],
        inner_rho=st.rho[k],outer_rho=st.rho[j],speed,g,mass,ml,mr,sl,sr,
        stress_accel=(sl-sr)*area/mass,radiation_accel=sink[:momentum][:radiation][k],
        material_accel=(ml-mr)*area/mass,pressure_accel=sink[:momentum][:pressure][k],
        height,ell,actual_ell=active.ell,jump,omega,omega_l=x.ω,omega_r=y.ω,
        flux=active.flux,frequency_flux=frequency.flux,geometry_flux=geometry.flux,
        legacy_flux=legacy.flux,accel=active.local_acc,legacy_accel=legacy.accel,
        legacy_cp=legacy.cp,legacy_delta=legacy.delta,legacy_gamma=legacy.gamma)
    all(isfinite,values(row)) || error("Nonfinite comparison at $(st.step), $k")
    row
end

function v1_faces(tables,root,pin,out,steps)
    verify_cloud_inputs(root,pin,steps)
    latest,cfg,bc = Experiment.restore(root)
    replay_tables(tables,cfg)
    L = Experiment.check_layout(latest,cfg)
    cfg.hydro.gravity === :newtonian && bc.ext_halo !== nothing || error("Expected cloud halo")
    mkdir(out)
    for step in steps
        st = archived_cloud_state(root,cfg,step)
        (;w,sink) = gas_endpoint(st,cfg,bc,L,st.nz-1)
        props = [parcel(w,k,cfg,bc.ext_halo,L.ng,L.ns) for k in 1:st.nz]
        for k in 1:st.nz-1
            row = compare_face(st,cfg,bc,w,sink,k,props[k],props[k+1])
            Experiment.append_row(joinpath(out,"faces.csv"),row)
        end
    end
    verify_cloud_inputs(root,pin,steps)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)>=5 || error("Expected TABLES RUN PIN NEW_OUT STEP ...")
    v1_faces(ARGS[1:4]...,parse.(Int,ARGS[5:end]))
end
