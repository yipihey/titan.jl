# Differentiate only the LW angular sweep in the nonlocal part of
# the restricted Jacobian. The local part already contains the gas,
# force, advection, mechanical and time terms at fixed angular factors.
using Titan.BezierVEF: bezier_eddfac!
using Titan.MultigroupRad: vefq
using Titan.Residuals: _thin_flux_over_c, _outer_flux_over_c, _angular_coefficients,
    _radiation_face_energy, _work_pressure, _thin_work_pressure

function lw_system(st,x,cfg,bc,L,::Val{:response})
    b=lw_system(st,x,cfg,bc,L,true)
    n=st.nz
    dir=zeros(L.neqn*(n+1))
    dir[b.indices[1:n]].=1
    sc=compute_scales(st,cfg;dt=x.dt)
    local_lw_jv!(similar(dir),dir,st,x,sc,cfg,bc,L)
    D=Titan.NewtonKrylov._NKJvDual
    w=_resid_ws(D,n,L.ng,L.ns,st.nnuc)
    # The two angular coefficients are local before the ray sweep.
    # Seeding every shell stores its own pair of energy derivatives.
    coeff=[_angular_coefficients(w.dθ[k],w.Tθ[k],w.Eθ[3,k],w.chi_m[3,k],
             w.kap_P[3,k],w.emiss[3,k],w.sig_s_m[3,k],nothing) for k in 1:n]
    add_lw_angles!(b.J,st,cfg,bc,w,coeff)
    b
end

function add_lw_angles!(J,st,cfg,bc,w,coeff)
    @assert cfg.mesh.mode==:eulerian && bc.rad_inner==:reflect && bc.rad_outer==:cmb
    @assert cfg.radiation.t_cmb==54.5
    n=st.nz
    D=eltype(w.rθ)
    r=value.(w.rθ)
    rr=D.(r)
    rc=value.(w.rcθ)
    area=value.(w.Aθ)
    u=value.(w.uθ)
    mass=value.(w.dmθ)
    E=value.(w.Eθ[3,:])
    chi=D.(value.(first.(coeff)))
    source=D.(value.(last.(coeff)))
    f,h=similar(chi),similar(rr)
    work=similar(rr)
    # Incident LW intensity and its dipole vanish at this bath temperature.
    # Test moment values against the complete sweep as well as its Jv.
    for column in 1:n
        chi[column],source[column]=coeff[column]
        res=bezier_eddfac!(f,h,rr,chi,source;inner_reflect=true,outer_reflect=false,spherical=true)
        if column==1
            @assert value.(h)==value.(w.h_edd[3,:])
            @assert value.(f)==value.(w.f_edd[3,:])
            @assert value(res.g_out)==value(w.g_out[3])
        end
        chi[column]=value(chi[column])
        source[column]=value(source[column])
        work[1]=area[1]*u[1]*(f[1]*E[1])
        work[end]=area[end]*u[end]*(f[end]*E[end])
        for j in 2:n
            l=j-1
            tau=(value(w.dθ[l]*w.chi_m[3,l])*(r[j]-r[l])+
                 value(w.dθ[j]*w.chi_m[3,j])*(r[j+1]-r[j]))/2
            tie=flux_tie_weight(tau,cfg.radiation.flux_tie_lo,cfg.radiation.flux_tie_hi)
            q=vefq(f[l],f[j],r[l],r[j],r[j+1],true)
            left=f[l]*E[l]/q
            right=q*f[j]*E[j]
            donor=_radiation_face_energy(E,r,rc,u[j],j,n)
            thin=_thin_work_pressure(f[l],f[j],rc[l],r[j],rc[j],donor)
            pressure=_work_pressure(left,right,mass[l],mass[j],thin,tie)
            work[j]=area[j]*u[j]*pressure
            # Only angular partials. The local Jacobian includes the
            # derivatives of the optical-depth weight and the donor.
            term=area[j]*((1-tie)*(right-left)-tie*_thin_flux_over_c(h[j],E[l],E[j]))
            J[n+j,column]+=ForwardDiff.partials(term,1)
        end
        for k in 1:n
            J[k,column]+=ForwardDiff.partials(work[k+1]-work[k],1)
        end
        outer=-C_LIGHT*_outer_flux_over_c(res.g_out,st.E[3,n],0.)
        J[end,column]+=ForwardDiff.partials(outer,1)
    end
end
