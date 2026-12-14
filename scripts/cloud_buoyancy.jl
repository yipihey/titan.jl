# Test the sensitivity of the existing pressure operator to a spatially
# constant isotropic stress. Read the actual radiation force independently.
include("cloud_parcel_limits.jl")
using Titan.Constants: A_RAD
using Titan.Residuals: _radiation_moments

function stress_probe(st,cfg,bc,L,out)
    cfg.hydro.gravity===:newtonian && cfg.convection.fb_eps==0 &&
        bc.ext_halo!==nothing || error("Expected the fixed cloud with halo")
    (;w,sink) = cloud_snapshot(st,cfg,bc,L)
    st.T==w.Tθ && st.rho==w.dθ && st.w==w.wθ && st.x_chem==w.xθ &&
        st.E==w.Eθ && st.F==w.Fθ || error("Nonzero update at step $(st.step)")
    halo = bc.ext_halo
    par = _tdc_par(cfg)
    Tb = bc.T_rad_outer>=0 ? bc.T_rad_outer : cfg.radiation.t_cmb
    bath = A_RAD*Tb^4/3
    z = map(1:st.nz) do k
        x = parcel(w,k,cfg,halo,L.ng,L.ns)
        frozen = lresp_frozen(x.d;include_rad=false)
        stress,energy = _radiation_moments(w.f_edd,w.Eθ,k)
        gas = w.pθ[k]
        gas+stress==w.Pambient_z[k] && gas==frozen.P ||
            error("Inconsistent pressure at $(st.step) zone $k")
        ir = w.f_edd[1,k]*w.Eθ[1,k]
        row = (;step=st.step,zone=k,gas,stress,energy,ir,turb=sink[:P_turb][k],
               gamma=x.full.gam1,frozen=frozen.gam1,delta=x.full.del,cp=x.full.cp,
               dm=w.dmθ[k],rho=st.rho[k],T=st.T[k],bath)
        all(isfinite,values(row)) || error("Nonfinite zone")
        Experiment.append_row(joinpath(out,"zones.csv"),row)
        (;x=x.full,frozen,gas,ambient=gas+stress)
    end
    for k in 1:st.nz-1
        j = k+1
        i,o = z[k],z[j]
        a = face_response(w,k,i.x,o.x,cfg,halo,par)
        a.flux==w.F_conv[j] && a.sup==w.sup_if[j] || error("Inconsistent reference")
        extra = face_response(w,k,i.x,o.x,cfg,halo,par;
                              ambient=(i.ambient+bath,o.ambient+bath))
        # An idealized transparent limit, retaining the frozen material
        # derivatives on BOTH sides of the bath comparison.
        function test(B)
            f = parcel_geometry(w,k,i.frozen,o.frozen,cfg,halo;
                                ambient=(i.gas+B,o.gas+B))
            f.δ*f.sup
        end
        m = sink[:momentum]
        force = 0.
        for g in 1:L.ng
            force += w.chi_mom[g,j]*w.Fθ[g,j]/C_LIGHT
        end
        force==m.radiation[k] || error("Radiative acceleration mismatch")
        row = (;step=st.step,face=k,r=st.r[j],dr=w.rcθ[j]-w.rcθ[k],speed=st.w[j],
               grav=m.gravity[k],pressure=m.pressure[k],force,
               ir_force=w.chi_mom[1,j]*w.Fθ[1,j]/C_LIGHT,
               drive=a.delta*a.sup,shift=extra.delta*extra.sup,
               flux=a.flux,shift_flux=extra.flux,gas=test(0.),gas_bath=test(bath))
        all(isfinite,values(row)) || error("Nonfinite face")
        Experiment.append_row(joinpath(out,"faces.csv"),row)
    end
end

function stress_history(tables,root,pin,steps,out;replay=nothing)
    mkdir(out)
    pinned_snapshots(tables,root,pin,steps;replay) do st,cfg,bc,L
        stress_probe(st,cfg,bc,L,out)
    end
end
