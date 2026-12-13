# Reconstruct the first-order parcel contrasts implied by the actual flux
# and buoyancy at each interior face. No transport coefficient is changed.
include("cloud_energy.jl")
include("verified_cloud.jl")
using Titan.TDC: tdc_local
using Titan.Residuals: _tdc_par
using Titan.Constants: G_NEWTON, A_RAD

function contrast_row(s,cfg,bc,w,k)
    j = k+1
    mean(x) = (x[k]+x[j])/2
    rho,T,cp,delta = mean(s.rho),mean(s.T),mean(w.cp_z),mean(w.del_z)
    speed,a,U = s.w[j],w.a_if[j],w.U_if[j]
    ell,sup = w.ell_if[j],w.sup_if[j]
    r = s.r[j]
    g = G_NEWTON*(s.m[j]+halo_mass(bc.ext_halo,r))/r^2
    min(a,ell,rho,T,g,delta)>0 || error("Invalid parcel at step $(s.step) face $k")
    par = _tdc_par(cfg)
    par.A_c == par.A_s == par.A_d == 1 || error("Expected unit TDC source coefficients")
    # theta = ΔT/T, positive for a warm rising parcel. The linearized
    # density deficit at constant pressure is delta*theta. At zero speed
    # the coefficient is defined but no convective heat crosses the face.
    half = cfg.convection.alpha_mlt/2
    cooling = 2U*speed/a
    theta = half*(sup-cooling)
    deficit = delta*theta
    buoyancy = a^2*(sup-cooling)/ell
    flux = w.F_conv[j]
    local_acc = tdc_local(speed,a,U,sup,ell,par)
    row = (;step=s.step,zone=k,time_s=s.time,r_cm=r,rho,T,cp,delta,g,speed,ell,a,U,sup,
           theta,deficit,buoyancy,local_acc,flux)
    all(isfinite,values(row)) || error("Nonfinite parcel at step $(s.step) face $k")
    row
end

function contrast_history(root,manifest,out,first,last; pressure=false, ambient=false, shells=1)
    verify_cloud_inputs(root,manifest,first,last)
    function observe(st,cfg,bc,w)
        cfg.hydro.gravity === :newtonian && bc.ext_halo !== nothing ||
            error("Expected the Newtonian pilot halo")
        path = joinpath(out,"contrast.csv")
        open(path,"a") do io
            for k in 1:st.nz-1
                row = contrast_row(st,cfg,bc,w,k)
                if pressure
                    # Keep the two local expansion points separate.
                    row = (;row...,T_inner=st.T[k],T_outer=st.T[k+1],
                           gas_inner=w.pθ[k],gas_outer=w.pθ[k+1],
                           eq_inner=A_RAD*st.T[k]^4,eq_outer=A_RAD*st.T[k+1]^4)
                end
                if ambient
                    # Use the exact pressure and response from the coupled
                    # residual. Reconstructing a radiation field at T_gas
                    # here would change the sign of some gradients.
                    row = (;row...,ambient_inner=w.Pambient_z[k],ambient_outer=w.Pambient_z[k+1],
                           gamma=(w.gam1_z[k]+w.gam1_z[k+1])/2,dr=w.rcθ[k+1]-w.rcθ[k],
                           dlnrho=log(st.rho[k+1]/st.rho[k]))
                end
                st.step == first && k == 1 && println(io,join(keys(row),","))
                println(io,join(values(row),","))
            end
        end
    end
    # The full profile check in gas_rates is independent of the saved range.
    energy_history(root,out,first,last,shells;observe)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    pressure = length(ARGS)==6 && ARGS[end]=="--pressure"
    length(ARGS)==5 || pressure || error("Expected RUN MANIFEST NEW_OUT FIRST LAST [--pressure]")
    contrast_history(ARGS[1:3]...,parse.(Int,ARGS[4:5])...;pressure)
end
