# Isolate the pressure in the buoyancy gradient and the eddy opacity.
# Retain the v2 parcel derivatives, velocity and chemistry in each comparison.
include("cloud_energy.jl")
using Titan.Residuals: _tdc_face_geom_sup, _tdc_par
using Titan.TDC: tdc_flux, tdc_ay, tdc_local
using Titan.Constants: A_RAD
using Titan.MultigroupRad: planck_dB_group_fracs!

# V1 averaged the two opacities in each band before combining bands
# at the face temperature. Compare its default harmonic interface with
# the actual v2 flux-row interface, retaining the same zone inputs.
function eddy_means(w,k,T,cfg)
    j = k+1
    isinf(w.kcond[k]) && isinf(w.kcond[j]) ||
        error("Photon-only comparison requires negligible conduction (infinite conductive opacity)")
    ng = size(w.Eθ,1)
    weights = zeros(ng)
    planck_dB_group_fracs!(weights,T,ng,cfg.radiation.edges_ev)
    face = harmonic = 0.
    for g in 1:ng
        χ = 2 / (1/w.chi_m[g,k] + 1/w.chi_m[g,j])
        face += weights[g]/w.avchi[g,j]
        harmonic += weights[g]/χ
    end
    sum(weights)/face,sum(weights)/harmonic
end

function pressure_probe(st,cfg,bc,w,k)
    j = k+1
    function pressures(i)
        gas = w.pθ[i]
        eq = A_RAD*st.T[i]^4/3
        rad = zero(gas)
        for g in axes(st.E,1)
            rad += w.f_edd[g,i]*st.E[g,i]
        end
        (;gas,eq,rad)
    end
    a,b = pressures(k),pressures(j)
    par = _tdc_par(cfg)
    temp = (st.T[k]+st.T[j])/2
    cp = (w.cp_z[k]+w.cp_z[j])/2
    kap = (w.kap_z[k]+w.kap_z[j])/2
    speed = st.w[j]
    function face(p,q,opacity)
        active,rho,_,g,H,δ,sup = _tdc_face_geom_sup(
            st.r[j],w.rcθ[j]-w.rcθ[k],w.mθ[j],st.rho[k],st.rho[j],p,q,w.eθ[k],w.eθ[j],
            w.gam1_z[k],w.gam1_z[j],w.del_z[k],w.del_z[j],bc.ext_halo,cfg,true)
        active || error("Expected positive gravity")
        ell = cfg.convection.alpha_mlt*H
        v,U = tdc_ay(ell,g,δ,H,cp,rho,opacity,temp)
        F = tdc_flux(speed,v,U,sup,ell,rho,cp,temp,H,par)
        acc = tdc_local(speed,v,U,sup,ell,par)
        (;sup,F,acc,H,loss=2U*speed/v)
    end
    original(κ) = face(a.gas+a.eq,b.gas+b.eq,κ)
    evolved(κ) = face(a.gas+a.rad,b.gas+b.rad,κ)
    eq,field = original(kap),evolved(kap)
    flux_mean,harm = eddy_means(w,k,temp,cfg)
    actual = hasproperty(w,:Pambient_z) ? field : eq
    actual.F == w.F_conv[j] && actual.sup == w.sup_if[j] ||
        error("Baseline differs from the saved operator at step $(st.step), face $j")
    row = (;step=st.step,zone=k,gas_lo=a.gas,gas_hi=b.gas,eq_lo=a.eq,eq_hi=b.eq,
           rad_lo=a.rad,rad_hi=b.rad,H_eq=eq.H,H_field=field.H,
           sup_eq=eq.sup,sup_field=field.sup,loss_eq=eq.loss,loss_field=field.loss,
           flux_eq=eq.F,flux_field=field.F,acc_eq=eq.acc,acc_field=field.acc,
           kap_zone=kap,kap_face=flux_mean,kap_harm=harm,
           flux_eq_face=original(flux_mean).F,flux_eq_harm=original(harm).F,
           flux_field_face=evolved(flux_mean).F,flux_field_harm=evolved(harm).F)
    all(isfinite,values(row)) || error("Nonfinite pressure comparison")
    row
end

function pressure_history(root,out,first,last,n)
    function observe(st,cfg,bc,w)
        w.Eθ == st.E || error("Expected an endpoint radiation field")
        for k in 1:n
            Experiment.append_row(joinpath(out,"pressure.csv"),pressure_probe(st,cfg,bc,w,k))
        end
    end
    energy_history(root,out,first,last,n;observe)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==5 || error("Expected RUN NEW_OUT FIRST LAST SHELL_COUNT")
    pressure_history(ARGS[1:2]...,parse.(Int,ARGS[3:end])...)
end
