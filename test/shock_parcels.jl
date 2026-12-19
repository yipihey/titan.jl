# Evaluate only accepted checkpoints, using the solver's parcel coefficients.
include("../scripts/cloud_surface.jl")
include("../scripts/parcel_response.jl")
using LinearAlgebra: BLAS
using Titan.Constants: L_SUN
using Titan.TDC: parcel_terms

function profile(s,cfg,bc,L,sink,out,lo,hi)
    w=_resid_ws(Float64,s.nz,L.ng,L.ns,s.nnuc)
    @assert w.wθ==s.w && w.rθ==s.r && w.Tθ==s.T && w.dθ==s.rho
    par=_tdc_par(cfg)
    α=cfg.convection.alpha_mlt
    τ=zeros(s.nz+1)
    for k in s.nz:-1:1
        τ[k]=τ[k+1]+sink[:kapR][k]*s.rho[k]*(s.r[k+1]-s.r[k])
    end
    photo=findlast(>(2/3),τ)
    @assert lo<photo<=hi+1
    props(i)=(;gam1=w.gam1_z[i],del=w.del_z[i],cp=w.cp_z[i])
    for k in lo:hi
        j=k+1
        f=face_response(w,k,props(k),props(j),cfg,bc.ext_halo,par)
        @assert f.sup==w.sup_if[j] && f.flux==sink[:F_conv][j] && f.ell==w.ell_if[j]
        p=parcel_terms(s.w[j],f.a,f.U,f.sup,f.ell,f.delta,α)
        area=w.Aθ[j]
        row=(;step=s.step,k,r=s.r[j],tau=τ[j],next_tau=τ[j+1],
            conv=f.flux*area/L_SUN,rad=sum(view(s.F,:,j))*area/L_SUN,
            rho_in=s.rho[k],rho_out=s.rho[j],T_in=s.T[k],T_out=s.T[j],
            P_in=w.Pambient_z[k],P_out=w.Pambient_z[j],cs_in=w.cs_z[k],cs_out=w.cs_z[j],
            u=s.u[j],speed=s.w[j],f.cp,f.delta,f.ell,f.sup,f.loss,p.theta,p.deficit,
            p.drive,p.renewal,p.radiative,f.local_acc,spacing=w.rcθ[j]-w.rcθ[k],
            pressure=sink[:momentum].pressure[k],gravity=sink[:momentum].gravity[k],
            viscosity=sink[:momentum].viscosity[k],mdot=w.dmdt[j])
        @assert all(isfinite,values(row))
        Experiment.append_row(joinpath(out,"faces.csv"),row)
    end
end

function sample(tables,root,out,first,last,lo,hi)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    cfg=Titan.load_config(joinpath(root,"config.toml"))
    replay_tables(tables,cfg)
    pin=joinpath(root,"pin","prefix.sha256")
    trial_replay(root,pin,out,first:last,hi;ir_snapshot=true) do s,model,bc,L,sink
        @assert cfg==model && 0<lo<=hi<s.nz
        profile(s,cfg,bc,L,sink,out,lo,hi)
    end
    verify_cloud_inputs(root,pin,first:last)
end

sample(ARGS[1:3]...,parse.(Int,ARGS[4:7])...)
