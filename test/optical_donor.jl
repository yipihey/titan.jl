# Reconstruct the endpoint angular coefficients on a pinned interval.
# These snapshots do not supply the earlier implicit stage coefficients.
include("../scripts/cloud_surface.jl")
using Titan.Residuals: _face_tie, _thin_flux_over_c
using Titan.Residuals: _force_work, _face_work, _continuum_exchange, _radiation_face_energy, idx_E
using Titan.MultigroupRad: planck_group_fracs!, planck_dB_group_fracs!
using Titan.Constants: A_RAD
using LinearAlgebra: BLAS

function optical_budget(out,s,cfg,bc,L,w,sink,inner,outer)
    g=2
    @assert w.ur==w.uθ && cfg.radiation.compensated_exchange && w.E_lo==s.E_lo
    T=bc.T_rad_outer
    @assert T==cfg.radiation.t_cmb>0
    edges=cfg.radiation.edges_ev
    background=A_RAD*T^4*planck_group_fracs!(zeros(L.ng),T,L.ng,edges)[g]
    dipole=(4/3)*A_RAD*T^4*planck_dB_group_fracs!(zeros(L.ng),T,L.ng,edges)[g]
    edge=dipole-(4/3)*background
    function correction(j)
        # Keep the moment pressure on opaque faces and use the same
        # interpolation as the solver across the transition to streaming.
        wt=_face_tie(w,g,j,cfg.radiation)
        E=_radiation_face_energy(view(s.E,g,:),s.r,w.rcθ,s.u[j],j,s.nz)
        f=w.f_edd
        l,r=f[g,j-1],f[g,j]
        q=vefq(l,r,s.r[j-1],s.r[j],s.r[j+1],true)
        work=_face_work(w,j,l,r,l*s.E[g,j-1]/q,q*r*s.E[g,j],E,wt)
        w.Aθ[j]*s.u[j]*(E+edge)+work
    end
    previous=correction(inner+1)
    for k in inner+1:outer
        current=correction(k+1)
        E=s.E[g,k]
        κ=w.kap_E[g,k]
        q=_continuum_exchange(κ,E,w.emiss[g,k],E,E,1.,s.E_lo[g,k])
        force=_force_work(0.,k,s.nz,w.dmθ,w.uθ,w.chi_mom,w.Fθ,g,bc)
        Experiment.append_row(joinpath(out,"budget.csv"),
            (;s.step,k,continuum=-q*w.dmθ[k],line=w.Λ_line[g,k]*w.dVθ[k],
              work=-force,motion=previous-current,absorption_s=C_LIGHT*κ*s.rho[k],
              emitted=w.emiss[g,k]*w.dmθ[k],momentum_opacity=w.chi_mom[g,k+1],
              dm=w.dmθ[k],u=s.u[k+1],inner_u=s.u[k],inner_opacity=w.chi_mom[g,k],
              residual=sink[:residual][(k-1)*L.neqn+idx_E(L,g)]))
        previous=current
    end
end

function optical_donor(lit,root,out,first,last,inner,outer;budget=false)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    pin=joinpath(root,"pin","prefix.sha256")
    cfg=Titan.load_config(joinpath(root,"config.toml"))
    replay_tables(lit,cfg)
    @assert 0<inner<outer
    trial_replay(root,pin,out,first:last,outer;ir_snapshot=true) do s,model,bc,L,sink
        @assert cfg==model && L.ng==6 && bc.rad_outer==:cmb
        w=_resid_ws(Float64,s.nz,L.ng,L.ns,s.nnuc)
        @assert w.rθ==s.r && w.Eθ==s.E
        for k in inner:outer
            j=k+1
            h=sink[:h_edd][2,j]
            tie=_face_tie(w,2,j,cfg.radiation)
            target=C_LIGHT*_thin_flux_over_c(h,s.E[2,k],s.E[2,k+1])
            Experiment.append_row(joinpath(out,"faces.csv"),
                (;step=s.step,k,r=s.r[j],h,tie,target,stored=s.F[2,j],E=s.E[2,k]))
        end
        budget && optical_budget(out,s,cfg,bc,L,w,sink,inner,outer)
    end
    verify_cloud_inputs(root,pin,first:last)
end

budget = first(ARGS)=="--budget"
budget && popfirst!(ARGS)
optical_donor(ARGS[1:3]...,parse.(Int,ARGS[4:7])...;budget)
