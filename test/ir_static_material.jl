# Preserve the coefficients of the IR transfer equation in the actual
# 101-shell cloud. Keep the energy and momentum opacities distinct.
include("ir_schedule.jl")

function extract(lit,root,out,step="1021")
    k0=parse(Int,step)
    pin=joinpath(root,"pin","prefix.sha256")
    s,cfg,bc=verified_replay_context(root,pin,k0:k0)
    @assert s.step==k0 && s.nz==101 && Threads.nthreads()==BLAS.get_num_threads()==1
    replay_tables(lit,cfg)
    (;w,geo,χ,q,bath)=frozen_medium(s,cfg,bc)
    @assert cfg.radiation.slab_flux && cfg.radiation.reconstruct_ir && !ispath(out)
    for k in 1:s.nz
        j=k+1
        weight=k==s.nz ? 1. : _face_tie(w,1,j,cfg.radiation)
        Experiment.append_row(out,(;k,r=s.r[j],rho=s.rho[k],T=s.T[k],chi=χ[k],q=q[k],bath,
            km=w.chi_m[1,k],weight,energy=s.E[1,k],comoving=s.F[1,j],u=s.u[j]))
    end
    verify_cloud_inputs(root,pin,k0:k0)
end

extract(ARGS...)
