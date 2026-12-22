# Instantaneous work correction, evaluated without evolving the checkpoint.
include("audit_surface_inputs.jl")
include("../docs/verification/late/balance.jl")
using Titan.MeshMotion: graded_face
using Titan.Gravity: add_gravity_work!, halo_potential
using Titan.Residuals: EqLayout, eval_eos
using LinearAlgebra

function work_profile(root,out)
    bc,snapshot = audit_inputs(root)
    s,cfg = snapshot(3870)
    L = EqLayout(cfg)
    t = terms(s,bc;reconstruct=graded_face)
    dm = t.V .* s.rho
    R = zeros(L.neqn*(s.nz+1))
    add_gravity_work!(R,L,s.r,s.m,s.u,dm,t.F,bc.ext_halo)
    loss = R[L.it:L.neqn:s.nz*L.neqn]
    @assert isapprox(sum(loss),sum(t.adv)+sum(t.W);rtol=1e-10)
    @show sum(loss) extrema(loss) argmax(loss) argmin(loss)
    ispath(out) && error("Choose a new table")
    for k in 1:s.nz
        p,_,cs = eval_eos(s.rho[k],s.T[k],cfg;Y_nuc=view(s.Y_nuc,:,k),
                          x_chem=view(s.x_chem,:,k))
        # pV is a pressure energy scale, not the internal energy in an
        # ionizing gas. Use only to compare the local strength of the term.
        Experiment.append_row(out,(;k,r_rsun=s.r[k+1]/R_SUN,T=s.T[k],rho=s.rho[k],
            mach=max(abs(s.u[k]),abs(s.u[k+1]))/cs,loss_erg_s=loss[k],pV_erg=p*t.V[k],
            crossing_s=(s.r[k+1]-s.r[k])/cs,throughput_g_s=max(abs(t.F[k]),abs(t.F[k+1])),
            mass_g=dm[k]))
    end
end
@assert Threads.nthreads() == BLAS.get_num_threads() == 1
work_profile(ARGS...)
