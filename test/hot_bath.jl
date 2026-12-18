# Uniform radiation in an infalling sphere. The trial flux is exactly
# the moving frame dipole. Hence the outer row probes minus the angular
# target, up to roundoff in the transformation to the lab frame.
include("../scripts/background_balance.jl")
using LinearAlgebra: BLAS
@assert BLAS.get_num_threads()==Threads.nthreads()==1
cfg=Titan.load_config(only(ARGS))
@assert cfg.radiation.t_cmb==54.5 && cfg.radiation.matched_ir && cfg.radiation.reconstruct_ir
println("shells,tau,u,source_ratio,incident,boost,outer_row")
for n in (8,32,101), tau in (3.7e-10,1e-4), u in (0.,-294748.), ratio in (1.,0.99,1.01)
    (;R,L,E)=radiation_rows(n,tau,u,true;source_ratio=ratio,edges=cfg.radiation.edges_ev,
        transient_ir=true,angular=(;matched_ir=true,reconstruct_ir=true))
    row=R[n*L.neqn+idx_F(L,1)]
    println(join((n,tau,u,ratio,C_LIGHT*E/4,-(4/3)*u*E,row),','))
end
