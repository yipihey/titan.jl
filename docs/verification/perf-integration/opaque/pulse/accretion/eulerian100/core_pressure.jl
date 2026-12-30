# Offline comparison under a common EOS revision. Never advance the checkpoint.
using Titan
using Titan.Constants: G_NEWTON, R_SUN
using Titan.IO: load_checkpoint
using Titan.Residuals: build_old_stage
using LinearAlgebra: BLAS

include(joinpath(pkgdir(Titan),"scripts","h2_inputs.jl"))

function measure(path,tables)
    st,cfg = load_checkpoint(path)
    @assert cfg.mesh.mode == :eulerian && cfg.mesh.geometry == :spherical
    @assert cfg.microphysics.kinetics == :primordial_coupled
    @assert st.r[1] == st.m[1] == st.u[1] == 0
    @assert all(diff(st.r) .> 0) && all(diff(st.m) .> 0)
    @assert cfg.microphysics.h2_tables_sha256 == tables.source_sha256
    old = build_old_stage(st,cfg)
    for k in 1:st.nz-1
        j = k+1
        r = st.r[j]
        dm = (old.dm[k]+old.dm[j])/2
        factor = 4pi*r^2/dm
        gravity = G_NEWTON*st.m[j]/r^2
        gas = factor*(old.p_gas[k]-old.p_gas[j])
        turb = factor*(old.P_turb[k]-old.P_turb[j])
        support = (gas+turb)/gravity
        @assert all(isfinite,(gravity,gas,turb,support)) && gravity>0
        println(join((st.nz,st.step,k,r/R_SUN,st.rho[k],st.T[k],st.u[j],old.p_gas[k],
                      old.P_turb[k],gravity,gas,turb,support),","))
    end
    flush(stdout)
end

@assert Threads.nthreads()==1 && length(ARGS)>1
BLAS.set_num_threads(1)
println("nz,step,shell,r_Rsun,rho,T,u,p_gas,p_turb,g_self,a_gas,a_turb,support")
tables = H2Inputs.load(first(ARGS))
foreach(p->measure(p,tables),ARGS[2:end])
