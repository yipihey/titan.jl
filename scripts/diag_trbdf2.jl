# Why does the first TR-BDF2 attempt fall back to BE?  julia -t 4 --project=. scripts/diag_trbdf2.jl [ck.h5]
using Printf
using Titan, Titan.Constants, Titan.Config, Titan.State, Titan.IO, Titan.Residuals, Titan.NewtonKrylov, Titan.Trbdf2
include(joinpath(@__DIR__, "..", "benchmarks", "abn02_popiii.jl"))
prob = build_abn02_state(; nz = 100, include_dm = true, include_convection = true, include_h2_ali = true,
    include_nucnet = true, include_neutrinos = true, integrator = :trbdf2, dt_init = 2.0e6,
    dt_max = 1.0e13, newton_tol = 1e-6, dterr_rtol = 0.03)
st, cfg, bc = prob.st, prob.cfg, prob.bc
L = EqLayout(cfg); nk = NKWorkspace(L.neqn, st.nz + 1; max_gmres = 40)
dt = 2.0e6; G = Trbdf2.GAMMA
st_n = copy(st); st_g = copy(st)
old_n = build_old_stage(st_n, cfg)
st_g.r .= st_n.r .+ st_n.u .* (G * dt)
cfg_fb(e) = NewtonKrylov._cfg_with_fbeps(cfg, e)
for (lab, c) in (("stage1 fb_eps=0 (core only)", cfg),)
    t = @elapsed r = NewtonKrylov._newton_solve_core!(st_g, old_n, nk, c, bc, L, G * dt, 0.5)
    @printf("%s: converged=%s niters=%d dmax=%.3e trueres=%.3e  (%.1fs)\n", lab, r.converged, r.niters, r.dmax, r.trueres, t)
end
# if it converged, test stage 2 and error estimate
copyto!(st_g, st_n); st_g.r .= st_n.r .+ st_n.u .* (G * dt)
t = @elapsed r1 = newton_solve!(st_g, old_n, nk, cfg, bc, L, G * dt, 0.5)
@printf("stage1 newton_solve! (with fb continuation): converged=%s niters=%d (%.1fs)\n", r1.converged, r1.niters, t)
if r1.converged
    stt = copy(st_g); stt.r .= st_g.r .+ st_g.u .* ((1 - G) * dt)
    os = Trbdf2.combine_bdf2_old(st_n, st_g, cfg)
    println("combine_bdf2_old returned nothing? ", os === nothing)
    if os !== nothing
        t = @elapsed r2 = newton_solve!(stt, os, nk, cfg, bc, L, Trbdf2.C2 * dt, 1.0)
        @printf("stage2: converged=%s niters=%d (%.1fs)\n", r2.converged, r2.niters, t)
        r2.converged && @printf("err_est=%.3e\n", Trbdf2.estimate_error(st_n, st_g, stt, cfg))
    end
end
println("DIAG DONE")
