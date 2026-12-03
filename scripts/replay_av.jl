# Replay acceptance for the tensor AV: load an exception/failure state and take N steps.  Usage:
#   julia -t 8 --project=. scripts/replay_av.jl <state.h5> [nsteps=13]
using Printf
using Titan, Titan.Constants, Titan.Config, Titan.State, Titan.IO, Titan.Residuals, Titan.NewtonKrylov, Titan.Trbdf2, Titan.Driver
include(joinpath(@__DIR__, "..", "benchmarks", "abn02_popiii.jl"))
nsteps = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 13
prob = build_abn02_state(; nz = 100, include_dm = true, include_convection = true, include_h2_ali = true,
    include_nucnet = true, include_neutrinos = true, integrator = :trbdf2, dt_init = 2.0e6, dt_max = 1.0e13,
    newton_tol = 1e-6, dterr_rtol = 0.03)
cfg0, bc = prob.cfg, prob.bc
cfg = TitanConfig(mesh = cfg0.mesh, hydro = cfg0.hydro, radiation = cfg0.radiation, microphysics = cfg0.microphysics,
    convection = cfg0.convection, output = cfg0.output,
    solver = SolverConfig(integrator = cfg0.solver.integrator, theta_be = 1.0, dt_init = cfg0.solver.dt_init, dt_min = 1e-4,
        dt_max = cfg0.solver.dt_max, t_stop = 1.0e14, max_steps = 10^6, newton_tol = cfg0.solver.newton_tol,
        newton_max_iter = 25, max_retries = 40, dterr_rtol = cfg0.solver.dterr_rtol, use_krylov = true, gmres_tol = 1e-3,
        gmres_max_iter = 40, nchunks = 1))
validate_config(cfg)
# Checkpoints written before the AV port carry `av_coeff`/`av_linear`/`av_zone_width` in their stored TOML (no legacy aliases in the parser):
# replay a COPY whose config attribute has those lines replaced by the new keys (state arrays untouched).
using HDF5
ckpath = joinpath(mktempdir(), basename(ARGS[1])); cp(ARGS[1], ckpath)
h5open(ckpath, "r+") do f
    t = read_attribute(f, "config_toml")
    if occursin("av_coeff", t)
        t = replace(t, r"av_coeff = [^\n]*\n" => "av_zone = 2.0\ncq1 = 0.0\ncq2 = 1.0\ncqvis = 1.3333333333333333\n")
        t = replace(t, r"av_linear = [^\n]*\n" => "")
        t = replace(t, r"av_zone_width = [^\n]*\n" => "")
        delete_attribute(f, "config_toml"); write_attribute(f, "config_toml", t)
    end
end
st, _ = load_checkpoint(ckpath)
@printf("LOADED step=%d t=%.9e dt_next=%.3e  hydro=%s\n", st.step, st.time, st.dt_next, cfg.hydro)
L = EqLayout(cfg); nk = NKWorkspace(L.neqn, st.nz + 1; max_gmres = cfg.solver.gmres_max_iter)
for i in 1:nsteps
    rej0 = st.ctrl.n_reject_newton; rje0 = st.ctrl.n_reject_err
    tw = time(); res = advance_step!(st, nk, cfg, bc, L); dtw = time() - tw
    @printf("REPLAY %2d ok=%s step=%d dt=%.3e mode=%s nit=%d err=%.3e rejN=%d rejE=%d max|u|=%.3e wall=%.1fs\n", i, res.ok, st.step,
            res.dt_used, res.mode, res.niters, res.err_est, st.ctrl.n_reject_newton - rej0, st.ctrl.n_reject_err - rje0, maximum(abs, st.u), dtw)
    res.ok || break
end
