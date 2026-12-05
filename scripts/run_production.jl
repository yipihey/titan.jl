# Production run driver (v2): 100 zones, 6 groups, TDC convection, primordial_coupled kinetics,
# NucNet + neutrinos + H2 ALI, from the ABN02 IC (benchmarks/abn02_popiii.jl).
# Config = configs/popiii_default.toml (all physics switches already as in production); the only
# overrides are run-control numbers (see below). Restartable: resumes from the latest
# <outdir>/ck/ck_*.h5 if present (the BoundarySpec/ExternalHalo is rebuilt from the IC, as it is not
# stored in checkpoints).
# 
#     julia -t 4 --project=. scripts/run_production.jl <outdir> [max_steps] [wall_limit_h] [ck_every] [snap_every]
#
# Explorer recording (v1 "Pop III explorer" data format): every `snap_every` steps (default 10) one frame is appended to
# <outdir>/export/frames.f32 (+ frames.json, track.csv rewritten atomically); every step one row goes to <outdir>/export/perf.csv.
# On restart from checkpoint step S, frames and perf rows with step > S are dropped first. Recording is write-only (the frame is
# one residual evaluation with a diagnostic sink; it never writes to the state); a failing frame is logged
# (RECERR) and the run continues. `snap_every = 0` switches recording off.
# 
# Log line per accepted step (STEP ...), plus CORE line every 10 steps. Hydrostatic-core
# definition (no existing one in code/tests): contiguous run of nodes from the centre with
# |u| < 0.1 c_s (zone EOS sound speed); M* = m, R* = r of the last such node.

using Printf
using Titan, Titan.Constants, Titan.Config, Titan.State, Titan.IO, Titan.Residuals
using Titan.NewtonKrylov, Titan.Trbdf2, Titan.PrimordialNet, Titan.ExplorerFrame
include(joinpath(@__DIR__, "..", "benchmarks", "abn02_popiii.jl"))

function latest_ck(dir)
    isdir(dir) || return nothing
    fs = sort(filter(f -> occursin(r"^ck_\d+\.h5$", f), readdir(dir)))
    isempty(fs) ? nothing : joinpath(dir, fs[end])
end

function main()
    outdir = ARGS[1]
    max_steps = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 200_000
    wall_h = length(ARGS) >= 3 ? parse(Float64, ARGS[3]) : 1e9
    ckdir = joinpath(outdir, "ck"); mkpath(ckdir)
    ck_every = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 100
    snap_every = length(ARGS) >= 5 ? parse(Int, ARGS[5]) : 10
    nz = 100
    prob = build_abn02_state(; nz, include_dm = true, include_convection = true,
                             include_h2_ali = true, include_nucnet = true, include_neutrinos = true,
                             integrator = :trbdf2, dt_init = 2.0e6, dt_max = 1.0e13,
                             newton_tol = 1e-6, dterr_rtol = 0.03)
    st, cfg, bc = prob.st, prob.cfg, prob.bc
    # run-control override: allow long run
    cfg = TitanConfig(mesh = cfg.mesh, hydro = cfg.hydro, radiation = cfg.radiation,
        microphysics = cfg.microphysics, convection = cfg.convection, output = cfg.output,
        solver = SolverConfig(integrator = cfg.solver.integrator, theta_be = 1.0,
            dt_init = cfg.solver.dt_init, dt_min = 1e-4, dt_max = cfg.solver.dt_max,
            t_stop = 1.0e14, max_steps = max_steps, newton_tol = cfg.solver.newton_tol,
            newton_max_iter = 25, max_retries = 40, dterr_rtol = cfg.solver.dterr_rtol,
            use_krylov = true, gmres_tol = 1e-3, gmres_max_iter = 40, nchunks = 1))
    validate_config(cfg)
    ck = latest_ck(ckdir)
    if ck !== nothing
        st, cfg_ck = load_checkpoint(ck)
        @printf("RESTART from %s step=%d t=%.9e dt_next=%.3e\n", ck, st.step, st.time, st.dt_next)
    end
    L = EqLayout(cfg)
    rec = snap_every > 0 ? recorder_open(joinpath(outdir, "export"); restart_step = st.step) : nothing
    nk = NKWorkspace(L.neqn, nz + 1; max_gmres = cfg.solver.gmres_max_iter)
    @printf("BANNER Titan v2 production run nz=%d ng=%d neqn=%d kinetics=%s conv=%s nuc=%s nu=%s ali=%s threads=%d outdir=%s\n",
        nz, cfg.radiation.ngroups, L.neqn, cfg.microphysics.kinetics, cfg.convection.enabled,
        cfg.microphysics.include_nucnet, cfg.microphysics.include_neutrinos,
        cfg.microphysics.include_h2_ali, Threads.nthreads(), outdir)
    flush(stdout)
    t0 = time()
    prev = copy(st)
    nfail = 0
    try
        while st.step < max_steps && st.time < cfg.solver.t_stop && (time() - t0) < wall_h * 3600
            prev = copy(st)
            rej0 = st.ctrl.n_reject_newton; rje0 = st.ctrl.n_reject_err
            tw = time()
            res = advance_step!(st, nk, cfg, bc, L)
            dtw = time() - tw
            if !res.ok
                @printf("FAIL step=%d t=%.9e dt_tried=%.3e mode=%s rej_newton=%d rej_err=%d wall=%.1fs\n",
                        st.step, st.time, res.dt_used, res.mode,
                        st.ctrl.n_reject_newton - rej0, st.ctrl.n_reject_err - rje0, dtw)
                save_checkpoint(joinpath(outdir, @sprintf("fail_state_%07d.h5", st.step)), prev, cfg)
                println("FAILED_STATE saved (last accepted state)"); flush(stdout)
                exit(3)
            end
            @printf("STEP %7d t=%.9e dt=%.3e mode=%s nit=%d err=%.3e rejN=%d rejE=%d rho_c=%.4e T_c=%.2f max|u|=%.3e wall=%.2fs\n",
                    st.step, st.time, res.dt_used, res.mode, res.niters, res.err_est,
                    st.ctrl.n_reject_newton - rej0, st.ctrl.n_reject_err - rje0,
                    st.rho[1], st.T[1], maximum(abs, st.u), dtw)
            rec === nothing || record_step!(rec, st, cfg, res, dtw, st.ctrl.n_reject_newton - rej0, st.ctrl.n_reject_err - rje0;
                                            bc, L, snap_every, log = s -> println(s))
            if st.step % 10 == 0
                cdiag = conduction_table_summary(st, cfg)      # diagnostic only: in-table zones with x_H+ < 0.99
                @printf("CONDTAB %7d n_partial_ion_in_table=%d max_Kcond_over_Krad=%.3e\n", st.step, cdiag[1], cdiag[2])
                c = core_MR(st, cfg)
                @printf("CORE %7d Mstar=%.4e Msun Rstar=%.4e cm (node %d) xH2_c=%.3e xHp_c=%.3e Tmax=%.2f\n",
                        st.step, c.M, c.R, c.j, size(st.x_chem, 1) >= I_H2 ? st.x_chem[I_H2, 1] : NaN, size(st.x_chem, 1) >= I_HP ? st.x_chem[I_HP, 1] : NaN, maximum(st.T))   # NaN when nspecies = 0
            end
            if st.step % ck_every == 0
                save_checkpoint(joinpath(ckdir, @sprintf("ck_%07d.h5", st.step)), st, cfg)
            end
            flush(stdout)
        end
    catch e
        println("EXCEPTION at step=", st.step, " t=", st.time, ": ", sprint(showerror, e, catch_backtrace()))
        save_checkpoint(joinpath(outdir, @sprintf("exc_state_%07d.h5", prev.step)), prev, cfg)
        flush(stdout)
        exit(4)
    end
    save_checkpoint(joinpath(ckdir, @sprintf("ck_%07d.h5", st.step)), st, cfg)
    @printf("DONE step=%d t=%.17e dt_next=%.17e hash=%s\n", st.step, st.time, st.dt_next, string(hash((st.rho, st.T, st.E, st.x_chem, st.u, st.r, st.w, st.Y_nuc)), base = 16))
end

main()
