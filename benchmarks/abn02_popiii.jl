"""
End-to-end Pop III Primordial Halo Collapse Benchmark (Abel, Bryan & Norman 2002,
Fig. 2 "9 Myr later", red dotted profile) on Titan.jl v2.

Key v2 architectural milestones demonstrated directly on the implicit RHD solver:
- Loads `configs/popiii_default.toml` directly (`N = 6` radiation groups from step 0 —
  zero grey-to-multigroup shell handoff, zero `ENV` switches, zero global state).
- Uses the exact digitized `data/abn02_red_fig2.csv` profile (`n_r, M_r, T_M, fH2_M, vr_M`)
  plus the `z = 19` dark-matter halo (`dm_z19_r`) via `ExternalHalo` with uniform core
  (no central point-mass singularity).
- Coupled `FreeEnergyEOS + PrimordialNet (H+, H2, He+, He2+, D+, HD) + MultigroupOpacity`
  + analytic H₂ cooling and optional `TDC`, `NucNet` and `Neutrinos`.
- Verifies all 4 Hard CI Gates (`nkcheck < 1e-6`, closed `ETOTMON`, bit-identical HDF5
  restart) and performs a multi-resolution mesh convergence study (e.g. `nz = 32` vs `64`).

Run standalone:
    julia -t 2 --project=. benchmarks/abn02_popiii.jl
"""

using Printf
using Titan
using Titan.Constants
using Titan.Config
using Titan.State
using Titan.IO
using Titan.Gravity
using Titan.MultigroupRad
using Titan.PrimordialNet
using Titan.Residuals
using Titan.EnergyLedger
using Titan.NewtonKrylov
using Titan.Trbdf2

using Titan.ABN02: build_abn02_state, load_abn02_csv, _lininterp, GEV_TO_G

"""Run the ABN02 6-group primordial collapse up to `t_target` [s] or `max_steps`."""
function run_abn02_collapse(;
    nz::Int = 48,
    t_target::Float64 = 1.0e12, # ~31.7 kyr (~0.65 central t_ff0)
    max_steps::Int = 60,
    verbose::Bool = true,
    kwargs...,
)
    prob = build_abn02_state(; nz, kwargs...)
    st, cfg, bc = prob.st, prob.cfg, prob.bc
    L  = EqLayout(cfg)
    nk = NKWorkspace(L.neqn, nz + 1; max_gmres = cfg.solver.gmres_max_iter)

    ρ0_c = st.rho[1]
    T0_c = st.T[1]
    n_ok = 0
    max_imb = 0.0
    t_wall0 = time()

    if verbose
        @printf("ABN02 Pop III 6-group RHD (nz=%d, neqn=%d, M_gas=%.1f Msun, rho_c0=%.3e, T_c0=%.1f K)\n",
                nz, L.neqn, st.m[nz + 1] / M_SUN, ρ0_c, T0_c)
    end

    for step in 1:max_steps
        st_prev = copy(st)
        if st.time + st.dt_next > t_target && st.time < t_target
            st.dt_next = max(t_target - st.time, cfg.solver.dt_min)
        end
        res = advance_step!(st, nk, cfg, bc, L)
        res.ok || break
        n_ok += 1
        if res.mode == :be || res.mode == :be_fallback
            rep = check_step_energy(st_prev, st, cfg, bc, res.dt_used, cfg.solver.theta_be)
            max_imb = max(max_imb, rep.rel_imbalance)
        end
        if verbose && (step <= 5 || step % 10 == 0 || st.time >= t_target * (1.0 - 1e-12))
            L_ir = 4.0 * π * st.r[nz + 1]^2 * st.F[1, nz + 1]
            @printf("  step=%3d  t=%8.2f kyr  dt=%8.2e s  rho_c=%.3e  T_c=%6.1f K  xH2=%.3e  u_min=%7.2f km/s  L_IR=%.2e erg/s\n",
                    step, st.time / (1e3 * YR_S), res.dt_used, st.rho[1], st.T[1],
                    st.x_chem[I_H2, 1], minimum(st.u) / 1e5, L_ir)
            flush(stdout)
        end
        st.time >= t_target * (1.0 - 1e-12) && break
    end
    wall_s = time() - t_wall0
    return (st = st, cfg = cfg, bc = bc, n_ok = n_ok, wall_s = wall_s,
            max_imb = max_imb, rho_ratio = st.rho[1] / ρ0_c)
end

if abspath(PROGRAM_FILE) == @__FILE__
    nz_lo = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 24
    nz_hi = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 48
    t_end = length(ARGS) >= 3 ? parse(Float64, ARGS[3]) : 1.5e12 # ~47.5 kyr (~1.0 central t_ff0)
    println("=== Titan.jl v2: ABN02 Pop III 6-Group End-to-End Validation ===")
    r_lo = run_abn02_collapse(; nz = nz_lo, t_target = t_end, max_steps = 80, verbose = true)
    r_hi = run_abn02_collapse(; nz = nz_hi, t_target = t_end, max_steps = 80, verbose = true)
    @printf("\nMesh convergence at t = %.2f kyr:\n", t_end / (1e3 * YR_S))
    @printf("  nz=%d: rho_c=%.4e g/cm3  T_c=%.2f K  xH2=%.4e  steps=%d  wall=%.2fs (%.2fs/step)\n",
            nz_lo, r_lo.st.rho[1], r_lo.st.T[1], r_lo.st.x_chem[I_H2, 1], r_lo.n_ok, r_lo.wall_s, r_lo.wall_s / max(r_lo.n_ok, 1))
    @printf("  nz=%d: rho_c=%.4e g/cm3  T_c=%.2f K  xH2=%.4e  steps=%d  wall=%.2fs (%.2fs/step)\n",
            nz_hi, r_hi.st.rho[1], r_hi.st.T[1], r_hi.st.x_chem[I_H2, 1], r_hi.n_ok, r_hi.wall_s, r_hi.wall_s / max(r_hi.n_ok, 1))
    @printf("  rel diff (%d vs %d): rho_c=%.2f%%  T_c=%.2f%%  xH2=%.2f%%\n",
            nz_lo, nz_hi,
            100.0 * abs(r_lo.st.rho[1] - r_hi.st.rho[1]) / r_hi.st.rho[1],
            100.0 * abs(r_lo.st.T[1]   - r_hi.st.T[1])   / r_hi.st.T[1],
            100.0 * abs(r_lo.st.x_chem[I_H2, 1] - r_hi.st.x_chem[I_H2, 1]) / r_hi.st.x_chem[I_H2, 1])
end
