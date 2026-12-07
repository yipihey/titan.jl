# Titan.jl v2 → production: plan to replace `popiii-proto`

Base: `v2-r5` (924533a, full suite EXIT 0). Integration branch: `v2-prod`.
Work branches `v2-prod-<topic>` are merged into `v2-prod` only after review and a full
suite pass on the *merged* tree. Retiring `popiii-proto` is Tom's decision (M6).

## Unification rules (apply to every change)

1. One model per physics: one EOS (`FreeEnergyEOS`), one model atom per ion
   (`ModelAtom`), one rate per reaction, one opacity path, one convection model (TDC),
   one solver (matrix-free Newton–GMRES on the TR-BDF2 stages). A table or cache is
   allowed only as an accuracy-gated evaluation of the same model.
2. No new config switches. A change that removes a switch or a duplicate path is
   preferred to one that adds an option. Existing fallbacks (`ng = 0` rate fits,
   `kinetics` modes other than `primordial_coupled`) are candidates for deletion, not
   extension.
3. No clamps, floors, regime gates, lagged inputs or invented fits. Positivity by choice
   of unknowns. Discontinuous published fits are reported, never smoothed by hand.
4. Solver changes leave the discrete solution unchanged. `nkcheck` (FD J·v on every
   row) is an acceptance gate for every change to a residual.
5. Tests assert published numbers or exact identities (conservation, bit-identity,
   order of convergence). Self-consistency checks are labelled as such.
6. Failure is a step rejection with a typed reason, never `error()` inside a residual
   and never a silently accepted state.

## Milestones and acceptance gates

### M1 — unified model, no hard errors (wave 1)
| Item | Change | Gate |
|---|---|---|
| A1 | `:primordial_coupled` with Z > 0: metals take their ionization from the same `FreeEnergyEOS` at the kinetic n_e; delete the hard error at `Residuals.jl:157–162` | Z = 0 bit-identical; Z = 1e-4, 0.02 states: P, e, n_e continuous in Z→0; nkcheck |
| A2 | EOS non-convergence → typed exception → step rejection (dt cut) in the stage driver | forced-failure test rejects and recovers; no `error()` reachable from a residual |
| B1 | Ground-state collisional ionization: Voronov (1997) for H I, He I, He II in the atom and in the reference rates (Johnson 1972 for n ≥ 2 only) | CR atom → Saha at high n_e to 1e-10; coronal limit vs Voronov table |
| B2 | H⁻ attachment: single Milne route (John 1988 cross-section); delete the `ng = 0` fit path if nothing but tests needs it | detailed balance vs Saha H⁻ to 1e-3; nkcheck at T = 6000 K |
| B3 | Report (no code) on remaining discontinuous fits: `k_hm_hp_h2p` 8000 K, Seaton Gaunt g = 0.1 | list with size of jump and the published alternative |
| C1 | Production run script: 100 zones, 6 groups, TDC, coupled kinetics, NucNet, from the ABN02 IC; detached, restartable | runs; report M*(t), dt history, failure modes, cost per step by component |
| C2 | Explain the 0.099 dex n_H mismatch of the ABN02 IC | identified cause; fix or documented |
| D1 | `test/test_production_gates.jl`: nkcheck on the full production config at 3 epochs; restart bit-identity over ≥ 50 steps; semismooth exact-FB solve == pre-change solution; TR-BDF2 order = 2 | all green in the suite |

### M2 — robustness and cost (wave 2, driven by C1 findings)
- Fix each failure mode found by C1 at its root (rule 3 and 4 apply).
- Profile: EOS (`eos_lte_up` 1.3 ms path), atom solve, residual AD. Target ≤ 1.5× the
  `popiii-proto` wall time per step at 100 zones, 6 groups, by caching exact
  intermediate results (no approximation change).
- Hydrogen plasma phase transition: branch selection by minimum free energy, stated in
  the docs; continuity test across the coexistence line.

### M2 status (7 Dec 2026)
Measured profile at 100 zones, 43 equations (steps 1402–1405 of the production run): 85 % of a step was
preconditioner assembly (coloured dual passes; TDC response 51 %, EOS 34 %), linear algebra < 1 %.
Merged (full suite EXIT 0 on c1bdc63):
- Band assembly in 5 dual passes instead of 30 (chunk 43), response-Hessian chunk 4: −30 % wall, bit-identical.
- `Z < 1` clamp removed from `f_ie_pc00`: it made the ion-electron term discontinuous at zbar = 1 − ε and
  caused the `metal_ions_fixed_hhe` convergence errors.
- EOS zero-partial skip also in the θ ≠ 1 stage: bit-identical.
- Metal-ion solve started by regula falsi (Illinois) on the same bracket: 47 → 4 evaluations per zone.
- One definition of the Newton row weights (`_row_weights`); the F_g rows carry the same empty-group weight
  as the E_g rows (1e-10 of the total). Removes the step-1406 stall (E₃ ≈ 1e-16 ΣE collapsing unpunished).
  Production: 5.2 → 3.0 s per Newton iteration.

Tested and rejected (branch `v2-prod-opt1`, not merged): radiation variables at the new time in the TR stage
with the E_g/F_g weights removed. The TR stage has no positive root for a source-free, scattering-dominated
stiff group, but the cure makes the coupled scheme first order (D4 order 2.07 → 0.77/1.05) and lets empty
groups control the correction test in every integrator. Frozen Jacobians (per stage, per step) do not pay.

Open:
- Should the relative-correction test (`dmax`) apply to groups below 1e-10 ΣE at all (the weight is the
  one remaining tolerance of this kind).
- GMRES stops on the Ruiz-scaled norm, the line search uses the row-scaled merit; flux scale
  `s_F = c·1e-12·ΣE`.
- Accepted error estimates up to 1.16 (limit 1.2) on steps of 1e8 s during the collapse: timing accuracy of
  the collapse not yet checked against a tighter tolerance.
- Newton rejections at ρ_c ≈ 4e-7 g cm⁻³, T_c ≈ 2470 K (steps 1790+: dt ≈ 1e3 s set by rejections, error
  estimate 1e-5).
- EOS grid: non-convergence at ρ = 1e3, T = 100–160 K and NaN P, e at 23 coupled-path points per composition
  (both predate these changes).
- Remaining cost: TDC response Hessian and metal-ion implicit differentiation inside the assembly.

### M3 — published benchmarks (wave 3)
Each a test with the paper's number and tolerance in the assertion:
- Sod / Noh / Sedov (exact solutions; exists — keep).
- Ensman (1994) sub- and supercritical radiating shocks: T profile and precursor length.
- Marshak wave / Su & Olson (1996) non-equilibrium diffusion tables.
- Zero-metallicity ZAMS: R, L, T_c at 15 and 100 M☉ vs Marigo et al. (2001), Schaerer (2002).
- Accreting Pop III protostar R*(M) at Ṁ = 4.4e-3 M☉/yr vs Omukai & Palla (2003),
  Hosokawa & Omukai (2009): adiabatic-accretion, swelling and KH-contraction phases.
- ABN02 collapse to the final published epoch: n(r), T(r), f_H2(r).
- Convergence: 50/100/200 zones and dterr_rtol ×/÷ 3 on R*(M), T_c(M).

### M3b — external review of f69c31e (3 Dec 2026), verified
Verification reports: `…/v2prod/rev1/REPORT.md`, `…/v2prod/rev2/REPORT.md`. Every item below
was reproduced numerically; all must be closed before M4 results count as science.

Model errors (in order):
1. **VEF source function** (`Residuals.jl` ~1629): S ≠ B in LTE (S/B 1.2–3.5, |f−1/3| to 0.17,
   albedo to 1.125). Fix: S = (1−ω)S_th + ω J; conduction out of the photon extinction into a
   gas-energy heat flux; degeneracy factors from the actual n_e. Gate: isothermal LTE bath
   gives f = 1/3, h = 0, g_out = 1/2. Branch `v2-prod-vef`.
2. **Composition with the nuclear network**: X, Y from `Y_nuc` everywhere (cfg values are the
   initial condition only); `Yfro` keeps its partials. Gate: Jacobian check on a burnt,
   metal-bearing convective state.
3. **Metal electrons** returned from `_eval_eos_cr` and passed to chemistry, opacity, H₂
   cooling and the response map. Gate: Kirchhoff and chemistry rows at the EOS LTE root,
   Z = 0.02. (Metal opacity itself is absent: needs published tables; separate item.)
4. **Radiation colour temperature**: `radiation_spectral_T` returns T_gas, so absorption
   weights, photoheating excess energy and H₂⁺ photodissociation are wrong where
   T_rad ≠ T_gas; two-photon downward rate lacks stimulated emission. Changes the discrete
   solution — Tom decides the weighting.
5. `_scx`: choose the log-domain branch on the overflow of the actual product (NaN at
   T ≥ 3e7 K, ρ ≥ 300; also on `v2-prod-neutral`).
6. EOS statistical weights: g(D) = 6, H⁻ spin factor (with the H⁻/H₂⁺/HD work).

Solver and infrastructure:
- `EOSConvergenceError` inside the line search = failed trial (next α), not an abort.
- Smith complex division in `LinearResponse.jl`.
- `nkcheck` NaN-aware; gate mask restricted to true (w≈0 ∧ F≈0) corners (6 of 18 masked
  rows fail today with errors 0.37–0.50 — to be re-measured on the active-set row).
- Step control: no acceptance at dt_min with unchecked error; be_fallback steps get an error
  estimate and no dt growth; remove `|| dmax <= tol` acceptance.
- `estimate_error` interface scale = that of `compute_scales`.
- Production path in `@compile_workload`; Julia CI (fast subset); `publish.yml` paths;
  `core_MR` definition; D2 restart test at nz ≥ 30.

Refuted (no action): Lyα small-τ slope (code correct to 1e-7); `jv_ad!` repeat
non-determinism (bit-identical). Not reachable in production: `:flux` inner BC, inflow outer
EOS, LteCache clamp, `:lte` convection FD, Z = 1e-3 opacity switch.

### M4 — parity with `popiii-proto` (switch-over criterion, agreed 3 Dec 2026)
Switch-over is gated on parity over the range `popiii-proto` has actually run: ABN02
collapse through the accreting protostar, compared with the zie1/zie1b lanes (from the cklib
copies, never `runs/zie1`, `runs/zie3`): Ṁ(1e4 R☉), R*, T_c, L_D, convective extent.
Differences are explained by a named physics change or fixed. Document in
`docs/V1_PARITY.md`. Requires M3b closed and all gates green.

### M4b — follow-up (not a switch-over gate)
15 M☉ / T_c = 1e8 K polytrope: needs neutral fractions as unknowns, H⁻/H₂⁺ excess chemical
potentials and item 5 above.

### M5 — hygiene
- Every citation in `src/` and `docs/` verified on ADS/SciX (bibcode list in `docs/`).
- Relabel tautology tests as self-consistency; fast CI subset (< 10 min).
- `docs/SWITCHOVER.md`: launcher, config, restart format, how to move a proto run.

### M6 — switch-over (Tom)
`v2-prod` pushed; tag `popiii-proto` as `archive/popiii-proto`; default branch change.

## Wave 1 file ownership (no overlaps)
| Branch | Owns | Reads only |
|---|---|---|
| `v2-prod-eos` (A) | `src/eos/*`, `src/hydro/Residuals.jl`, `src/solver/{Driver,Trbdf2}.jl`, `test/test_eos_unified.jl` | rest |
| `v2-prod-kin` (B) | `src/kinetics/{ModelAtom,PrimordialNet}.jl`, `src/opacity/AtomicData.jl`, `test/test_{rates,cr_atom}.jl` | rest |
| `v2-prod-run` (C) | `benchmarks/`, `configs/`, `scripts/` | all of `src/` |
| `v2-prod-gates` (D) | `src/solver/NewtonKrylov.jl`, `test/test_production_gates.jl` | rest |
`test/runtests.jl` is edited only at merge time on `v2-prod`.
