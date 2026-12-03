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

### M4 — parity with `popiii-proto` (wave 3–4)
Run v2 to 34–49 M☉ and compare with the zie1/zie1b lanes (from the cklib copies, never
`runs/zie1`, `runs/zie3`): Ṁ(1e4 R☉), R*, T_c, L_D, convective extent. Differences are
explained by a named physics change or fixed. Document in `docs/V1_PARITY.md`.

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
