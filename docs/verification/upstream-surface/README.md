# Eulerian ABN02 solver audit

The [checkpoint 5040 replay](retries/README.md) isolates an early exit
for stalled steepest-descent iterations. The standalone patch reduces
time in the five warmed steps by a factor of 2.76 at matched clocks.

The [follow-up at 8439758d](collar.md) tests the new infall and halo
weights. It finds changes in acceptance under shell subdivision and
at exactly zero radiation flux.

**Recommendation.** Retain the nuclear band change for further testing.
Treat the late stellar trajectory as experimental. The equal-time test
cuts the cost of one warmed step by a factor of 3.52. The gravitational
work discrepancy persists through two timestep refinements and dominates
the energy imbalance. Verify compatible gravitational work and turbulent
mixing before using the stellar structure to infer a physical endpoint.

This review uses the merged source at `7c1b7424` and the external 300-shell
Eulerian experiment. The exact sequence of executable revisions for that run
is unknown. Treat its history as observational evidence and the checkpoint
replays as separate numerical experiments. Neither certifies an uninterrupted
low-density z = 19 calculation.

## What costs time

[The grouped history](cost.csv) uses the first 5,300 accepted steps. For
example, step 2709 advanced 5,541.354 s in 6.581 wall seconds with eight
Newton iterations and no retries. A single inexpensive step misses the cost
of occasional rejected proposals.

| Steps | Wall hours | Steps with nonlinear retries only | Share of wall time | Share of physical advance |
| --- | ---: | ---: | ---: | ---: |
| 1–2700 | 12.06 | 239 | 37.1% | 4.8% |
| 2701–3300 | 4.26 | 92 | 54.7% | 12.3% |
| 3301–3870 | 8.96 | 121 | 68.3% | 17.9% |
| 3871–4400 | 3.80 | 74 | 44.1% | 14.0% |
| 4401–4900 | 2.67 | 114 | 54.6% | 15.2% |
| 4901–5300 | 1.96 | 91 | 59.8% | 18.2% |

In steps 3871–4400, 36 additional steps with only error-estimator
retries took 6.9% of wall time. There were no estimator rejections
in the next 900 steps. In steps 4901–5300 the median cost was 28.64 s
with retries and 8.70 s without. Even excluding the 656.7 s outlier,
steps with retries consumed 55.7% of the remaining wall time.
Step 5045 alone incurred eight nonlinear rejections before accepting in
six iterations. The following clean step took seven iterations and 5.47 s.
This makes checkpoint 5040 a useful starting point for tracing failed
proposals. Record the first failed stage, dominant residual, linear
iterations and Jacobian rebuilds before changing the controller.
Comparisons across windows mix changes in state, hardware load and
possibly executable revision.

Steps 3301–3870 had 175 nonlinear rejections and zero error-estimator
rejections. Median wall cost was 161.1 s on steps with retries and 18.86 s
on the 449 clean steps. Median reported Newton counts were 10 and 8.
The timer surrounds the entire call to `advance_step!`, including the
eventual success. The Newton counter covers the accepted attempt and can
include an internal second-stage retry. The nonlinear reject counter can
also include equation-of-state failures. These columns cannot establish
how many seconds a solver change would save. Compare equal physical
intervals with the same starting state and count work in every attempt.

## Which physics ran

- The reviewed driver loads the red ABN02 profiles and a static halo from
  `dm_z19_r`. It constructs a fixed outer inflow and a 54.5 K radiation
  boundary. It can rebuild configuration and conditionally modify state on
  restart. The presence of those branches does not identify which ran.
- Saved steps 0, 2710 and 3870 have primordial coupled kinetics, multigroup
  primordial opacity, balanced isotope flux, TOV 1PN gravity and
  `compatible_gravity_work = false`. Audit signed work and the gravity
  discrepancy over equal times as in the [late review](../late/README.md).
- All three have `include_h2_ali = true`, zero H₂ levels and empty line
  and CIA table identifiers. The driver passes no line solver. The
  [residual](../../../src/hydro/ResidualAssembly.jl) selects analytic H₂
  cooling in this mode. This history cannot validate line escape, the
  allocation of line energy versus continuum IR, or binary CIA tables.
- At step 3870 the central temperature is 466,774 K and the peak is
  11,011,863 K. Inspect the enclosed mass, compression, energy sources and
  spatial convergence of the off-centre maximum before interpreting it.

## Does low shell mass hide fast dynamics?

The controller estimates curvature using the start, TR and BDF states.
The original surface policy checks speed inside its column-defined edge.
Outside, a neutral six-shell region and a low-column cavity also receive
mass reductions. Neither outer branch checked speed. The proposed change
applies the same existing speed test to all three regions. It uses both
bounding faces at both stages and the final gas sound speed. This change
adds no parameters. The inherited 0.35 Mach threshold still needs a
refinement study, as do the separate ionization and radiation weights.

[Paired tests](paired.csv) compare 100 shell probes at ten fixed
checkpoints. Each sets the midpoint density in one shell 0.01% above its
saved value and holds all other values fixed. The only nonzero curvature
is then the density term. In 44 probes the weight rose from 0.02 to 1.
All 44 were at Mach 12.81–23.62. The other 56 weights were unchanged.
This establishes a factor of 50 in sensitivity for those probes. Actual
step acceptance depends on which component dominates the full estimate.

## Replay of the expensive retry

On source `3d0fd305` with the speed guard and stage logging, start at
step 3870 with a fresh workspace. Use Julia 1.12.6, one Julia thread and
one BLAS thread. The stored four solver chunks and relative tolerance
0.02 are unchanged. Wall times include first-use compilation, particularly
on the first TR solve. They cannot be compared directly against the
running four-thread process.

| Step | Attempt | Proposed seconds | Stage | Outcome | Newton | GMRES | Cauchy | Wall s |
| --- | ---: | ---: | --- | --- | ---: | ---: | ---: | ---: |
| 3871 | 1 | 132953820.55 | TR | converged | 10 | 575 | 0 | 428.94 |
| 3871 | 1 | 132953820.55 | BDF | converged | 5 | 221 | 0 | 43.47 |
| 3872 | 1 | 159544584.66 | TR | converged | 10 | 679 | 0 | 141.81 |
| 3872 | 1 | 159544584.66 | BDF | failed | 5 | 350 | 2 | 83.24 |
| 3872 | 2 | 79772292.33 | TR | converged | 7 | 455 | 0 | 95.63 |
| 3872 | 2 | 79772292.33 | BDF | converged | 5 | 298 | 0 | 51.49 |

Both accepted timesteps and retry counts match the history. The second
accepted attempt needed 12 Newton iterations in this replay versus 11 in
the original. The complete call took 372.52 s. Its failed proposal took
225.06 s, including a successful TR stage. Total work was 27 Newton and
1,782 GMRES iterations. Stage timings exclude step setup and acceptance.

Re-evaluating the upstream estimator on identical converged stages yields
the same maxima on both steps. On 3871, shell 44 rises from 5.175 through
6.463 to 7.105 million K. Its temperature term is 0.08795 with the inner
weight 0.08430. Without that weight this term alone would be 1.043,
below the current acceptance limit of 1.2. The next accepted step is
controlled by species 1 in shell 141 at 0.02193 with unit weight. Neither
observation establishes the local truncation error. Compare equal-time
refinements before changing the core policy.

For the optional linear diagnostic, run `test/audit_surface_krylov.jl` in
place of `test/audit_surface_step.jl` in a standalone process. It checks
the returned direction by applying the full directional derivative once
more. That extra product contributes to stage time and is excluded from
the GMRES iteration count. Shell and equation numbers are one-based.
The direct residual uses the masked Krylov weights. It is distinct from
the nonlinear merit used by the line search.

## Gravity and central structure

[Instantaneous powers](gravity.csv) use the graded face reconstruction
from the merged mass equation. The older December 12 study defaults to
its historical van Leer flux. Retaining that default here would give a
6.71% interior discrepancy at step 3870. Using the correct graded flux
gives 6.53%. The values below use the latter throughout.

The Newtonian part of the binding energy includes the static halo.
Differentiate it with respect to each shell mass, then sum the interior
mass fluxes times the jumps in that derivative. Add the power of the
Newtonian force in the interior momentum equations. A positive sum
means the force does more work than the interior transport releases.
Outer inflow contributes separately. The ledger tracks excess 1PN work
as a separate source. These powers do not measure the total discrete
energy error of an evolved step. The diagnostic compares each potential
derivative to a centred finite difference with a fixed grid and halo.

| Step | Peak T shell | Mass at its outer face (M☉) | Force (erg/s) | Interior discrepancy (erg/s) | Discrepancy / force |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2700 | 91 | 1.069 | 3.651e39 | +9.940e37 | 2.72% |
| 3300 | 80 | 0.688 | 9.710e39 | +6.379e38 | 6.57% |
| 3870 | 72 | 0.374 | 1.664e40 | +1.087e39 | 6.53% |

At 3870, face 113 at 63.27 R☉ contributes the largest absolute term,
about +2.46e38 erg/s. The open boundary contributes −1.33e34 erg/s. Meanwhile
shells 43 and 44 span an outward jump from 0.988 to 5.175 million K
and a density decrease from 1.347 to 0.244 g/cm³. The location of the
largest gravitational discrepancy does not explain this jump on its own.

Reconstructing the saved density linearly in volume with conserved
shell masses gives interior discrepancies of 1.91%, 0.589% and 0.193%
at 600, 1200 and 2400 shells. Piecewise constant reconstruction gives
10.62%, 5.35% and 2.69%. Both use interpolated velocities. These are
spatial sensitivity tests on a frozen profile. Evolve matched grids and
compare pressure balance and the full signed ledger over equal time
before using the trajectory for a stellar endpoint.

## Why the linear solves were expensive

The active network evaluates deuterium burning starting at 100,000 K.
Below 500,000 K with nearly primordial hydrogen and helium totals, the
old band approximation could seed all isotope columns in one derivative
lane and keep only diagonal isotope entries. This drops the coupling
from deuterium to helium-3. Inner shells in this experiment lie precisely
in that temperature range. The [band change](../../../src/solver/BandAssembly.jl)
uses the residual's existing threshold to retain individual columns if
either stage endpoint can activate burning. No reaction, tolerance,
Newton limit or time controller changed in this comparison.

In a [separate diagnostic replay](krylov.csv), 19 of 25 GMRES calls on
step 3871 exhausted 40 iterations and missed the requested linear target.
In each, the largest remaining weighted equation was number 26, helium-3
for this layout. These 19 calls used 760 of 796 iterations. An ordinary
fresh band can still return a finite inexact direction that passes the
nonlinear line search. A linear miss alone does not imply rejection.
With the revised band, all 28 calls met the requested linear target in
119 iterations. Both replays used the same recorded state. The separate
14-iteration cross-stage stop did not trigger on this step.

The independent residual check uses the unmodified Jacobian and records
the worst one-based row after each solve. In this log `before` used
`64094f0c`, and `after` used the solver source in `0ff3ee03`. Balanced
isotope transport was enabled throughout. The matched experiment below
isolates the band change including its effect on Newton scaling and
the active set.

## Equal-time comparison

Use [the interval driver](../../../test/audit_surface_interval.jl) with
the same starting state and a fresh workspace per process. The timestep
caps are the accepted intervals of the reference history. Each solver
reached both caps without retries. [Stage work and ledger](interval.csv)
include all solves and exclude checkpoint writes, residual probes and
ledger construction from the step timer.

| Step | Revision | Newton | GMRES | Wall s | Accepted seconds |
| --- | --- | ---: | ---: | ---: | ---: |
| 3871 | b8b681ec | 15 | 796 | 471.74 | 132953820.55 |
| 3871 | 0ff3ee03 | 28 | 119 | 408.56 | 132953820.55 |
| 3872 | b8b681ec | 12 | 753 | 146.04 | 79772292.33 |
| 3872 | 0ff3ee03 | 10 | 79 | 41.52 | 79772292.33 |

The second, warmed step was 3.52 times faster. First steps include
compilation. Total elapsed step time fell from 617.78 to 450.08 s
including compilation. This is one paired replay on a shared machine.
In particular, the BDF part of the first step took more Newton iterations
and longer with the revised band. Do not extrapolate this speedup to
other stages of the collapse.

[State differences](difference.csv) cover every nonempty array in both
checkpoints, in native units. At the second endpoint, the largest
pointwise relative changes in density and temperature were 2.91e-10 and
3.31e-10. The largest absolute differences in chemical and nuclear
abundances were 9.95e-11 or less and 7.18e-13 or less. Turbulent speed
was more sensitive. The maximum absolute difference was 1.096 cm/s at
face 21 after step 3871 and 0.514 cm/s at face 23 after step 3872.
The set of faces with positive turbulent speed was unchanged. Resolve
this sensitivity against tighter nonlinear solves before interpreting
weak mixing. Agreement between implementations does not establish
physical accuracy.

Both revisions retain approximately +2.315e47 erg of signed imbalance
over the interval, 18.74% of the net boundary work. The stepwise
residuals divided by the ledger's stored-energy scale are only 1.54e-6
and 9.25e-7. This is a material limitation on the stellar interpretation.

With free timestep selection in the separate diagnostic replay, the
revised controller proposal for step 3872 was 113,010,747 s after the
longer BDF solve. It succeeded on the first attempt, advancing farther
than the old accepted 79,772,292 s. These endpoints differ. Only the
matched intervals above are used for the timing ratio.

## Time refinement and signed gravitational work

[Interval sums](refinement.csv) use the revised solver on the same
300 shells, dividing each accepted reference interval into one, two
or four equal pieces. All three calculations reached identical times,
including the low part of the compensated clock. For each accepted step
the diagnostic integrates interior Newtonian force power at the TR
midpoint and the BDF endpoint with the ledger's own stage coefficients.
Add this work to the change in Newtonian binding energy, including the
halo and open-boundary mass change. The 1PN excess remains in the ledger
source term. Subtract this signed gravity discrepancy from the ledger
imbalance to get the remainder.

| Steps | Imbalance (erg) | Imbalance / boundary work | Remainder (erg) |
| ---: | ---: | ---: | ---: |
| 2 | +2.314837e47 | 18.7353% | +8.31e37 |
| 4 | +2.314820e47 | 18.7351% | +5.37e37 |
| 8 | +2.314816e47 | 18.7350% | +4.31e37 |

On this interval the gravity discrepancy accounts for essentially the
entire imbalance. Finer timesteps alone do not resolve it. The existing
compatible-work experiment is restricted to Newtonian gravity. This
audit leaves the 1PN equations and that restriction unchanged.

| Maximum over shells or faces | 2 vs 4 steps | 4 vs 8 steps |
| --- | ---: | ---: |
| Density, relative to finer solution | 1.076e-3 | 4.342e-4 |
| Gas temperature, relative to finer solution | 8.334e-4 | 3.596e-4 |
| Turbulent speed, absolute (cm/s) | 0.380 | 0.736 |
| Chemical abundance, absolute | 2.346e-4 | 4.847e-5 |
| Nuclear molar abundance, absolute | 2.699e-9 | 4.843e-10 |

The largest gas differences occur in shells 44–46. The turbulent speed
differences increase under subdivision. The changing face of maximum
difference and the solver sensitivity above preclude a convergence
claim for weak mixing.

The final solver passed the smoke, workflow, solver and production gates,
the isotope and surface checks, and a managed two-step, 12-shell run.
The production gates alone do not detect the external energy discrepancy.

## Compatible work on the 300-shell star

Two offline controls start at 3870 with Newtonian gravity in place of
the checkpoint's 1PN setting. Within each pair only the existing
compatible work flag changes. The same initial state need not be in
balance under the new force. These tests examine the short response
and do not validate the post-Newtonian evolution.

| Interval (s) | Control imbalance (erg) | Compatible imbalance (erg) | Max relative T change | Max relative density change |
| ---: | ---: | ---: | ---: | ---: |
| 1024 | +1.01154e42 | −7.32405e36 | 3.514e-4 | 1.522e-7 |
| 8192 | +2.46201e42 | −8.35859e36 | 2.356e-3 | 6.106e-5 |

At 8192 s the absolute imbalance falls from 5.18% to 0.0000176% of
boundary work. The two largest relative gas changes are in shell 114.
The greatest velocity difference is 10222 cm/s at face 115.
The contiguous Mach < 0.1 core ends at face 113 throughout the paired
endpoints. Within the common core the maximum speed difference divided
by local control sound speed is 2.45e-6 at 1024 s and 2.04e-4 at 8192 s.

At identical state the two configurations produce identical unrounded
Explorer momentum terms. After 8192 s the maximum absolute net momentum
RHS per unit face mass divided by gravitational acceleration in the core
rises from 1.89e-5 at face 98 to 8.57e-4 at face 113. This includes
advection. It is not the Eulerian velocity derivative. Test spatial
convergence of this response before inferring improved stellar structure.

At the initial state shells 108–116 contribute 75.9% of the signed
correction. Shell 112 alone loses 2.413e38 erg/s. The shortest ratio
of gas pressure times volume to positive correction power is 22000 s
in shell 115. This is a diagnostic scale, not a timestep prescription.

The [failed matched comparisons](work-attempts.csv) retain all stage
attempts. At a proposed 16777216 s the control succeeded and the
corrected run reached only 89686.41 s after nine attempts. At 65536 s
the control itself shortened to 8192 s. Both experiments stopped on
the equal-time assertion. The trial costs include compilation.
Convergence is not monotone in step size. Do not infer a production
step limit or enable the flag by default from these tests.

## Reproduction

Use a local copy of the original performance CSV and checkpoint directory.
The original data are external. The paired CSV includes SHA-256 identifiers
for the input checkpoints. The SHA-256 of the performance CSV through
step 3870, including its header and newline, is
`51c30f5eb8e5ed4a4648c5927f7e10e6e27e1285312f10e7a05aaa5fe988dd33`.
The extended prefix through step 5300 has SHA-256
`8d9602ba1565ba6972490c653341f2a410867f5dfa03b0054095ee1f6a27458f`.
The driver inspected was `run_eulerian_collapse_explorer_nz300.jl` with
SHA-256 `3afc026add368b00af5886cf5781c42362b9b5a0ae574b0c44014722ea46a8bd`.

Run in the audit checkout. Set `RUN` to the directory containing `ck/`,
`PERF` to the history and `OUT` to a fresh results directory. For the
upstream comparison run the weight probe again with `--project` pointing
at a separate instantiated checkout of `7c1b7424` and a different output
name. Pair rows by checkpoint digest and shell index. Only the weight
column may differ. The step replay loads the reference error estimator
from the pinned Git object and needs local history.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 test/test_audit_step_cost.py
python3 scripts/audit_step_cost.py "$PERF" "$OUT/cost.csv" 2700 3300 3870 4400 4900 5300
julia --project=. --startup-file=no -t1 test/test_surface_weights.jl
julia --project=. --startup-file=no -t1 -O0 test/audit_surface_gravity.jl \
  "$RUN" "$OUT/gravity.csv" 2700 3300 3870
julia --project=. --startup-file=no -t1 -O0 test/audit_surface_weights.jl \
  "$OUT/weights.csv" "$RUN"/ck/ck_000{2700,3000,3200,3300,3400,3500,3600,3700,3800,3870}.h5
julia --project=. --startup-file=no --compiled-modules=existing -t1 -O1 \
  test/audit_surface_step.jl "$RUN" 3870 2
```

For the matched replay, set `BASE` and `CANDIDATE` to instantiated
source snapshots at `b8b681ec` and `0ff3ee03` with the same relative-path
manifest. Run the following from the audit checkout with the interval
driver. Both output directories must be new.

```sh
julia --project="$BASE" --startup-file=no --compiled-modules=existing -t1 -O1 \
  test/audit_surface_interval.jl "$RUN" "$OUT/original"
julia --project="$CANDIDATE" --startup-file=no --compiled-modules=existing -t1 -O1 \
  test/audit_surface_interval.jl "$RUN" "$OUT/candidate"
julia --project="$CANDIDATE" --startup-file=no --compiled-modules=existing -t1 -O0 \
  test/audit_surface_interval.jl compare "$OUT/original" "$OUT/candidate"
julia --project=. --startup-file=no --compiled-modules=existing -t1 \
  test/audit_surface_interval.jl refine "$RUN" "$OUT/refine"
julia --project=. --startup-file=no --compiled-modules=existing -t1 -O0 \
  test/audit_surface_power.jl "$RUN" "$OUT/power.csv"
for dt in 1024 8192; do
  julia --project=. --startup-file=no --compiled-modules=existing -t1 \
    test/audit_surface_interval.jl gravity "$RUN" "$OUT/work-$dt" "$dt"
  julia --project=. --startup-file=no --compiled-modules=existing -t1 \
    test/audit_surface_balance.jl "$RUN" "$OUT/work-$dt" 3871
done
```
