# Coupled test of split atomic binding energy

**Keep the original Run 110 solver.** The [frozen gas equation](../../README.md#can-a-nearby-temperature-close-the-gas-equation)
allowed much smaller individual residuals. That result did not carry
over consistently to the coupled step.

The experimental branch a9f241b2 starts at f441d875, without the
[tracer change](../tracers/README.md). On this branch compensated density
with the coupled primordial free-energy EOS also selects split storage.
The configuration alone does not distinguish the builds. Do not resume
a production run with this branch.

For gas storage, evaluate the neutral-reference EOS and restore
E₀,H (nH_tot + nD_tot) / ρ with two-word arithmetic before multiplying
by mass. Do this at both TR-BDF2 stages, in their history and in the
energy ledger. Transport, gravity and the analytic derivative of the
physical energy retain the original EOS. This prototype evaluates the
atomic state again to avoid dependence on the response cache. It
does not attempt to optimize that extra work.

## One clock, two ways to evaluate the endpoints

From [checkpoint 768](trial.csv) advance 140.87089174686056 s with one
free step or two half-steps. All four paths reached the same two-word
clock. The free trial reproduced with a fresh workspace. The table
gives signed energy imbalances in erg.

| Trajectory | Steps | Original accounting | Split accounting |
|---|---:|---:|---:|
| Control | 1 | +3.698e34 | +6.629e34 |
| Trial | 1 | +1.844e33 | +2.490e34 |
| Control | 2 | −4.421e34 | −2.501e34 |
| Trial | 2 | +1.739e34 | +2.872e34 |

The [cross-check](crosscheck.csv) uses the control checkout to sum
mass times specific energy, kinetic, gravitational, turbulent and
radiation energy shell by shell in 256-bit arithmetic after the
binary64 EOS evaluations. Ordinary and restored are total stored
energy changes. Correction is restored minus ordinary, with the
outer ten shells also shown separately. Keep the flux work and
sources of each path fixed when changing accounting. The independent
sum reproduces the corresponding solver storage change within two
binary64 spacings. Under split accounting the trial reduces the
absolute imbalance by 62% for a full step but increases it by 15%
for two half-steps. The difference between resolutions shrinks,
but both trial imbalances have the same sign. A longer series would
be needed to establish cumulative bias.

The [trial steps](substeps.csv) and [control steps](../substeps.csv)
had the same timesteps and Newton counts. GMRES iterations changed
from 53 to 48 on the full step and 85 to 84 across both halves.
The two half-steps took 154.29 s in the control and 156.77 s in the
trial. Allocated bytes rose from 1.618 to 1.785 GB. This single pair
on a shared machine gives no evidence of acceleration. Full-step
timings include different compilation costs and are excluded.

[Endpoint comparisons](changes.csv) bound relative temperature changes
by 2.71e−13 and absolute chemical fraction changes by 1.71e−14.
The number of changed p, d and helium-4 abundances in the outer ten
shells is identical on both paths. Peak H₂ differences on halving the
step remain 2.61e−7 in both [resolutions](resolution.csv).

## Reproduce

Use the [control instructions](../README.md) to obtain `$out`, `$d`,
`$qt`, `$B` and `$LIT`. Use the same Manifest.toml with Julia 1.12.6
in checkout `$split` at a9f241b2. Choose a new path for `$trial`.
Run from the audit checkout. The shared replay script takes the
solver selection from the project path.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
julia --project="$split" -t1 --startup-file=no scripts/graded_tracers.jl "$LIT" "$B" "$trial"
h5diff -q "$trial/trial.h5" "$trial/769/bins-1.h5"
python3 -B scripts/graded_tracers.py "$B" "$out" "$trial/769" | cmp - "$d/binding/changes.csv"
julia --project="$qt" --compiled-modules=existing -t1 --startup-file=no scripts/graded_storage_crosscheck.jl "$LIT" "$B" "$out" "$trial/769" "$trial/crosscheck.csv"
cmp "$trial/crosscheck.csv" "$d/binding/crosscheck.csv"
python3 -B -m unittest test.test_graded_front_error
```

The isolated solver passed 24 split storage checks and 60 density
checks in `test/test_density_storage.jl`, a 12-zone two-step Eulerian
run and the smoke, workflow, solver (12,778) and production (518)
tiers of `bin/titan test`. The first gate launcher targeted the audit
checkout by mistake. It was stopped and the checks were run in the
trial checkout. Exclude Run 107 step 1184 from timings because it
lent the replay and tests a CPU slot.
