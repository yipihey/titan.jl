# Checking momentum over the last step to a shared time

At [the common radius](../) the fixed-face velocity derivative at
step 242 points outward on both meshes. The measured velocity change
over the last step points inward. This experiment measures the forces
used by both TR-BDF2 stages and checks them against the change of
momentum in the checkpoint.

## Scope and conventions

Start each mesh from its own unchanged step 241. Hold the mesh,
chemistry, line tables, controller and tolerances fixed. Subdivide
only the last interval to 136853835481474.06 s. These are diagnostic
replays. The two start times differ, so trends within a mesh measure
local time sensitivity. A comparison between the meshes also includes
all earlier differences.

For each accepted substep of duration h let F be the sum of gravity,
pressure, radiation, artificial viscosity and advected momentum in
dyn. Multiply each recorded acceleration by its stage evaluation mass
before integrating. TR-BDF2 gives impulse

    h [ F_TR / √2 + (1 − 1/√2) F_end ].

Sum those impulses over the interval. Divide by its duration Δt
and the final dual mass M₁. Call this result A. Integrate the signed
stage excess using exactly the same weights and call it R. The
[momentum check](../../../../../momentum.md) uses the full extrapolated
BDF2 history. For initial and final velocities u₀ and u₁,

    (u₁ − u₀) / Δt = A − R + (M₀ − M₁) u₀ / (M₁ Δt).

Each term has units of cm/s². R measures the mismatch between force
and momentum change. The final term converts momentum to velocity.
The remaining arithmetic difference is reported as `accounting_error`.
It can be small even when R is large. The finite-interval mass term
and instantaneous mass correction have different definitions.

To measure cancellation, `absolute_residual` applies the same positive
quadrature weights to the absolute value of each stage excess. Divide
this quantity and R by the magnitude of the observed momentum change
per final mass per second. Both ratios compare equation mismatch with
the same signal. Neither estimates the error against a physical solution.

## Control grid

The [single-step stages](base/balance.csv) give inward momentum rates
per mass of −1.045e−13 and −3.297e−14 cm/s². By the end of the
step, the instantaneous mass correction is large enough to reverse
the sign in the velocity equation. The mean velocity change across the
full interval remains inward at all three resolutions.

| Requested intervals | [Centre T (K)](base/resolution.csv) | [Δu/Δt (cm/s²)](base/intervals.csv) | Signed discrepancy | Absolute discrepancy |
|---:|---:|---:|---:|---:|
| 1 | 1147.1964 | −2.6911e−14 | −16.54% | 31.97% |
| 2 | 1147.1005 | −2.7315e−14 | +10.15% | 23.57% |
| 4 | 1147.0826 | −2.8065e−14 | +2.06% | 29.46% |

The maximum relative density change between adjacent refinements
decreases from 5.53e−4 to 1.38e−4. The escaped H₂ energy changes
by 2.89e41 and 7.21e40 erg in magnitude. Both ratios are close to
four. Meanwhile the absolute momentum discrepancy rises between the
last two refinements. The signed discrepancy alone understates the
problem. The [controller](base/cost.csv) accepted every substep
without a retry.

## Refined grid

The [reference step](fine/balance.csv) has an inward momentum rate
per mass at the TR stage and an outward rate at the endpoint. Its
mean is inward. With four requested intervals even the final stage
has an inward momentum rate per mass, −5.35e−15 cm/s², compared
with +1.98e−13 cm/s² in the original step. The sign of this endpoint
quantity is sensitive to the time integration.

| Requested intervals | [Accepted steps](fine/cost.csv) | [Centre T (K)](fine/resolution.csv) | [Δu/Δt (cm/s²)](fine/intervals.csv) | Signed discrepancy | Absolute discrepancy |
|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 1886.154357 | −6.2571e−14 | +4.68% | 23.35% |
| 2 | 2 | 1886.154386 | −6.5603e−14 | +1.19% | 20.59% |
| 4 | 6 | 1886.154143 | −6.8246e−14 | +1.86% | 16.46% |

In the [last replay](fine/substeps.csv) the third interval required
one Newton retry. The fourth also took two steps under the controller's
next proposal. The total of the six durations is 923267313.621875 s.
The difference between the two archived timestamps is 923267313.625 s.
The original single-word clock rounds each addition. The table uses
the accepted duration sum. Each replay hit every requested timestamp.

## Interpretation

Both one-step replays matched all HDF5 fields and attributes at the
original endpoint. Across six replays the largest magnitude of the
arithmetic remainder was below 8e−28 cm/s². This verifies the
bookkeeping. The force discrepancy before cancellation still amounts
to 16–30% of the measured momentum change at the finest tested time
resolution. The changing sign at the final face rules out interpreting
the previous sign comparison as evidence for a physical reversal.
Neither a converged local momentum budget nor a spatial convergence
order has been demonstrated. The calculation retained its existing
pressure operator, convergence tolerances and time controller.

## Reproduction

Use Julia 1.12.6 with one Julia and one BLAS thread and the archived
manifest. Use the clean Run 35 solver 27876c9 as SOLVER for both.
Only the initial conditions differ in the solver source relative to
Run 34. Set TABLES to the original line data, BASE and FINE to the
two managed directories and OUT to an empty directory. Run from the
analysis checkout at 159b991. The original launch arguments recorded
`--until 136853835481474.06` in both cases. The target option restores
that cap for the single-step replay. The solver must reproduce the
saved state exactly before subdividing.

```sh
set -e
cmp "$SOLVER/Manifest.toml" "$BASE/Manifest.toml"
cmp "$SOLVER/Manifest.toml" "$FINE/Manifest.toml"
julia --compiled-modules=existing -O2 -t1 --startup-file=no --project="$SOLVER" -e '
include("scripts/refine_cloud_step.jl")
tables = Experiment.H2Inputs.load(ARGS[1])
for (run,out,face) in ((ARGS[2],ARGS[3],1),(ARGS[4],ARGS[5],4))
    refine_cloud_step(tables,run,out,242,[1,2,4];shells=true,momentum_face=face,target_step=true)
end' "$TABLES" "$BASE" "$OUT/base" "$FINE" "$OUT/fine"
for side in base fine
do
  run="$BASE"
  if [ "$side" = fine ]; then run="$FINE"; fi
  dest="$OUT/$side"
  h5diff "$run/ck/ck_000000242.h5" "$dest/bins-1.h5"
  python3 -B scripts/refinement_cost.py "$run" "$dest" > "$dest/cost.csv"
  python3 -B test/check_cloud_momentum.py "$run" "$dest" > "$dest/balance.csv"
  python3 -B test/check_cloud_momentum.py --intervals "$run" "$dest" > "$dest/intervals.csv"
done
```

The equivalent command-line options are `--shells --target-step
--momentum-face=4` for the refined mesh. The zone 1 tracer and
heat diagnostics keep their original definition. Only the momentum
diagnostic changes face. Use the complete run and replay directories
for verification. Compilation contributes to the first recorded
cost. Wall time and allocations depend on the numerical process.

The [control](base/files.sha256) and [refined](fine/files.sha256)
digests identify the original replay files. The HDF5 writer can
produce a different byte stream for identical fields. Compare
the regenerated `resolution.csv`, `momentum.csv`, `balance.csv` and
`intervals.csv` with the archived tables. Use the checker revision
in this directory's commit for the absolute residual column.
