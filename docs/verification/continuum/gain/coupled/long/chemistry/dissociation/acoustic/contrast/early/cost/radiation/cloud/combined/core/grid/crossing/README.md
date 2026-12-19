# Resolving the first central sound crossing

Run 37 uses the [smooth grid](../), 100 shells and coupled H₂ transport.
Replay the first complete step from the original initial checkpoint.
The saved state, including molecular populations and controller,
reproduced exactly in Julia. The independent check also matches the
fields read by h5dump, compares the endpoint forces with the archived
profile, and verifies both stages and the accepted duration. See
[the full-step balance](reference/intervals.csv).

From the same initial state, cap the leading interval at 15625 s,
one 128th of the original 2e6 s. This is about 1.046 central sound
crossings using the [step-one estimate](../start-sinh.csv). Recompute
that shorter interval in 1, 2, 4 and 8 equal parts. No retry was
needed and the [controller check](cost.csv) verifies each cap against
the actual proposal. The grid, tolerances and physics stay fixed.

## Central motion

[Accelerations](intervals.csv) are in cm/s² at the first positive
face, 2.0871e9 cm. Use the [TR-BDF2 impulse convention](../../stages/).
The pressure column is the integrated pressure contribution divided
by the final dual mass and the duration. Absolute residual sums the
magnitudes of the two stage mismatches before cancellation.

| Steps | Step size (s) | Pressure | Δu/Δt | Absolute residual |
|---:|---:|---:|---:|---:|
| 1 | 15625 | −5.643e−14 | −5.542e−14 | 1.035e−15 |
| 2 | 7812.5 | −7.467e−14 | −7.523e−14 | 6.581e−16 |
| 4 | 3906.25 | −3.249e−13 | −3.253e−13 | 7.964e−16 |
| 8 | 1953.125 | −2.880e−15 | −3.060e−15 | 5.507e−16 |

Gravity stays at −2.7254e−17 cm/s². The velocity change varies
nonmonotonically. Even the smallest absolute residual exceeds
gravity by a factor of 20. Across the much longer original step
the summed forces point outward while the momentum change points
inward. The resolution of the pressure gradient and the convergence
of the momentum equation both matter here.

The four short [endpoint temperatures](resolution.csv) span less
than 8e−11 K. The escaped line energy differs by at most 1.04e−12
fractionally. The signed energy mismatch divided by the escaped
energy ranges from −0.01091 to +0.00166. Agreement of escaped
energies cannot establish total energy conservation. No startup
timestep or force correction was selected from this experiment.

## Reproduction

Use solver 8e853c3 in SOLVER, the original verified line data root
in TABLES, archived Run 37 in RUN and a fresh directory for OUT.
Use the analysis checkout for the scripts and Julia 1.12.6. The
reference timing includes compilation. Checkpoint hashes identify
the original replay files. Compare fields on a rerun.

```sh
export JULIA_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 -B scripts/cloud_prefix.py --at-least "$RUN" 20 "$GRID/smooth"
julia --compiled-modules=existing --startup-file=no -O2 -t1 --project="$SOLVER" \
  scripts/refine_cloud_step.jl "$TABLES" "$RUN" "$OUT" 1 1 2 4 8 \
  --convection --window-s=15625
python3 -B test/check_cloud_momentum.py --intervals "$RUN" "$OUT/reference"
python3 -B test/check_cloud_momentum.py --intervals --window-s 15625 "$RUN" "$OUT"
python3 -B scripts/refinement_cost.py --window-s 15625 "$RUN" "$OUT"
```

GRID is the parent of this directory. These replays end within
the first step and never replace any part of the continuous run.
