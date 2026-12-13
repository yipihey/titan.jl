# Rejecting an unchanged first iterate

This is a numerical sensitivity test on the [failed Run 36](../).
No trial endpoint enters another cloud run. Source bd27ffdbed8f0a29292ef95e966d793d49e1f39c
changes two acceptance conditions on top of 5f07fbdb.

* Require an actual decrease in the fallback merit. A negative
  sufficient-decrease term can round away in floating point.
* When the very first Newton search fails, a small nonzero scaled
  residual no longer qualifies as final polishing. Return failure to
  the timestep controller. Preserve the exact-zero exit and the
  existing polish criterion after an accepted iterate.

These changes do not guarantee convergence of every row. They add no
new threshold. The trial passes smoke, including the new 28 checks on
a single closed cell in exact equilibrium and perturbed about it under
both TR-BDF2 and backward Euler. The two-step, 12-cell Eulerian check
reaches 5e6 s with relative energy imbalance 3.08e−13 on the final step.
The larger validation suites are separate.

## Replaying step 137

Four [attempts](attempts.csv) from checkpoint 136 cap the first step at
the archived proposal divided by 1, 2, 4 and 8. After 5, 4, 3 and 2
Newton retries respectively, all four converge at 0.003246347225811199 s
on TR-BDF2. Comparing the HDF5 state groups gives identical physical
states. Shell 83 warms by 0.05607 K and shell 84 cools by 0.009715 K.
The stored clock increases by 0.0032501220703125 s. The discrepancy is
within half a clock tick, but represents 0.116% of this step.

| Term | Energy (erg) |
|---|---:|
| Shell 83 internal change | +1.81542621363e40 |
| Shell 84 internal change | −1.81542594491e40 |
| Total energy change | +2.69361211e33 |
| Net outward work, including H₂ | +1.49475322e33 |
| H₂ escape alone | +1.25889954e33 |
| Net sources | −0.00301 |
| Signed imbalance | +4.18836534e33 |

The [component audit](increment.csv) recomputes the mass times the
specific internal energy per shell with wide products and sums, using
the same Float64 equation of state. It checks the sum against Titan's
wide ledger to 12 relative decimal places, a cross-check of arithmetic
on the same inputs. Three shells have changed internal energy. Columns
spacing83 and spacing84 are the initial shell mass times one spacing
of the specific energy. These are local scales, not error bounds.

The imbalance is 2.31e−7 of the internal change in shell 83 but 2.80
times the net outward work. Total energy **increases** while energy
leaves the cloud. Changing the first-iterate exit removes the observed
stall on this step. It does not establish accurate net cooling, and
all four caps landed at the same timestep. Refinement needs separate
endpoints at the same physical time.

## Reproduction

Use Julia 1.12.6, the same package manifest, H₂ inputs and run as the
[parent replay](../), with SOLVER set to the trial revision. Run from
the analysis checkout. Set PROBE and SERIES to fresh output paths.

```sh
set -e
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_GC_THREADS=1
trial_julia() {
    julia --compiled-modules=existing -O2 -t1 --startup-file=no --project="$SOLVER" "$@"
}
trial_julia scripts/cloud_descent.jl "$TABLES" "$RUN" "$PROBE" 137 1 2 4 8
for n in 2 4 8
do
    h5diff -q "$PROBE/cap-1.h5" "$PROBE/cap-$n.h5" /state
done
trial_julia scripts/cloud_increment.jl "$RUN" "$PROBE/cap-1.h5" "$PROBE/increment.csv"
trial_julia scripts/refine_cloud_step.jl "$TABLES" "$RUN" "$SERIES" 137 1 2 4 8 \
    --trial-reference="$PROBE/cap-1.h5" --window-s=0.00323486328125 --shells --momentum-face=83
```

The last command first requires exact reproduction of the trial.
The leading window spans 424 clock ticks, the largest multiple of
eight ticks shorter than the accepted duration. Inspect actual step
counts and durations before interpreting convergence.

## Independent reflecting-box failure

The three-cell test in `scripts/cloud_mirror.jl` uses uniform gas and
radiation at 10,000 K in a planar box with two reflecting walls.
Changing the outside temperature from 10,000 K to 54.5 K at fixed
state should leave the solution invariant. Running the trial with
the same command options except -O0 gives **8 passes and 6 failures**.
Wall fluxes remain zero but the largest absolute interior flux rises
from 3.15e−10 to 3.53e10 erg cm⁻² s⁻¹ for TR-BDF2 and from 1.01e−9
to 3.33e10 for backward Euler. In ResidualAssembly.jl the angular
solve receives the external intensity and only an inner reflection
flag. It lacks the outer reflection enforced by the flux equation.
A single cell isolates thermal exchange because it has no interior
fluxes. Run 36 specifies an outer CMB bath. The mirror failure is
independent of that run's stall and remains open.
