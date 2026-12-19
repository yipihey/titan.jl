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

The four-interval test [accepted seven steps](partial.csv), then
[stopped](incomplete.csv) before attempting Newton. Of 42 clock ticks
remaining, the proposal took 38, leaving 30.5176 µs. The configured
minimum is 100 µs. Two 21-tick advances would each fit the minimum
and the current proposal. The old controller guarded only a single
remaining tick. There is no four-interval endpoint and the eight-way
test never began. This is a separate scheduling failure. Avoiding it
would leave the conservation errors below to be explained.

## Mass and energy over a common clock window

The first two completed [levels](resolution.csv) of the subdivision
test fail to resolve the net energy change. Compare the [cost](cost.csv),
[accepted advances](substeps.csv), [input digests](trial.csv) and
[integrated ledger](mass.csv). Each starts at checkpoint 136. One
requested interval was accepted in one step. Two requested intervals
took four accepted steps, including a Newton retry.

| Quantity | One interval | Two intervals |
|---|---:|---:|
| Equation time (s) | 0.00323486328125 | 0.00323638916015625 |
| Clock increment (s) | 0.00323486328125 | 0.00323486328125 |
| Prescribed mass inflow (g) | 2.2860e19 | 2.2871e19 |
| Change from shell densities (g) | −8.8389e25 | 0 |
| Outward work (erg) | 1.4895e33 | 1.4902e33 |
| Energy imbalance (erg) | +8.3770e37 | −1.5090e36 |

The starting window is only 0.354% shorter than the [original
retry](full-mass.csv). This small change produces a large loss of
mass. The four-step result still has an absolute net imbalance about
1,013 times its outward work. Agreement of the final clock values
also hides a 0.0472% difference between the summed durations. These
results invalidate the trial as a recovery of the physical evolution.

For a fixed grid the mass check sums Δρ times spherical volume, taking
differences before summation. The origin has zero mass flux. Use the
prescribed inflow 4πR²ρ_in |u_in| times the duration actually used by
the equations. The spacing column sums one density spacing per cell
times volume using the larger of the two endpoint spacings. This
is a storage scale, not a bound on discretization or solver error.
It is 1.88e21 g here. An unchanged density profile cannot resolve
the supplied mass. The one-step loss is 47,109 times this scale.
The [step 99 control](../../initial/pressure/supported/collapse/refinement/mass.csv)
uses the same check on the fitted trajectory.

To reproduce the two rows use 1 and 2 as the bin counts in the
subdivision command above. Additional levels append rows. The audit
requires the exact trial file used to generate each series. It checks
digests, HDF5 equality of the reference replay, the timestep sequence,
all shell boundaries and the signed energy components.

```sh
python3 -B scripts/refinement_mass.py "$RUN" "$SERIES/reference" \
    --trial-reference "$PROBE/cap-1.h5"
python3 -B scripts/refinement_mass.py "$RUN" "$SERIES" \
    --trial-reference "$PROBE/cap-1.h5" --window-s=0.00323486328125
```

## Where did the missing mass go?

The [instrumented replay](matched.csv) reproduces the saved
one-interval endpoint exactly, including its 8.377e37 erg imbalance.
For each [accepted iterate](steps.csv), sum the signed continuity
residuals multiplied by the **stage** duration. The first two
Newton updates leave −1.570e19 g. A Cauchy fallback then changes
the density of shell 83 by +5.278e−8 and shell 84 by −2.090e−8
relative to the starting state. The mass residual becomes −7.3224e25 g.
Its largest local magnitude is 3.8804e26 g in shell 84.

The fallback lowers the largest scaled residual from 3.714e−7 to
3.187e−7, below the [rescue criterion](exits.csv) of 5e−7.
The mass row alone reaches 5.278e−8. The second stage solves
against a history that already contains this error. Its final
continuity residual sums to only −6.696e18 g. The second-stage
density changes in the trace are relative to that extrapolated
history.

For γ = 2 − √2, combine these two residual sums as
R₁/[γ(2−γ)] + R₂. This gives −8.83891574e25 g, within 1.31e18 g
of the independently integrated change minus the supplied mass
(less than 0.001 of the storage scale). Thus the mass error comes
from accepting the first-stage fallback. The endpoint error estimate
of 0.581 cannot detect it. A smaller residual relative to total
shell mass can still overwhelm the physically exchanged mass. This
does not establish the origin of every energy error.

Run this after the one-interval subdivision above. The script checks
the solver source digest before inserting observers in memory. It
checks the input digests again and requires the entire saved state to
match before writing the final record.

```sh
trial_julia scripts/cloud_mass_stage.jl "$TABLES" "$RUN" "$SERIES/bins-1.h5" "$TRACE"
```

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
independent of that run's stall. The [wall correction](../../../../../../../../../../../../../../../outer-reflection.md)
passes the original three-cell test on a separate solver branch.
