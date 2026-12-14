# Does a zero Newton update preserve the cloud?

Yes for all 329 Run 57 checkpoints with solver commit `2ac3f0ee`.
The original solver `900a318f` changes some fractions by one or two
units in the last place. These are re-evaluations of the same saved
states. The simulation, solver captured at launch, and checkpoints are
unchanged. This test says nothing about the amplitude of a startup wave.

The [turbulent exchange comparison](../eddy-exchange/README.md)
uses the corrected zero update on both sides of a performance change.

| Quantity | Original affected steps | Original changed values | Largest absolute difference | Changed values with fix |
|---|---:|---:|---:|---:|
| Chemical fractions | 82 | 708 | 1.11e−16 | 0 |
| Specific internal energy (erg g⁻¹) | 66 | 123 | 0.004364 | 0 |
| Gas pressure (dyn cm⁻²) | 60 | 109 | 0.0002441 | 0 |

Shell mass, density, temperature, convective speed and group energy
density agree exactly in both tests. The comparison uses numerical
equality of finite values, so either sign of zero is accepted.
It tests the gas row prepared before the line solve. No new timestep
or radiation transport calculation is inferred from these values.

## Why this matters

An [archived convection comparison](../nested199/pulse/enthalpy/cold/legacy/README.md)
stopped at step 280. The diagnostic assumes the time term vanishes at
zero increment. Even a tiny change in a specific energy multiplied by
a shell mass and divided by a short interval can contaminate that
inference. The [original discrepancies](rounding.csv) give signed and
absolute sums of shell mass times the change in specific energy in erg.
These are local tests at distinct times. **Do not sum them as energy
lost during the run.**

* The original simplex denominator evaluates ((1 − a) − b) + a + b
  at zero correction. An independent reader reproduces every changed
  fraction from the HDF5 states using this order. The fix normalizes
  about one using the two changes of weight. Where the total would
  fall below half, use the direct positive sum so subtraction from one
  cannot lose most of its precision. The existing guarded trace case
  also uses the direct sum. No new abundance cutoff is applied.
* Recomputing the original EOS from just the changed composition
  reproduces all but four energy and three pressure differences
  (the residual columns). Fixing only the simplex still leaves five
  energy and four pressure mismatches. The effects can reinforce or
  cancel at roundoff level.
* The response function replaces a majority ion fraction by the
  neutral fraction. Above one half, subtracting the majority from
  one is exact. Decode by adding the minority to the neutral fraction
  before subtracting from one. Both response paths and the cache
  now use the same arithmetic. The solver tests include the hydrogen
  pair at step 328, shell 2, the branch boundary, saturation, automatic
  derivatives and finite corrections compared to high precision.

## Two ordinary updates

For a separate 12-shell Eulerian regression with analytic H₂ cooling,
the original and revised simulations start with identical checkpoints.
Both accept 2e6 s and 3e6 s with 9 and 6 Newton iterations and 10 and 8
GMRES iterations, respectively. Error estimates and conservation CSVs
agree exactly. The [step 2 fields](eulerian.csv) differ by at most
5.68e−14 K in temperature, 5.09e−13 cm/s in radial speed and 8.67e−19
in chemical fractions. The largest difference in convective speed is
1.63e−26 cm/s against a reference maximum of just 1.27e−21 cm/s.
The table uses each field's reference maximum for relative differences.
Density, enclosed mass, radii and nuclear abundances agree exactly.
The managed split and continuous runs also agree on the revised
solver with both log and sinh spacing. These are short regression
tests. They do not bound differences during later collapse.

## Coupled Run 57 intervals

Start each trial from the preceding original checkpoint. Require a
single accepted step at the exact two-part reference clock. Both
solvers use the same cap. In particular this bypasses the rejected
proposal at 328. This compares two numerical maps, without chaining
the resulting states. The original controls reproduce the archived
fields and H₂ level populations exactly.

| Step | Maximum relative ΔT | Relative change of escaped H₂ energy | Sum of absolute radiation residuals, original (erg) | Revised (erg) |
|---|---:|---:|---:|---:|
| 280 | 3.39e−14 | +8.70e−16 | 2.984e39 | 1.977e39 |
| 321 | 5.24e−14 | −1.83e−15 | 3.828e40 | 3.294e40 |
| 328 | 9.92e−14 | −7.28e−15 | 1.163e40 | 1.075e40 |

The [field comparison](fields.csv) retains the maximum absolute
difference per field and its location. The temperature column above
uses the maximum fractional difference at any shell. The
[interval ledger](intervals.csv) distinguishes whole-step imbalance
from sums of signed and absolute radiation residuals. At step 280
the signed radiation sum even changes sign. The decrease of the
absolute sum on three examples cannot demonstrate convergence.
The [unresolved radiation equations](../surface/later/trace/README.md)
remain a limitation on scientific use.

## Solver checks

Smoke, the 61 workflow checks, 12,571 solver checks and 130 separate
second-order response checks passed. Production passed 395 of 399
checks, including both 50-step restart cases, complementarity and
the radiative relaxation order test. Four D1 assertions failed.
The [earlier derivative study](../../production-slopes/README.md)
describes the distinct issues in the D1 fixture.

| Test line | Original | Revised | Requirement |
|---|---:|---:|---:|
| 442 cloud E₁ | 1.5835e−6 | 1.5835e−6 | < 1e−6 |
| 472 cloud F₄ | 1.10044e−4 | 1.10044e−4 | < 1e−4 |
| 526 front rows needing the cancellation exception | 4 | 2 | 4 to 5 |
| 532 front thermal derivative, convection off, best | 6.5130e−9 | 6.5130e−9 | < 2e−9 |

Line 526 is the additional failure. With convection enabled, the
original H⁺ row at node 14 and D⁺ row at node 20 no longer need the
exception. H⁺ at 12 and velocity at 36 still do. Both test logs have
zero nonfinite derivatives and zero unexplained rows in this check.
The count alone cannot verify the derivatives. All gates and tolerances
were retained. The extra finite difference spacing from `54c5d2d` is
already included in the separate convective-speed check, which passes.

## Reproduce

Use the [original Run 57 settings](../surface/later/README.md),
including TABLES, RUN and single-thread limits. Set PIN57 to the
combined through-328 `prefix.sha256` there, BASE to the `900a318f`
project, FIX to `2ac3f0ee` with the same Manifest, and OUT to a new
directory. From the verification checkout in Bash

```bash
set -eo pipefail
mkdir "$OUT"
for label in original fixed
do
  solver=$BASE
  if [[ $label == fixed ]]; then solver=$FIX; fi
  julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$solver" \
    scripts/cloud_zero_update.jl "$TABLES" "$RUN" "$PIN57" "$OUT/$label" {0..328}
done
python3 -B test/check_cloud_zero_update.py "$RUN" "$PIN57" "$OUT/original" "$OUT/fixed" \
  | cmp - docs/verification/z19-density/rounding/rounding.csv
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$FIX" \
  "$FIX/test/test_simplex_rounding.jl"
for label in before after
do
  solver=$BASE
  if [[ $label == after ]]; then solver=$FIX; fi
  "$solver/bin/titan" run eulerian --out "$OUT/$label" --nz 12 --steps 2
  "$solver/bin/titan" status "$OUT/$label"
done
python3 -B test/check_rounding_eulerian.py "$OUT/before" "$OUT/after" "$OUT/eulerian.csv"
cmp "$OUT/eulerian.csv" docs/verification/z19-density/rounding/eulerian.csv
"$FIX/bin/titan" test workflow
for solver in "$BASE" "$FIX"
do
  label=original
  if [[ $solver == "$FIX" ]]; then label=fixed; fi
  julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$solver" -e '
include("scripts/refine_cloud_step.jl");include("scripts/verified_cloud.jl")
lit,root,pin,out = ARGS
steps=[280,321,328]
inputs=sort!(unique(vcat(steps.-1,steps)))
verify_cloud_inputs(root,pin,inputs)
tables=replay_tables(lit,root)
mkdir(out)
for k in steps
    refine_cloud_step(tables,root,joinpath(out,string(k)),k,[1];sensitivity_limit=1,radiation=true)
end
verify_cloud_inputs(root,pin,inputs)
' "$TABLES" "$RUN" "$PIN57" "$OUT/intervals-$label"
done
python3 -B test/check_rounding_intervals.py "$RUN" "$(dirname "$PIN57")" \
  "$OUT/intervals-original" "$OUT/intervals-fixed" "$OUT/compare"
for name in fields intervals
do
  cmp "$OUT/compare/$name.csv" "docs/verification/z19-density/rounding/$name.csv"
done
for tier in smoke solver
do
  "$FIX/bin/titan" test "$tier"
done
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$FIX" \
  "$FIX/test/test_lresp_exact_second_order.jl"
"$FIX/bin/titan" test production
```
