# Does a zero Newton update preserve the cloud?

Yes for all 329 Run 57 checkpoints with solver commit `2ac3f0ee`.
The original solver `900a318f` changes some fractions by one or two
units in the last place. These are re-evaluations of the same saved
states. The simulation, solver captured at launch, and checkpoints are
unchanged. This test says nothing about the amplitude of a startup wave.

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
```
