# Time refinement at the first candidate shock

Both coarse trajectories agree on temperature to 3.48 K at
the step 280 clock. Both differ from the quarter-step reference
by over 39 K. A close match between the two coarse solutions
would underestimate the effect of temporal resolution.

The [original solver](../README.md) advances four accepted
intervals from 276. The refinement starts at the same checkpoint,
dividing each original accepted interval into two or four equal
parts. It matches both clock words after each original duration.
The original solver and its acceptance tests remain active.
The [refined trajectories](check.csv) require exactly eight
and sixteen accepted steps. The compression trial changes the
first proposal only and chooses subsequent steps independently.

## Maximum discrepancies over the radial profiles

All entries are measured against the same quarter-step endpoint.
The density column uses the largest pointwise relative discrepancy.
All other columns show maximum absolute differences.

| Path | Density | T (K) | H₂ fraction | Bulk speed (cm/s) | Convective speed (cm/s) |
|---|---:|---:|---:|---:|---:|
| [Original](quarter-original.csv) | 0.277% | 42.83 | 0.002630 | 1914 | 20.98 |
| [Compression cap](quarter-capped.csv) | 0.388% | 39.35 | 0.002555 | 1581 | 25.54 |
| [Half steps](quarter-half.csv) | 0.0622% | 8.23 | 0.000521 | 420 | 4.22 |

The relative ranking of the two coarse paths agrees with the
[original](half-original.csv) and [capped](half-capped.csv)
comparisons against the half-step solution. The cap reduced work
and improved some fields, with worse density and convection
agreement. Keep the cap experimental.

The central temperatures at the original, half and quarter
resolutions are 9196.02, 9161.42 and 9153.19 K. The successive
changes decrease by a factor of 4.20. The corresponding central
H₂ fractions are 0.12350, 0.12561 and 0.12613. This short local
test cannot establish accuracy over the preceding evolution.
The sum of absolute step energy imbalances grows from
8.12 × 10³⁴ to 1.71 × 10³⁵ to 4.44 × 10³⁵ erg as the number
of steps increases. The accumulated absolute continuum residual
falls from 3.00 × 10³⁴ to 1.65 × 10³⁴ erg. These are different
budgets and refinement alone does not eliminate both.

## Reproduction

Use the [Run 63 environment](../../../README.md), the [compression
trial](../README.md) in `$OUT/density276` and its verified prefix.
Every control checkpoint must match. The quarter-step reference
is the endpoint of 16 accepted substeps. Comparing the clocks
includes their low words and requires no interpolation.

```bash
p=docs/verification/z19-ion-secant/newton/secant/surface/compression/refinement
o="$OUT/finer280"
r="$OUT/density276/276"
d="$OUT/through283"
"${j[@]}" scripts/cloud_retry_window.jl "$TABLES" "$Y" "$d/prefix.sha256" "$o" 276 280 1 2 4 --native-series
python3 -B test/check_cloud_window.py "$Y" "$d/prefix.sha256" "$o" 276
python3 -B scripts/compare_cloud_window.py "$Y" "$d/prefix.sha256" "$o" 276 280 1 2 4 | cmp - "$p/check.csv"
half="$o/bins-2/trial-284.h5"
quarter="$o/bins-4/trial-292.h5"
original="$Y/ck/ck_000000280.h5"
trial="$r/trial-280.h5"
python3 -B scripts/compare_cloud_states.py "$half" "$original" | cmp - "$p/half-original.csv"
python3 -B scripts/compare_cloud_states.py "$half" "$trial" | cmp - "$p/half-capped.csv"
python3 -B scripts/compare_cloud_states.py "$quarter" "$original" | cmp - "$p/quarter-original.csv"
python3 -B scripts/compare_cloud_states.py "$quarter" "$trial" | cmp - "$p/quarter-capped.csv"
python3 -B scripts/compare_cloud_states.py "$quarter" "$half" | cmp - "$p/quarter-half.csv"
```
