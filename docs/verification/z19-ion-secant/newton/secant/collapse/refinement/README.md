# Independent time refinement during the accelerating collapse

The original solver reproduced all eleven accepted checkpoints
from 244 through 254. Two new trajectories start at 243 and
split the original accepted durations into halves and quarters.
The [time checks](check.csv) require exact agreement of both
clock words at every original endpoint. They show 22 and 44
accepted substeps respectively. The density predictor uses its
own time grid and shares the starting and final states in time
only. It does not supply the reference.

## Largest differences from the quarter-step reference

Density is the largest pointwise relative difference. Other
columns give the largest absolute differences, across all shells
or velocity faces at the exact time of managed step 254.

| Path | Density | T (K) | H₂ fraction | Velocity (cm/s) |
|---|---:|---:|---:|---:|
| [Original](quarter-original.csv) | 2.750% | 4.621 | 0.0006194 | 1953 |
| [Density predictor](quarter-capped.csv) | 2.464% | 3.885 | 0.0004493 | 1772 |
| [Half steps](quarter-half.csv) | 0.521% | 0.853 | 0.0001059 | 377 |

The [original](half-original.csv) and [trial](half-capped.csv)
comparisons against the half-step trajectory give the same
ranking. The predictor is closer on all four measures. The
difference between the two coarse paths alone understates
the time discretization effect. The local estimator scale
of 0.005 does not imply a global 0.5% density error bound.

The sum of absolute energy imbalances increases from 3.94 × 10³⁵
to 2.17 × 10³⁶ to 1.47 × 10³⁷ erg on the three original-solver
grids. The last value is 2.50 × 10⁻⁷ of the escaped H₂ energy.
This comparison changes temporal resolution while retaining
the same nonlinear and transfer tolerances. No exact solution
is known here. Additional refinement with tighter coupling and
a check across the change of leading equation are warranted
before using the predictor in the continuous calculation.

## Reproduction

Use the [Run 63 environment](../../README.md), the [collapse
trial](../README.md) in `$OUT/collapse254` and its verified prefix.
Every control checkpoint must match. The quarter-step reference
is the endpoint of 44 accepted substeps. Comparing the clocks
includes their low words and requires no interpolation.

```bash
p=docs/verification/z19-ion-secant/newton/secant/collapse/refinement
o="$OUT/finer254"
r="$OUT/collapse254"
d="$OUT/through254"
"${j[@]}" scripts/cloud_retry_window.jl "$TABLES" "$Y" "$d/prefix.sha256" "$o" 243 254 1 2 4 --native-series
python3 -B test/check_cloud_window.py "$Y" "$d/prefix.sha256" "$o" 243
python3 -B scripts/compare_cloud_window.py "$Y" "$d/prefix.sha256" "$o" 243 254 1 2 4 | cmp - "$p/check.csv"
half="$o/bins-2/trial-265.h5"
quarter="$o/bins-4/trial-287.h5"
original="$Y/ck/ck_000000254.h5"
trial="$r/trial-255.h5"
python3 -B scripts/compare_cloud_states.py "$half" "$original" | cmp - "$p/half-original.csv"
python3 -B scripts/compare_cloud_states.py "$half" "$trial" | cmp - "$p/half-capped.csv"
python3 -B scripts/compare_cloud_states.py "$quarter" "$original" | cmp - "$p/quarter-original.csv"
python3 -B scripts/compare_cloud_states.py "$quarter" "$trial" | cmp - "$p/quarter-capped.csv"
python3 -B scripts/compare_cloud_states.py "$quarter" "$half" | cmp - "$p/quarter-half.csv"
```
