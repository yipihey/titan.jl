# Does the weak LW band slow the moving grid through 200,000 s?

The [full comparison](endpoint/README.md) now reaches the common
endpoint at 280,078.95 s on all four grids.

Changing only the LW energy stopping tolerance would have saved zero
iterations along the recorded paths. These four [component experiments](../README.md)
restart Run 69 at step 260. They include H₂ line transport, six continuum
groups, moving gas shells and a static halo. They omit convection and
turbulence and initialize H⁻ and H₂⁺ to zero. The result cannot establish
which residual limits the full z = 19 calculation.

[Work and transfer](steps.csv) · [Inner faces](inner.csv) · [Grid comparison](rms.csv)

| Grid | Accepted steps | Corrections | LW largest | LW alone | Retries | Failed checks on retries | Peak first-face speed, signed (m/s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8× T | 284 | 1835 | 362 | 0 | 8 | 64 | +269.96 |
| 8× G | 304 | 1951 | 390 | 0 | 10 | 80 | +488.07 |
| 4× H₂ | 187 | 1286 | 246 | 0 | 0 | 0 | −27.46 |
| 8× H₂ | 248 | 1612 | 306 | 0 | 0 | 0 | +28.55 |

Work includes the first accepted step that brackets the requested time
from above. The LW columns count accepted-attempt corrections. In the
144 above-target observations on rejected attempts, LW also never
failed alone. The test checks all other residuals and the face force
against the original 10⁻⁸ target. It cannot measure a different Newton
path or the cost of constructing a radiation operator.

Velocity extrema and integrated sources use only accepted samples at
or before 200,000 s. In each native mass shell sum the forward shielded
loss of 2 n(H₂) / n(H)ₜₒₜ from the implicit abundance equation. The
maximum of these sums over the four grids is 4.83 × 10⁻⁷ rounded up.
Restricting increments to endpoints in the shielding fit's range of
10–10,000 K gives at most 2.85 × 10⁻¹¹. Hot extrapolations dominate the
former statistic. Neither quantity includes the inverse reaction.

For the continuum, sum absolute net group 3 energy increments per gram
divided by the endpoint P/ρ, then take the largest shell sum. This is
at most 3.45 × 10⁻⁸. The largest individual step is below 9.70 × 10⁻¹⁰.
This normalization uses the endpoint so every record can be checked
from the binary stream. The earlier raw report used the start of the
step. Small realized net exchange can coexist with large absorption
and emission. A residual left in either exchange term can heat the gas.

## Resolution and the center

With molecular reconstruction none of the ten inner faces moved outward
at 4×. At 8× the first eight did, with the first recorded positive
velocity at face 1 at step 194, 181,448 s. The central shell has zero
direct viscous heat on all four grids. At step 194 the pressure,
gravity (including halo), viscosity and radiation accelerations at
face 1 were +7.60252, −4.71046, −0.000204 and +2.71 × 10⁻⁷ cm/s².
Their sum gives the observed +2.89186 cm/s². These are the midpoint
force terms in test/check_ion_dynamics.py using the two adjacent shells
and half their combined mass. The central temperature is already
32,689 K. This force decomposition identifies the immediate impulse.
It cannot rule out indirect radiation effects or establish a physical
rebound.

Across original mass surfaces 10–25, trying all four pairs of bracketing
samples gives an RMS velocity difference of 146–194 m/s for 4× versus
8× molecular reconstruction, up from 37–65 m/s at 100,000 s. The
pressure difference spans 11.0–14.4%. Pressure uses volume weights,
density uses total mass over total volume, and T and H₂ use mass weights.
The RMS gives equal weight to each original interval. Relative differences
use the right grid's later sample as denominator. Both space and time
discretizations vary. The small early transient does not demonstrate
convergence.

## Replay

The [contracts](bundle.json) identify the solver inputs. Each SHA-256
in steps.csv covers the original binary header and exactly the recorded
number of complete frames. The full raw step directories and a frozen
31 MiB binary bundle are retained locally outside Git. For independent
regeneration use the [original revisions and launch commands](../../README.md#reproduction)
with the long target unchanged and the [publisher](../README.md#reproduction).
The earlier Git archives only cover the shorter comparison. With VIEW
pointing to the published front directory, run

```sh
export PYTHONPATH=test:scripts
python3 -B test/test_ion_lw_work.py
python3 -B test/test_ion_lw_work.py "$VIEW" "$MOTION"
python3 -B test/check_front_prefix.py "$VIEW" 200000 "$OUT"
for table in steps inner rms; do
    cmp "$OUT/$table.csv" "$MOTION/late/$table.csv"
done
```

MOTION is the parent directory of this report. OUT must be a new
directory. The 100,000 s regression checks 40 face histories at their
extrema, all 18 overlapping RMS summaries and the counts from the
original attempt logs. The local traction identity matches the rounded
area multiplications used by Julia. A one-ulp discrepancy in squaring
the outer radius of shell 41 on step 458 of 8× T was amplified by
nearly cancelling fluxes. Momentum and work retain the independent
power evaluation and all original thresholds.
