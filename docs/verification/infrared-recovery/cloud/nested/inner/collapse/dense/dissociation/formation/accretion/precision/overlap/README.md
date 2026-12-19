# Run 103 across the outward surface change

The compensated atomic line trial covered all **27.786 days** from
the shared checkpoint at step 1772 to the final Run 102 clock. Its
first output beyond that clock was step 1823, 3666.2 s later. This
is a numerical comparison between two separate accretion trajectories.
See the [input and retry checks](../README.md) for the configurations
and the [shell budget](../curvature/README.md) for the H₂ constraint.
The [Run 103 endpoint and Run 104 handoff](native.md) include the
first curvature measurements recorded directly by the solver.
The [step 1822 refinement](refinement/README.md) tests the largest
optical residual and identifies a separate IR flux convergence issue.
The [Run 104 photosphere audit](photosphere/README.md) separates the
change of sampling radius from changes in convection at the shock.

## Solver work and radiation balance

| Measurement | Run 102 | Run 103 |
|---|---:|---:|
| Complete advances | 56 | 51 |
| Physical duration (s) | 2,400,746 | 2,404,412 |
| Stage failure retries | 2 | 0 |
| Accuracy retries | 1 | 2 |
| GMRES iterations including retries | 6200 | 4761 |
| GMRES iterations per simulated day | 223.1 | 171.1 |
| H₂ transfers including retries | 286 | 267 |
| Retained gas solves | 360 | 205 |
| Lower bound on repeats at a held field | 135 | 1 |
| Median peak local radiation residual | 0.07843 | 5.89 × 10⁻⁷ |
| Largest local radiation residual | 0.3735 | 0.0006735 |
| Sum of absolute radiation residuals (erg) | 2.059 × 10⁴⁰ | 1.474 × 10³⁵ |
| Signed total energy imbalance (erg) | +1.368 × 10³⁶ | +1.107 × 10³⁶ |

Each cost includes all complete steps to cover the common interval.
Because the duration differs slightly, the **23.3% reduction** uses
GMRES iterations per simulated day. Wall times include compilation,
pauses and differing host loads. The mean escaping H₂ power was
1.97853 × 10³⁶ erg/s in both windows.

The local ratio sums absolute TR and BDF contributions across groups
in a shell and divides by its final radiation energy. The largest
baseline ratio occurred at step 1804 in shell 15, with the optical
group contributing most. The trial maximum was at step 1822 in shell
26, also dominated by the optical group. The increase there near the
moving accretion shock needs independent timestep refinement. A lower
equation residual does not by itself demonstrate accurate evolution.

## Accretion at a fixed radius

The identified surface moved from face 25 to 26 in both calculations.
The sampled crossing intervals in seconds since the common start were
(2,005,478.9, 2,047,328.5] for Run 102 and (2,004,438.8, 2,046,120.4]
for Run 103. These overlap. The exact crossing times are unresolved.

| Rates over the crossing step (M☉/yr) | Run 102 step 1818 | Run 103 step 1815 |
|---|---:|---:|
| Change of reported surface mass | 1.33331 | 1.33800 |
| Inside 8.82588 R☉ throughout | 0.0759302 | 0.0759380 |
| Inside 11.42796 R☉ throughout | 0.0889738 | 0.0889770 |

The two fixed-radius estimates agree across runs to within 0.011%
despite the slightly different intervals. The switch adds most of an
entire shell to the reported mass. See the [Run 102 audit](../../README.md)
for both choices of radius. A derivative of the selected mass alone
would greatly overestimate the inflow.

## Comparison on common clocks

The first advance has an exact common endpoint. At the five later
baseline times, linearly interpolate the two adjacent trial profiles
in physical time using both clock words. Use the fixed grid and
retain the original face indices. No interpolation of the chosen
surface or its mass is used. Each column gives the largest absolute
difference divided by the baseline peak magnitude at that time.

| Observable | Largest among six comparisons | At final Run 102 time | Trial endpoint span there |
|---|---:|---:|---:|
| Temperature | 2.00 × 10⁻⁵ | 1.14 × 10⁻⁶ | 1.84 × 10⁻³ |
| Density | 2.96 × 10⁻⁷ | 7.32 × 10⁻⁸ | 2.53 × 10⁻⁴ |
| Outer face velocity | 9.02 × 10⁻⁶ | 1.28 × 10⁻⁶ | 2.39 × 10⁻³ |
| H₂ abundance | 6.07 × 10⁻⁵ | 1.21 × 10⁻⁵ | 4.74 × 10⁻³ |
| Mass within face 25 | 1.09 × 10⁻⁶ | 3.61 × 10⁻⁷ | 1.41 × 10⁻³ |
| Escaping H₂ power | 7.19 × 10⁻⁷ | 4.47 × 10⁻⁹ | 4.66 × 10⁻⁶ |

The largest differences all occur at baseline step 1819, just after
the surface change. The final column is the full variation across the
trial interpolation interval, in the same norm. It describes sampling
sensitivity. These comparisons cannot distinguish temporal truncation
error from interpolation or accumulated numerical differences.

## Reproduce

[Work](cost.csv) · [Common times](profiles.csv) · [Face samples](faces.csv)
· [Crossing](switches.csv) · [Ledgers and radial samples](comparison.tar.xz)

From the verification checkout with Python 3.11 or later

```sh
d="docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/accretion/precision/overlap"
w=$(mktemp -d)
(cd "$d" && shasum -a 256 -c checksums.sha256)
tar -xJf "$d/../../ledgers.tar.xz" -C "$w"
tar -xJf "$d/comparison.tar.xz" -C "$w"
export PYTHONPATH=scripts:test
python3 -B test/test_line_span.py
python3 -B test/check_line_span.py "$w/pin1828" "$w/trial" "$w/out" \
    1796 1804 1817 1818 1819 --samples "$w/samples.csv"
cmp "$w/out/samples.csv" "$w/samples.csv"
cmp "$w/out/profiles.csv" "$d/profiles.csv"
cmp "$w/out/cost.csv" "$d/cost.csv"
python3 -B test/check_accreting_branch.py "$w/trial" "$w/surface" --samples "$d/faces.csv"
cmp "$d/switches.csv" "$w/surface/switches.csv"
```

For an independent extraction, set RUN102 and RUN103 to the original
directories. Use the HDF5 command-line tools with the same checkout.

```sh
python3 -B - "$RUN103" "$w/trial" <<'PY'
import sys
from pathlib import Path
from cloud_prefix import collect
run,pin = map(Path,sys.argv[1:])
for name,data in collect(run,1823,start=1772).items():
    assert data==(pin/name).read_bytes(),name
PY
python3 -B test/check_line_span.py "$w/pin1828" "$w/trial" "$w/live" \
    1796 1804 1817 1818 1819 --sources "$RUN102" "$RUN103"
diff -r "$w/out" "$w/live"
python3 -B test/check_accreting_branch.py "$w/trial" "$w/faces" --source "$RUN103"
diff -r "$w/surface" "$w/faces"
```
