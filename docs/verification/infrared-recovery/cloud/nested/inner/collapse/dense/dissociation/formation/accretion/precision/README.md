# Atomic line precision through the first timestep retries

Run 103 started from the Run 102 checkpoint at 1772 with
`solver.compensated_atomic_lines` enabled. Run 102 used solver
`b5830409d6b7bbd651134ec692a7624db3da94f2` and Run 103 used
`7c9555731060fcfd8f68859959f830eacdd18114`. See the separate
[restart checks](../restart/README.md) for the Julia loading experiment.
The input check compared both configurations, boundary and manifest,
then compared the state, angular history, controller and metadata at
handoff. The trial used the existing package image. No timestep or
coupling tolerance changed.

## Work per simulated day

The first time error retry in the Run 102 segment occurred at step
1792. Count whole steps through that physical time on both branches,
including unsuccessful proposals. Run 103 first passed the target
at its own step 1792, **42,352 s later** in physical time. Compare
rates using each actual duration. The two sets of step integrals
have different upper limits.

| Measurement | Run 102 | Run 103 |
|---|---:|---:|
| Days covered | 14.818 | 15.308 |
| GMRES iterations per day | 169.0 | 129.0 |
| GMRES iterations in total | 2,504 | 1,975 |
| Of those, outside retained stages | 131 | 177 |
| Time error retries | 1 | 2 |
| H₂ transfers | 106 | 112 |
| Gas solves in retained stages | 167 | 81 |
| Minimum repeats at a held field | 87 | 1 |
| Median peak shell radiation residual | 0.0614 | 6.87 × 10⁻⁷ |
| Worst peak shell radiation residual | 0.195 | 2.29 × 10⁻⁶ |
| Maximum H₂ relative or thermal defect | 1.69 × 10⁻⁸ | 1.97 × 10⁻⁸ |

The trial needed **23.7% fewer GMRES iterations per simulated day**
despite retrying twice. Both attempts at 1792 in Run 102 and at 1790
and 1791 in Run 103 passed the radiation midpoint check. The saved
time error counts mark the rejections. Separately, the stage counts
indicate much less repeated gas work per held H₂ field. The lower
bound subtracts all transfer requests and cache reuses, including
those from discarded attempts, from retained gas solves plus two
stage initializations, with a minimum of zero per step. The wall
times include startup compilation on the trial and scheduling pauses
on the host. Use iteration counts for this comparison.

In each shell, sum absolute stage contributions to the continuum
energy residual over all groups, divide by final shell radiation
energy and take the largest shell ratio per accepted step. Group 2
contributed most in the worst shell on all 20 baseline steps and
none of the trial steps. This measures equation balance. Neither
this ratio nor global energy closure establishes temporal accuracy.

## Physical comparison

The [stage replay](curvature/README.md) identifies the H₂ term that
triggered both retries and measures the contributions of chemistry,
advection and mixing to the abundance change in that shell.

Only the first advance ended at the same exact clock in both histories.
At step 1774 the two clocks already differed by about 7.5 microseconds.
Use both clock words to bracket each subsequent baseline time. Estimate
each quantity by linear interpolation between trial outputs on the same
spherical grid. The table reports the maximum absolute difference divided
by the baseline peak magnitude. The final column uses the full difference
between trial endpoints in the same norm. It gives a scale for the time
sampling and does not bound interpolation error.

| At Run 102 step 1792 | Difference | Endpoint span |
|---|---:|---:|
| Temperature | 6.55 × 10⁻⁷ | 8.42 × 10⁻⁴ |
| Density | 5.29 × 10⁻⁹ | 3.66 × 10⁻⁴ |
| Outer face velocity | 3.25 × 10⁻⁶ | 2.41 × 10⁻³ |
| H₂ abundance | 2.84 × 10⁻⁵ | 5.87 × 10⁻³ |
| Mass inside initial surface | 3.44 × 10⁻⁷ | 2.06 × 10⁻³ |
| H₂ escape power | 7.13 × 10⁻⁹ | 1.08 × 10⁻⁶ |

Face 25 encloses the first 24 shells, at 6.14017 × 10¹¹ cm. Its
enclosed mass from the two density words and shell volumes is
0.05689817 M☉ in the baseline and an estimated 0.05689815 M☉ in the
trial. The face selection remained unchanged in this interval.
The [full overlap comparison](overlap/README.md) follows the next
surface change. Independent time refinement is still needed. The
trial is a separate trajectory.

## Replay

[Costs](cost.csv) · [Profiles](profiles.csv) · [Trial ledgers and samples](comparison.tar.xz)

The archive stores the new pin and the selected radial quantities only.
The parent pin is shared with the [full branch audit](../README.md).
Run with Python 3.11 or later from the verification checkout.

```sh
d="docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/accretion/precision"
w=$(mktemp -d)
(cd "$d" && shasum -a 256 -c checksums.sha256)
tar -xJf "$d/../ledgers.tar.xz" -C "$w"
tar -xJf "$d/comparison.tar.xz" -C "$w"
export PYTHONPATH=scripts:test
python3 -B test/test_line_span.py
python3 -B test/check_line_span.py "$w/pin1828" "$w/trial" "$w/out" \
    1774 1780 1788 1791 --through 1792 --samples "$w/samples.csv"
cmp "$w/out/samples.csv" "$w/samples.csv"
cmp "$w/out/profiles.csv" "$d/profiles.csv"
cmp "$w/out/cost.csv" "$d/cost.csv"
```

To verify the trial pin and extract both sets of samples again, use
the original managed directories in `RUN102` and `RUN103`, with HDF5
command-line tools available. This reads only the committed trial
prefix, even as the simulation advances.

```sh
python3 -B - "$RUN103" "$w/trial" <<'PY'
import sys
from pathlib import Path
from cloud_prefix import collect
run,pin = map(Path,sys.argv[1:])
for name,data in collect(run,1792,start=1772).items():
    assert data==(pin/name).read_bytes(),name
PY
python3 -B test/check_line_span.py "$w/pin1828" "$w/trial" "$w/live" \
    1774 1780 1788 1791 --through 1792 --sources "$RUN102" "$RUN103"
diff -r "$w/out" "$w/live"
```
