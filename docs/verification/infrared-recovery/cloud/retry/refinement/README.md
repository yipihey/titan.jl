# Sensitivity to requested output times at the first hot IR retry

[Accepted work and energy](work.csv) · [Profiles](profiles.csv) ·
[Face 32 history](faces.csv) · [Controller](estimates.csv) ·
[LW diagnostics](exposure.csv) · [Additional steps](steps.tar.xz)

The [Run 97 replay](../README.md) used the same 529.16 s interval
from checkpoint 679 for all trials. Add two schedules with identical
thermal correction, gas state, initial angular history, microphysics
and tolerances. Constant uses one old intensity per segment. Shape
reconstructs it within the segment. Requested times divide the interval
into one, two or four equal parts. The controller can reject and retry
and the comparison driver can shorten a step to land on a clock.
All ten rejected estimates in these six cases are IR energy in shell
32. No trial had a failed nonlinear solve.

| History | Requested intervals | Accepted steps | Duration range (s) | Rejections | GMRES | Full line transfers |
|---|---:|---:|---:|---:|---:|---:|
| Constant | 1 | 1 | 529.16 | 0 | 34 | 6 |
| Constant | 2 | 21 | 11.77–48.60 | 4 | 647 | 130 |
| Constant | 4 | 24 | 8.91–36.00 | 2 | 663 | 133 |
| Shape | 1 | 1 | 529.16 | 0 | 40 | 6 |
| Shape | 2 | 10 | 32.75–88.43 | 3 | 369 | 69 |
| Shape | 4 | 8 | 56.89–75.40 | 1 | 236 | 47 |

On switching from two to four requested intervals, the largest
change in IR flux divided by the previous peak is 0.891% for constant
and 0.00658% for shape. The maximum absolute H₂ differences are
9.40 × 10⁻⁹ and 1.97 × 10⁻⁹. The maximum temperature differences
are 1.73 × 10⁻⁵ and 2.57 × 10⁻⁵ K. The summed absolute energy
imbalance divided by total H₂ escape rises from 5.65 × 10⁻⁴ to
6.22 × 10⁻⁴ for constant and 2.24 × 10⁻⁴ to 2.47 × 10⁻⁴ for shape.

Reconstruction reduces sensitivity of the endpoint flux to the
requested clocks here. The accepted grids are not nested and the
number of steps even decreases for shape. A convergence order cannot
be inferred. For production comparisons, record freely accepted
endpoints separately and account for any imposed clock constraints.
Only operation counts are used. The constant four-interval replay
was paused during other diagnostics to respect the CPU limit.
All these paths are offline experiments.

## Reproduction

From this checkout with Bash, Python 3.11 and HDF5 tools, combine the
original archive with the additional accepted checkpoints and logs.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/infrared-recovery/cloud/retry/refinement
w=$(mktemp -d)
(cd "$p/.." && shasum -a 256 -c inputs.sha256)
(cd "$p" && shasum -a 256 -c inputs.sha256)
tar -xJf "$p/../cases.tar.xz" -C "$w"
tar -xJf "$p/steps.tar.xz" -C "$w"
python3 -B test/check_hot_proposal.py refine "$w" "$w/report"
for f in attempts gates; do cmp "$p/../$f.csv" "$w/report/$f.csv"; done
for f in work profiles faces estimates exposure; do cmp "$p/$f.csv" "$w/report/$f.csv"; done
```

For a new numerical replay follow the [original instructions](../README.md)
and add `constant-2 shape-4 constant-4` after `shape-2` in the
`test/hot_proposal.jl` invocation. Use `refine` instead of `compare`
in the Python command for the expanded data. Only endpoints and
diagnostics are needed to regenerate these tables. The new archive
omits intermediate HDF5 stage snapshots.
