# Exact velocity at the prescribed boundary

The [Run 57 audit](../crossing/README.md) found tiny velocities at
the fixed origin. This separate trial applies `ec6e51d6` to
`900a318f` as `e70562cc` on `science-density-boundary`. No checkpoint
from the trial enters Run 57.

The prescribed equation is u − u_bc = 0. Its Newton row has just
one nonzero derivative, unity. When that equation already holds,
the exact update to that velocity is zero. Restrict the trial
direction there before any norm or line search evaluation. Leave
a displaced guess free to converge. The residual and the restriction
use the same boundary functions, including a moving piston or
prescribed outer inflow. Free surfaces keep the momentum equation.
This rule has no tolerance and does not damp interior motion.

## Replay from step 70

The first [trial](trial.csv) starts at the last checkpoint with
zero origin velocity and uses the archived duration. A separate
uncapped advance reproduced its endpoint exactly. Continue to step
72 with the existing workspaces and repeat from the saved trial with
fresh ones. The [restart check](restart.csv) found identical states
and step results. Observing the trial at step 71 gave identical
133 radial fields and 48 scalars with fresh and retained workspaces.

| Step | Run 57 origin (cm/s) | Trial origin (cm/s) | First interior face in both (cm/s) |
|---|---:|---:|---:|
| [71](fields71.csv) | −4.29518e−92 | 0 | −1.48749e−4 |
| [72](fields72.csv) | +4.15266e−38 | 0 | −1.54370e−4 |

The two HDF5 comparisons each find one differing value, the first
element of `/state/u`. This isolates the boundary error on these
steps. It cannot explain the earlier startup wave. The calculation
had no such violation through step 70.

## Repeat

Use the same Julia 1.12.6 environment and inputs as [Run 57](../README.md).
Set SOLVER to `e70562cc`. Set PIN to the full prefix through step 72
from the crossing check. Run from the verification checkout with an
empty OUT directory. Use a single numerical thread throughout.
The two final HDF5 comparisons are expected to report a difference
and exit with status 1.

```sh
d=docs/verification/z19-density/boundary
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/replay_cloud_radiation.jl --trial "$TABLES" "$RUN" "$PIN" "$OUT/trial" 71
first="$OUT/trial/trial_000000071.h5"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/check_cloud_restart.jl "$TABLES" "$RUN" "$PIN" 71 "$OUT/restart" "$first"
last="$OUT/restart/continued.h5"
cmp "$d/restart.csv" "$OUT/restart/restart.csv"
cmp "$d/trial.csv" "$OUT/trial/trial.csv"
cmp "$d/trial_work.csv" "$OUT/trial/trial_work.csv"
python3 -B scripts/compare_cloud_states.py "$RUN/ck/ck_000000071.h5" "$first" | cmp - "$d/fields71.csv"
python3 -B scripts/compare_cloud_states.py "$RUN/ck/ck_000000072.h5" "$last" | cmp - "$d/fields72.csv"
h5diff -r "$RUN/ck/ck_000000071.h5" "$first"
h5diff -r "$RUN/ck/ck_000000072.h5" "$last"
```
