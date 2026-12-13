# Resolving the slow retry at step 34

Run 55 needed 444.29 s for [step 34](continued/solver.csv). A proposed
2.36373e10 s interval failed in the BDF stage. Halving it succeeded.
The temperature difference between the first two shells stayed small.
The maximum scaled residual during the stall was the convection equation
at Newton node 129, far outside those shells. This identifies an equation
in the numerical solve. It cannot validate the convection model.

## What repeated

The [original trace](descent/original.csv) shows both the initial and
fresh BDF attempts (solves 4 and 5). Each spends iterations 4–25 with
the same maximum weighted residual of 9.34317494e−7. Each of these
iterations adds 70 GMRES iterations. The repeated maximum alone cannot
show that the entire residual has stalled.

The [fallback trace](descent/cauchy.csv) records the norm of all weighted
rows. The first four Cauchy updates do decrease it. At iteration 8 the
norm is 9.477898865199422e−7 for all 12 trial step lengths, even though
individual state and residual entries change. At full length the required
decrease of half the squared norm is 2.373e−32. The spacing of the
objective is 5.049e−29. Subtracting that decrease rounds to the original
objective and the old Armijo test accepts equality.

Require a smaller computed norm as well as the original Armijo test on
the Cauchy fallback. No new threshold is needed. The existing residual
and admissibility checks still determine whether a failed line search
can end successfully. Both large-step attempts still fail, and the same
smaller step succeeds. The [strict trace](descent/strict.csv) has 763
GMRES iterations at step 34 versus 3,143, a reduction of 75.7%. The
counter is cumulative across both steps in this probe. Subtract the 16
iterations at step 33 from 779 and 3,159. No speedup of the full run
is inferred. Neither trace was used to start a subsequent calculation.

## Replay

Use the original [Run 55 solver](transient.md#continuation), verified
inputs and environment. Set CHILD to Run 55. Run from the analysis
checkout. The script checks the archived Newton source hash and inserts
logging into a private Julia process. The strict experiment adds only
the extra comparison. Both runs must reproduce steps 33 and 34 exactly,
including angular radiation, populations, timestep and controller fields.
The baseline trace predates the additional Cauchy logging.

```sh
set -eu
out=$(mktemp -d)
record=docs/verification/continuum/angular
probe() {
  target="$1"
  shift
  julia --startup-file=no --compiled-modules=existing -t1 -O2 --project="$SOLVER" \
    scripts/cloud_newton_trace.jl "$@" "$TABLES" "$CHILD" \
    "$record/continued/prefix.sha256" "$out/$target" 33 7.642091454769531e12
  cmp "$out/$target/iterations.csv" "$record/descent/$target.csv"
}
probe original
probe strict --strict-cauchy
cmp "$out/strict/cauchy.csv" "$record/descent/cauchy.csv"
```

## Later retries

Two further pairs reproduce the entire accepted state exactly under
the same stricter search. Compare the cumulative replay counters
([85–86](descent/strict85/replay.txt), [92–93](descent/strict92/replay.txt))
with the archived per-step counts for
[85–86](continued/resumed/solver.csv) and [92–93](continued/formation/solver.csv).

| Step | Original GMRES | Strict GMRES | Original Newton retries |
|---:|---:|---:|---:|
| 85 | 2196 | 714 | 1 |
| 86 | 1438 | 1438 | 1 |
| 92 | 455 | 455 | 0 |
| 93 | 3249 | 3249 | 2 |

Step 85 saves 67.5% of the linear iterations. The cold start at 92
uses six line transfers with no reuse versus five and one in the
continuous calculation. The transfer cache is transient.

During iterations 3 through 25 of solve 11 at step 86, the largest
weighted residual stays at 4.58440e−6 in node 101, group 3 flux.
The weighted norm decreases from 1.18973788e−5 to 1.18973616e−5.
At step 93, solve 7, the peak stays at 3.22713e−6 in node 121,
group 3 energy over the same iteration range. The norm decreases
from 4.07895455e−6 to 4.07892581e−6. These trials make measurable
progress in other rows. Rejecting every unchanged peak would
require a separate test of accuracy and convergence.

Use the same solver and shell variables as above.

```sh
data="$record/continued"
cat "$data/prefix.sha256" "$data/late/prefix.sha256" "$data/resumed/prefix.sha256" \
  "$data/formation/prefix.sha256" > "$out/through93.sha256"
for k in 85 92
do
  julia --startup-file=no --compiled-modules=existing -t1 -O2 --project="$SOLVER" \
    scripts/cloud_newton_trace.jl --strict-cauchy "$TABLES" "$CHILD" \
    "$out/through93.sha256" "$out/strict$k" "$k" 7.642091454769531e12 \
    > "$out/replay$k.txt"
  cmp "$out/replay$k.txt" "$record/descent/strict$k/replay.txt"
  for file in iterations cauchy
  do
    cmp "$out/strict$k/$file.csv" "$record/descent/strict$k/$file.csv"
  done
done
```
