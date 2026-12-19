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
