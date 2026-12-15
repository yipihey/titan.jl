# Why Run 66 repeatedly shortened its timestep

The controller discarded **1,373 of 2,223 GMRES iterations** at
steps 74–79. Each step converged twice. Its first solution exceeded
the time-error limit of 1.2. The second passed that test, typically
with an estimate close to 0.52. The small estimate then allowed the
controller to increase the duration again. The accepted durations
fell at every step even though all six outgoing proposals grew.

| Steps | Largest rejected term | Shells | Accepted GMRES | Discarded GMRES |
|---|---|---|---:|---:|
| 74–76 | log temperature | 65, 65, 64 | 287 | 619 |
| 77–79 | log density | 67, 66, 66 | 563 | 754 |
| 80–81 | No rejection | — | 613 | 0 |
| 82 | log density | 58 | 408 | 253 |

The [error record](fixed/errors.csv) retains the largest contribution
from each equation family at all 16 attempts. The [audit](fixed/check/peaks.csv)
recomputes the estimates from the start, TR and endpoint values.
The [work breakdown](fixed/check/work.csv) subtracts the linear work
in the two [accepted stages](fixed/lines.csv) from the step total.
The accepted Newton count omits discarded work. Counting all H₂
requests including cache hits gives 42 discarded out of 91. The
retries all pass the stage solves. There are no extra endpoint
fallbacks in the observed call counts.

Neither physical restriction in `5c940226` can shorten these proposals.
Across [all 100 shells at steps 73–82](audit/physical.csv), temperature
stays below 1,238 K, density below 1.11 × 10⁻¹⁶ g cm⁻³ and radial cell
column below 0.371 g cm⁻². Each is outside its respective activation
range starting at 2,800 K, 10⁻¹² g cm⁻³ and 20 g cm⁻². The new
compression test is nested inside those restrictions. Applying it to
this cloud would require an independent justification.

## Fixed-flight replay

Starting at the original step 73 checkpoint, the [fixed-flight
cache](../README.md#reusing-individual-flight-coefficients) preserves
[the full native state and both stage datasets](audit/comparison.csv)
at every step through 82. The test also recomputes the angular
history and checks its digest. All [endpoint differences](audit/matched.csv)
are zero. This is a reproducibility check for the thin streaming
experiment over this interval.

Omit step 74 from timing because the new process compiles the solver
and starts with an empty H₂ cache. Over 75–82 the two runs used the
same 3,238 linear iterations, 5,005 transport calls and 73 H₂ transfers.
The [original](../reference/leg/cost.csv) took 381.93 s and the
[replay](fixed/cost.csv) took 333.31 s including instrumentation.
Cumulative allocations were 9.32 and 9.37 GB. This is one observation
on a shared machine, with no evidence of reduced allocation volume.

## Reproduction

With a fresh OUT directory, check the versioned numerical records using
Python. The second block requires the [parent coupled runs and fixed
replay](../README.md#replaying-the-fixed-flight-calculation) including
the full HDF5 states.

```bash
set -eo pipefail
f=docs/verification/z19-ion-secant/characteristics/coupled/fluence
z="$f/retries"
python3 -B test/check_stream_retries.py "$f/reference/leg" "$z/fixed" fixed 82 "$OUT/fixed-work"
diff -r "$OUT/fixed-work" "$z/fixed/check"
```

```bash
python3 -B test/check_stream_retries.py "$f/reference/leg" "$OUT/fixed-retry" fixed 82 \
    "$OUT/screen" "$OUT/control"
cmp "$OUT/screen/physical.csv" "$z/audit/physical.csv"
for file in comparison matched; do
    cmp "$OUT/fixed-compare/$file.csv" "$z/audit/$file.csv"
done
```
