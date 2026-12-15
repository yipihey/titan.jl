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

## Does the growth rule from 5c940226 help?

Locally, yes. [This trial](growth/growth.csv) isolates the ceiling on
the outgoing duration. It gives the same proposals after steps 74,
75 and 76. At 77 the largest stage took ten Newton iterations. The
ceiling falls from 1.20 to 1.10. The next proposal of 8.402 × 10¹¹ s
passes on the first try with error estimate 0.985. The original
9.166 × 10¹¹ s fails at 1.228. Its retry advances only 6.416 × 10¹¹ s.
Step 78 alone consumes 255 versus 523 linear iterations, despite
22 versus 14 accepted Newton iterations.

A [simpler trial](hold/growth.csv) limits growth to unity immediately
after a time-error rejection. The accepted duration has already
passed the error test, whereas the larger rejected proposal has just
failed it. Permit further cuts, preserve the ordinary control after
a clean step and leave all physics limits, nonlinear acceptance and
error tolerances unchanged. This policy also takes fewer retries.

All trajectories start at the unmodified step 73 checkpoint. Timings
and work here include only the new interval of 5.25561681942427 × 10¹² s.
The first three use identical first attempts. The last divides every
original accepted duration in two. The [audit](audit/budget.csv)
checks both clock words, recomputes every angular transition, verifies
the source and checkpoint contracts and checks both line closure tests.
The original and all variants remain separate.

| Policy | Steps | Retries | Accepted Newton | All GMRES | H₂ transfers | IR calls |
|---|---:|---:|---:|---:|---:|---:|
| [Original with fixed flights](fixed/check/work.csv) | 6 | 6 | 91 | 2,223 | 62 | 3,574 |
| [5c940226 growth only](growth/check/work.csv) | 6 | 4 | 93 | 1,624 | 49 | 2,704 |
| [Hold after error](hold/check/work.csv) | 6 | 2 | 97 | 1,467 | 39 | 2,374 |
| [Prescribed halves](halves/steps.csv) | 12 | 0 | 157 | 1,398 | 37 | 2,452 |

The original used the free controller through 79. The adaptive trials
had to land exactly on that clock and shortened the final duration
from 6.687 to 3.404 and from 6.296 to 1.303 (10¹¹ s) respectively.
This can avert a rejection on its own. Even omitting **all** 481
GMRES iterations on the original final step leaves 1,742 through 78,
above either trial's total. The prescribed halves use future
information and serve as a resolution check. Compare work counts
rather than wall time because the hold trial shares a compiled
process with the growth trial.

| Maximum difference from halves | Temperature | Density | Face speed (cm/s) | H₂ fraction |
|---|---:|---:|---:|---:|
| Original | 0.249% | 0.240% | 54.1 | 8.04 × 10⁻⁶ |
| Growth | 0.302% | 0.261% | 115.8 | 9.17 × 10⁻⁶ |
| Hold | 0.397% | 0.368% | 115.3 | 1.14 × 10⁻⁵ |

The [profile comparison](audit/differences.csv) uses the refined
value in each relative denominator. Speed and molecular fraction
differences are absolute. All sums of absolute step imbalances
after the ray boundary correction are below 3.4 × 10⁻⁷ of integrated
H₂ escape. Small budget errors coexist with differences in profiles.
A single refinement does not establish absolute accuracy.

Keep the existing defaults. This interval favors a shorter response
to a failed time-error test. In the [longer Run 63 screen](../../../../timesteps/turns/README.md)
the proposed growth factors would increase the number of reversals
on saved states. Neither study supports tuning a general controller
to the sum of accepted Newton counts.

## Second time refinement

The [quarter-step trajectory](quarters/steps.csv) starts from the
same step 73 bundle and halves each duration from the 12-step
trajectory. Each pair of substeps reproduces both clock words at
the end of its parent interval. All 24 steps passed on the first
attempt. This cost 284 accepted Newton iterations, 2,541 linear
iterations, 73 H₂ transfers and 4,421 infrared calls. The [energy
audit](quarters/budget.csv) gives an adjusted sum of absolute
imbalances of 1.70 × 10⁻⁷ of escaped H₂ energy.

| Maximum difference from quarters | Temperature | Density | Face speed (cm/s) | H₂ fraction |
|---|---:|---:|---:|---:|
| Original | 0.313% | 0.297% | 64.5 | 9.96 × 10⁻⁶ |
| Growth | 0.364% | 0.318% | 121.9 | 1.11 × 10⁻⁵ |
| Hold | 0.461% | 0.424% | 125.7 | 1.33 × 10⁻⁵ |
| Halves | 0.0640% | 0.0563% | 11.8 | 1.92 × 10⁻⁶ |

Dividing the original-to-half differences by the [half-to-quarter
differences](quarters/vs_quarters.csv) gives 3.89 for relative
temperature, 4.27 for relative density, 4.56 for absolute velocity
and 4.19 for absolute H₂ fraction. These ratios are consistent
with approximately second-order time convergence over this short
interval. The maximum change in angular IR energy falls by only
a factor of 2.61. The turbulent speed and nuclear fractions have
differences near roundoff and do not show this trend.

The half-step path reduces GMRES work by 37% relative to the original
and has the smallest differences from the finest solution in the table.
This result supports testing an adaptive controller against both
work per unit physical time and profile convergence, even when a
looser time tolerance permits a longer step. The quarter-step
trajectory is a numerical reference on the same mesh. Neither
spatial convergence nor the accuracy of the physical model follows
from these comparisons.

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

For the matched experiments use the same environment as the parent
fixed-flight run. The exact reference steps file is part of each
trial contract. Each new invocation needs an unused destination.

```bash
steps="$f/reference/leg/steps.csv"
seed="$r/continuation"
"${j[@]}" scripts/cloud_stream_growth.jl "${inputs[@]}" "$OUT/limits" "$seed/checkpoint-73" "$steps" 79
"${j[@]}" scripts/cloud_stream_halves.jl "${inputs[@]}" "$OUT/halves" "$seed/checkpoint-73" "$steps" 79
for policy in growth hold; do
    python3 -B test/check_stream_retries.py "$f/reference/leg" "$OUT/limits/$policy" "$policy" 79 "$OUT/check-$policy"
    diff -r "$OUT/check-$policy" "$z/$policy/check"
done
"${j[@]}" test/check_stream_growth.jl "$Y" "$pin" "$OUT/schedule.csv" "$seed" "$OUT/control" \
    "$OUT/limits" "$OUT/halves" "$steps" 79 "$OUT/compare"
for file in differences budget; do
    cmp "$OUT/compare/$file.csv" "$z/audit/$file.csv"
done
```

For the additional refinement keep the same step 73 anchor and
use the half-step durations. The new target number 85 labels the
same physical time as original step 79.

```bash
"${j[@]}" scripts/cloud_stream_halves.jl "${inputs[@]}" "$OUT/quarters" "$seed/checkpoint-73" "$OUT/halves/steps.csv" 85
"${j[@]}" test/check_stream_growth.jl "$Y" "$pin" "$OUT/schedule.csv" "$seed" "$OUT/control" \
    "$OUT/limits" "$OUT/halves" "$steps" 79 "$OUT/refined" "$OUT/quarters"
for file in vs_quarters budget; do
    cmp "$OUT/refined/$file.csv" "$z/quarters/$file.csv"
done
cmp "$OUT/compare/differences.csv" "$OUT/refined/differences.csv"
```
