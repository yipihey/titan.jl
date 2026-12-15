# Do the same timestep limits help later in Run 60?

This record ends at checkpoint 664, the four-hour wall limit on the
last continuation. The solver recorded a candidate surface mass of
0.1143 solar masses. [Central helium](centre.csv) stayed frozen
all the way from the [earlier audit](../../hot/helium/README.md)
through this checkpoint at 94,968 K. Treat this as a solver diagnostic.
No state at the end of this run is used to initiate a corrected cloud.

## Screen of 5c940226

At all 307 accepted steps from 358 to 664 the proposed [temperature
and density tests](limits.csv) set no cap. This also holds when
there is substantial convection elsewhere on the grid. The density
test applies to a specific temperature and column range.

There are two stages per accepted step. Each used at least two gas
solves, each of which takes at least one Newton iteration. With at
most 17 total accepted Newton iterations the larger stage can have
at most 15. The rule for at least 16 in a stage cannot explain
these later oscillations.

The [growth analysis](bounds.csv) also checks the *other* iteration
thresholds in the proposed controller. It enumerates all positive
stage counts compatible with the recorded total and gas solves,
with and without a Cauchy correction. Each combination must recover
the observed outgoing factor under the existing controller. This
bounds the change in the next controller factor on the same state.
Both change columns are additive differences in Δt_next / Δt.
An earlier check requires these bounds to contain the four measured
proposals at 139, 150, 265 and 266.

The [selection](selection.csv) includes only steps with a following
observation, positive error history, no rejection, no extra transfer
and an active controller. These restrictions keep failed attempts
out of the stage totals and exclude a binding physical limit.

| Predicted growth change | Proposals | Newton retries on following step | Error retries on following step |
|---|---:|---:|---:|
| Definitely smaller | 3 | 0 | 0 |
| Possibly smaller | 137 | 0 | 15 |
| Unchanged | 132 | 0 | 9 |

The three definite reductions follow steps 412, 588 and 614.
No selected proposal would increase. The bounds do not give
probabilities or predict the evolution after a changed proposal.
The step before the only Newton retry had already retried and
therefore falls outside this selection.

## Work and oscillations

The [interval totals](windows.csv) include all linear iterations
and line transfers, including discarded work. Newton counts include
the accepted attempt only. Reversals count direction changes across
nonzero increments, starting with the duration at the left endpoint.

| Interval | Accepted | Error retries | Newton retries | Reversals | Largest drop | Accepted Newton | GMRES |
|---|---:|---:|---:|---:|---:|---:|---:|
| 357–516 | 159 | 18 | 0 | 73 | 59.8% | 2,084 | 12,026 |
| 516–664 | 148 | 17 | 1 | 79 | 64.0% | 1,933 | 18,093 |

In the second window the absolute step energy imbalances summed
to 0.216 parts per million of escaped H₂ energy. The sum of absolute
continuum equation residuals reached 51.4 times that energy. The
first is a global balance. The latter adds magnitudes before
cancellation and uses a different energy scale from the radiation
equations. Neither measures the relative accuracy of each group.

## Which estimator rejected the step?

Four [cold replays](errors.csv) cover the error rejection before
the only later Newton retry, the next error rejection, and the last
two error rejections. They recover the complete accepted checkpoints.
Each rejected attempt and its shorter replacement have the same
[largest scaled error](winners.csv), in the H₂ abundance equation.
Shell numbers start at one.

| Step | Shell | Rejected Δt (s) | H₂ error | Largest nonchemical error | Accepted Δt (s) | H₂ error |
|---|---:|---:|---:|---:|---:|---:|
| 609 | 26 | 613,998 | 2.108 | 0.446 | 338,311 | 0.326 |
| 618 | 26 | 284,219 | 2.762 | 0.525 | 136,816 | 0.543 |
| 643 | 27 | 535,423 | 5.202 | 0.884 | 187,795 | 0.368 |
| 664 | 28 | 1,106,043 | 1.877 | 0.467 | 645,897 | 0.458 |

The acceptance limit is 1.2. The largest nonchemical error shown
is for the rejected attempt. Re-evaluating only the winning term
with half and double the logarithmic abundance offset leaves the
decision for that term unchanged at all eight samples. No rerun
changed that offset. Unlike [the earlier shock sample](../../hot/retries/README.md),
these shells do not exactly coincide with the two selected surface
and shock faces. They show declining molecular fraction at a fixed
radius. Separating dissociation and transport requires their flux
and source budgets. This test does not diagnose the Newton failure
at 610 or establish the cause of all other retries.

## Reproduction

Use the [controller setup](../README.md) including the earlier
`through357/limits.csv`. The final 307 lines of the digest record
identify the additional checkpoints. Each prefix also verifies
the ledger steps, clocks and frame boundaries.

```bash
late="$OUT/through664"
o="$OUT/bounds-664"
python3 -B scripts/cloud_prefix.py "$Z" 664 "$late" --extend
tail -307 "$late/prefix.sha256" | cmp - "$p/late/prefix.sha256"
python3 -B scripts/cloud_step_limits.py "$Z" "$late" 358 664 > "$late/limits.csv"
cmp "$late/limits.csv" "$p/late/limits.csv"
python3 -B test/check_hot_controller.py "$Z" "$OUT/through357" "$late" "$o"
for key in bounds windows centre selection
do
  cmp "$o/$key.csv" "$p/late/$key.csv"
done
t="$OUT/estimates-664"
"${j[@]}" scripts/cloud_error_trace.jl "$TABLES" "$Z" "$late/prefix.sha256" "$t" 609 618 643 664
python3 -B test/check_cloud_error.py "$Z" "$late" "$t" > "$t/winners.csv"
for key in errors winners
do
  cmp "$t/$key.csv" "$p/late/$key.csv"
done
```
