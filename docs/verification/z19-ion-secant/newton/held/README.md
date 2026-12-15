# Checking gas energy before the next H₂ transfer

The [quarter-step experiment](../README.md) sometimes repeated an
expensive transfer on a nearly stationary state. The endpoint of
trial step 99 exhausted its 25 solves while shell 23 remained above
the gas tolerance. Here the projected radiation search is the same
in all runs. The archived Run 63 solver and its checkpoints are unchanged.

## What is being tested

At each proposed successful Newton exit, evaluate the material energy
residual again on that iterate using the **held** H₂ field. Subtract
the continuum rows where the temperature equation combines them
with gas energy. Test the maximum over shells of
`abs(Δt_stage R_gas) / (dm_stage cs_stage²)`. We use 10⁻⁶ because
the existing line criterion already measures a change of energy on
this scale. The same limit on gas is a hypothesis. It does not set
a bound on temperature or accumulated energy error.

If a corrected iterate fails, continue Newton with the held field.
If a stalled iterate fails, reject that solve. The iteration budget,
other convergence tests, subsequent full transfer and independent
post-transfer gas check remain in place. The merit variant also
tightens the line search weighting for separate gas rows so that
the ordinary residual tolerance implies the acoustic test at the
frozen scale. It keeps a stricter original weight and leaves combined
rows and GMRES weights alone. Both probes use process-local hooks.

## Eight common times

Each replay starts at checkpoint 95, reproduces 96, then aims for
quarters of two [coarse projected intervals](../projected/parts-1/sequence.csv).
Work excludes the warmup and includes retries. Each trajectory
covers 23,479,749,283 s. The last column sums absolute step imbalances
and divides by total escaped H₂ energy.

| Gas check | Accepted steps | Newton retries | GMRES | Transfers | Imbalance / escape |
|---|---:|---:|---:|---:|---:|
| [After transfer](../projected/parts-4/summary.csv) | 14 | 1 | 16,969 | 102 | 1.22 × 10⁻⁶ |
| [Also at Newton exit](exit/summary.csv) | 8 | 0 | 9,120 | 40 | 7.00 × 10⁻¹¹ |
| [Exit and merit](merit/summary.csv) | 8 | 0 | 10,927 | 40 | 2.20 × 10⁻¹⁰ |
| [Exit after step 98](switch/summary.csv) | 8 | 0 | 8,371 | 41 | 2.05 × 10⁻¹⁰ |

The [exit test](exit/inner.csv) refused eight proposed exits in
32 successful gas solves. The [largest final gas defect](exit/checked.csv)
was 4.17 × 10⁻¹². The [merit variant](merit/inner.csv) refused
one exit but used 19.8% more linear iterations. Prefer the simpler
exit check for further testing. These savings compare two experimental
ways to impose a gas test on the same schedule. The original managed
run used four steps and 5,981 GMRES iterations over the whole interval
without those observation times or that extra test.

Across the eight [matched profiles](outer-exit/profiles.csv), switching
from the post-transfer test alone to the additional exit check changes
temperature by at most 0.00165 K and H₂ fraction by at most 8.06 × 10⁻⁷.
The two inner checks agree to [3.24 × 10⁻⁹ K](exit-merit/profiles.csv)
and 1.23 × 10⁻¹⁴ in H₂ fraction. Yet at the second observation the
[Lyman–Werner peak](outer-exit/lw.csv) is 2.59 × 10⁻²³ erg cm⁻³
with the outer check and 1.30 × 10⁻²² in shell 9 with the exit
check. The [merit variant](exit-merit/lw.csv) gives 2.77 × 10⁻²³.
This discrepancy persists between paths with identical step sizes.
Small global energy residuals and close temperatures cannot certify
the band profile. Resolve its sensitivity before adopting these
changes in a production calculation.

## Delayed activation

To control for divergence before the failed step, the [third replay](switch/sequence.csv)
retains the outer test alone through trial step 98. Checkpoints
96–98 match that trajectory with `h5diff`. Both paths first try
3,261,076,289 s. The [first refusal](switch/held.csv) at step 99 is
in the midpoint's second solve. Shell 6 gives 1.9381286 × 10⁻⁶,
identical to the [older post-transfer diagnostic](../projected/parts-4/material.csv).
Continuing this Newton solve from iteration 1 through 9 takes the
maximum down to 8.36 × 10⁻¹⁴ without updating the field. At the
endpoint the second gas solve passes at 2.76 × 10⁻¹².

The new path uses 918 GMRES iterations and five transfers to reach
the next observation in one step. The older path required 4,126 and
40 across a discarded attempt and two half-steps. This isolates the
switch from differences in the incoming state. The midpoint solution
also changes, so this does not isolate the effect of changing only
the stalled endpoint in shell 23. See the [profiles](outer-switch/profiles.csv)
and [band comparison](outer-switch/lw.csv) at each common time. At the end of this step the maximum temperature
difference is 0.000533 K. The peak band energy changes from
2.90 × 10⁻²³ to 3.52 × 10⁻²² erg cm⁻³. The latter corresponds to a
maximum instantaneous unshielded forward H₂ dissociation rate of
2.01 × 10⁻¹⁸ s⁻¹ in Titan. This does not bound the reverse rate or
its integrated effect. The [radiation audit](lw/README.md) separates
the group energy and flux equations, tests the angular source and
compares the channel with the other H₂ rates in the managed archive.

## Reproduction

Start with the [parent commands](../README.md) through `projected-series`
and its audit. Use solver `7dafa1ed` in a fresh process each time.
Only the output folders and the probe settings change. The tables
here include the raw decisions and independent audit. Elapsed times
depend on compilation and load.

```bash
python3 -B test/check_projection_window.py
for arm in exit merit switch
do
  mode=$arm
  after=()
  check=()
  if [ "$arm" = switch ]; then
    mode=exit
    after=(--gas-after=98)
    check=(--held-after 98 "$series/bins-4")
  fi
  "${j[@]}" scripts/cloud_projection_trial.jl "--gas-$mode" "${after[@]}" --parts=4 \
    "$TABLES" "$Y" "$d/prefix.sha256" "$OUT/$arm" --decrease-series 96 100 "$proj/sequence.csv"
  python3 -B scripts/compare_projection_window.py "$Y" "$d" "$OUT/$arm/bins-4" \
    96 100 "$OUT/$arm/check" --refine "$proj" 4 --held "$mode" "${check[@]}"
  cmp "$OUT/$arm/check/inner.csv" "$p/held/$arm/inner.csv"
done
for arm in exit switch
do
  python3 -B scripts/compare_gas_windows.py "$series/bins-4" "$OUT/$arm/bins-4" "$OUT/outer-$arm"
done
python3 -B scripts/compare_gas_windows.py "$OUT/exit/bins-4" "$OUT/merit/bins-4" "$OUT/exit-merit"
for pair in outer-exit outer-switch exit-merit
do
  cmp "$OUT/$pair/profiles.csv" "$p/held/$pair/profiles.csv"
  cmp "$OUT/$pair/lw.csv" "$p/held/$pair/lw.csv"
done
```
