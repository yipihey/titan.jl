# Would 5c940226 have anticipated the late retries?

**No change to any of the [19 proposals](decisions.csv)
followed by a retry in the screened set.** The comparison evaluates
the growth rule at the original accepted states. It covers 123
clean decisions in Run 63 after steps 616–759. Of these, 80 now
have only the original growth factor as a possible result. For
the other 43 the outcome still depends on a missing Cauchy flag.
None of these 43 preceded a retry. Steps excluded by the screen,
including decisions after rejection, can behave differently.

## Resolving the two uncertain cases

An accepted step with few Newton iterations may still have used a
Cauchy correction. At small error this would reduce the proposed
growth cap to 1.05 in the candidate controller. Independently replay
625 and 626 from their preceding checkpoints, checking the complete
accepted states. Use the [existing trace](../angular.csv) for 740.
Check the exact stage duration, Newton counts and both H₂ convergence
errors against the original records before using the correction count.

| Step | Midpoint and endpoint Newton | Cauchy | Accepted duration (s) | Next proposal in either controller (s) |
|---:|---:|---:|---:|---:|
| 625 | 3 + 4 | 0 | 2075.036 | 2490.043 |
| 740 | 3 + 3 | 0 | 928.652 | 1114.383 |

Both are limited to 1.20 growth after a nonincreasing step.
At 626 the [first trapezoidal stage](angular.csv) converged in
eight Newton iterations with a weighted residual of 2.37 × 10⁻⁸.
Both H₂ errors were below 6 × 10⁻¹². The extrapolated intensity
in shell 28 reached −2.74 × 10⁻⁴ erg cm⁻³ in the code's angular
energy normalization. This forced a halving, before any BDF solve.
On the accepted half step the [largest error](winners.csv) was
0.465 in the same shell's infrared energy. At 741 the same
direction failed, followed by seven additional accuracy retries.
The [guarded endpoint retry](../../recovery/solver/README.md)
cannot prevent a first-stage failure.

## Reproduction

Use the [parent setup](../README.md#reproduction) and a new trace
directory. The original bound check remains independent of replays.

```bash
set -eo pipefail
trace="$OUT/trace625"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S" \
  scripts/cloud_error_trace.jl --angular "$TABLES" "$Y" "$ac/prefix.sha256" "$trace" 625 626
for name in angular errors; do cmp "$trace/$name.csv" "$p/retries/$name.csv"; done
python3 -B test/check_cloud_error.py "$Y" "$ac" "$trace" | cmp - "$p/retries/winners.csv"
python3 -B test/test_cloud_error.py
python3 -B test/check_step_growth.py "$ac" --resolve "$trace/angular.csv" "$et/angular.csv" > "$OUT/resolved.csv"
awk -F, 'NR==1||$8+$9>0' "$OUT/resolved.csv" | cmp - "$p/retries/decisions.csv"
awk -F, 'NR>1 {if ($6==0 && $7==0) same++} END {print NR-1,same}' "$OUT/resolved.csv"
```

The last line should print `123 80`. The decision table refers to
the outgoing proposal. The two retry counters refer to the following
step. The historical column `next_newton_rejections` also counts
angular failures after Newton convergence.
