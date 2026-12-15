# When acceleration starts to pay for itself

## Two late steps of Run 63

The original secant policy costs more than Picard on [two earlier
steps](../README.md). Repeating the [paired experiment](comparison.csv)
at 198 and 202 reverses the ordering. Both methods started cold from
the same incoming checkpoint with the archived step duration. Each
secant replay reproduced the entire managed checkpoint. The
[closure checks](closure.csv) and final unmixed solve are unchanged.

| Step | Newton, Picard → secant | GMRES | Transfers | Maximum ΔT (K) | Maximum absolute ΔxH₂ |
|---|---:|---:|---:|---:|---:|
| [198](profiles-198.csv) | 75 → 70 | 2,488 → 2,315 | 12 → 12 | 0.000256 | 6.43 × 10⁻⁹ |
| [202](profiles-202.csv) | 106 → 96 | 3,736 → 3,301 | 19 → 16 | 0.0000765 | 5.05 × 10⁻⁹ |

In the [managed history](h2_stages.csv), 195 needed five gas solves
per stage and 215 needed ten and twelve. Step 215 accumulated 78
Newton iterations over those solves. The [physical limits](limits.csv)
from `5c940226` stayed inactive at 195–215. Of [20 proposals](bounds.csv)
the count-based change would shorten 13 and lengthen seven. All 20
original next steps passed without rejection. These are fixed-state
comparisons. A different controller changes the following states.

## Can we skip predictions that need an extra verification solve?

The [offline trial](../../../../../../scripts/cloud_line_forecast.jl)
starts at 188, reproduces 189 exactly, then targets the clock of 194.
For D equal to the larger of the thermal and relative line defects,
defer prediction if D × (D / D_previous) already forecasts closure.
Keep the same final unmodified transfer, Newton settings, controller,
and both line checks. This is a test of an iteration policy only.

The [matched interval](189/sequence.csv) covers 4.00895 × 10⁹ seconds.
Trial numbering diverges
from the archive at 192. At 190 and 191 the three deferred predictions
all closed on the next solve. GMRES work fell from 2,675 to 2,376.
But at 192 the same next proposal needed three halvings, costing 7,041
iterations, including 5,970 outside the accepted solves.

| [Path](189/summary.csv) | Steps | Newton rejections | GMRES | Transfers | Sum of absolute step imbalances / escaped H₂ |
|---|---:|---:|---:|---:|---:|
| Managed secant | 5 | 0 | 8,204 | 43 | 6.22 × 10⁻⁸ |
| Forecast | 31 | 9 | 44,305 | 196 | 9.01 × 10⁻⁶ |

Of the 44,305 GMRES iterations, 15,361 were outside the accepted
solves. At the [common endpoint](189/fields.csv) the largest change
in temperature is 0.03063 K and in H₂ fraction 3.734 × 10⁻⁵.
The two paths used different step sizes. The comparison does not
establish which changed variable triggered a retry.

The [independent accounting](189/line-work.csv) checks decisions
from the [iteration trace](189/iterations.csv), including those
logged before rejection. Five accepted steps have a final material
defect above 10⁻⁶ despite passing the H₂ tests. The largest is
2.50 × 10⁻⁵ at trial 218. Retain the
[separate gas test](../../held/README.md) as an accuracy diagnostic.
Do not adopt the forecast on these data.

## Second interval

The [independent second start](197/summary.csv) reproduced 197 and
advanced 8.47147 × 10⁹ seconds through 202. Both paths took five
steps with no retries. Nine of the [14 deferrals](197/line-work.csv)
closed on the next solve. The trial used 13,574 GMRES iterations
and 62 transfers against 13,824 and 66 in the archive. The sum of
absolute step imbalances divided by escaped energy increased from
1.01 × 10⁻⁸ to 6.02 × 10⁻⁸. Maximum [endpoint changes](197/fields.csv)
were 5.80 × 10⁻⁵ K and 2.04 × 10⁻⁸ in H₂ fraction. The modest
saving here cannot compensate for the extra work at 190–194.

## Reproduce

Use the [environment and Julia command](../README.md), a fresh OUT
and the unchanged solver `7dafa1ed`. The two pinned histories serve
different experiments. Wall times vary with compilation and load.

```bash
p=docs/verification/z19-ion-secant/newton/secant/forecast
d="$OUT/through202"
late="$OUT/through215"
python3 -B scripts/cloud_prefix.py "$Y" 202 "$d" --extend
cmp "$d/prefix.sha256" "$p/../../held/lw/prefix.sha256"
python3 -B scripts/cloud_prefix.py "$Y" 215 "$late" --extend
cmp "$late/prefix.sha256" "$p/through215.sha256"
python3 -B scripts/cloud_step_limits.py "$Y" "$late" 195 215 > "$late/limits.csv"
cmp "$late/limits.csv" "$p/limits.csv"
python3 -B test/check_step_growth.py "$late" --bounds | cmp - "$p/bounds.csv"
pair="$OUT/pair202"
"${j[@]}" scripts/cloud_line_iteration.jl "$TABLES" "$Y" "$d/prefix.sha256" "$pair" 202 198
for k in 198 202
do
  python3 -B test/check_ion_line.py "$Y" "$d" "$pair" --secant "$k" "$pair/check-$k"
  cmp "$pair/check-$k/profiles.csv" "$p/profiles-$k.csv"
done
cmp "$pair/closure.csv" "$p/closure.csv"
python3 -B test/check_cloud_forecast.py
python3 -B test/check_projection_window.py
python3 -B scripts/cloud_line_work.py --forecast "$p/189" "$Y/config.toml" | cmp - "$p/189/line-work.csv"
f="$OUT/forecast"
"${j[@]}" scripts/cloud_line_forecast.jl "$TABLES" "$Y" "$d/prefix.sha256" "$f" 189 194 197 202
for i in 189 197
do
  h5diff -q "$Y/ck/ck_000000$i.h5" "$f/$i/trial-$i.h5"
  python3 -B scripts/compare_projection_window.py "$Y" "$d" "$f/$i" "$i" "$((i+5))" "$f/check-$i"
  for name in sequence radiation iterations
  do
    cmp "$f/$i/$name.csv" "$p/$i/$name.csv"
  done
  for name in line-work fields matched
  do
    cmp "$f/check-$i/$name.csv" "$p/$i/$name.csv"
  done
done
```
