# Local gas acceptance over a matched time interval

The [scratch calculation](sequence.csv) reproduced the reference at
173 and ran to the same compensated clock as reference step 193.
This took 21 accepted TR-BDF2 steps to trial step 194. The comparison
excludes warm-up and includes rejected work over 2,194,754,887.44 s.
All paths used the same physical inputs. No trial fed the live run.

| Quantity | Reference | [Projection](../../README.md) | [Projection plus gas check](summary.csv) |
|---|---:|---:|---:|
| Accepted steps | 20 | 10 | 21 |
| Backward Euler steps | 4 | 0 | 0 |
| GMRES iterations | 28,633 | 11,447 | 32,160 |
| H₂ transfers | 112 | 58 | 229 |
| Newton retries | 8 | 2 | 6 |
| Step time on host (s) | 1,194 | 544 | 1,503 |
| Absolute energy imbalance per million parts of H₂ escape | 11.07 | 11.67 | 0.123 |

Of [157 projected searches](attempts.csv) 11 passed. The extra
[gas checks](checked.csv) required 96 repeats concentrated in
steps 177, 183 and 186. The maximum defect over accepted stages
was 1.11e−13 despite a limit of 1e−6. The [first two
failures](../README.md) illustrate why so much of the run time
goes into retries. Repeating after a stall has limited value.

The signed energy imbalance was −3.6604e37 erg. Escaping minus
held line energy was −3.6896e37 erg. This close agreement points
to the remaining line coupling error. The difference is 2.92e35
erg, so the whole budget is not explained by that term alone.
The signed sum of the gas residuals including stage weights is
+4.44e35 erg. [Endpoint profiles](fields.csv) differ by at most
0.00905 K in temperature and 1.445e−4 in fractional density.
The largest [outgoing ray difference](directions.csv) is 4.862e−5
of the bath. This measures sensitivity to solver and time grid.
A smaller budget error does not demonstrate trajectory convergence.

## Reproduce

Use the [parent experiment](../README.md), including the full run
through the time cap. The search file is recorded by digest alongside
the verified decisions. The [costs](cost.csv) are single measurements
on a shared host. Expect timings and allocation counts to vary.

```bash
w="$p/repeats/window"
python3 -B scripts/compare_projection_window.py "$Z" "$OUT/through193" "$q" 173 193 "$OUT/gas-report"
shasum -a 256 "$q/search.csv" | awk '{print $1}' | cmp - <(awk '{print $1}' "$w/search.sha256")
for f in sequence material radiation
do
  cmp "$q/$f.csv" "$w/$f.csv"
done
for f in attempts checked samples fields angular directions
do
  cmp "$OUT/gas-report/$f.csv" "$w/$f.csv"
done
```
