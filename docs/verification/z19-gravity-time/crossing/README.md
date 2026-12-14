# Red-density crossing in Run 60

Steps 68 and 69 bracket the [red cloud's initial central density](../../z19-density/crossing/README.md)
of 1.8516069328435103e−18 g/cm³. The [peak and central densities](peak.csv)
cross this target between 3.7285 and 3.8105 Myr from the z = 19 output.
The red figure corresponds to a nominal offset of 9 Myr. This is a
comparison at similar central density across different epochs, without
interpolating a crossing time or adjusting the cloud.

| Innermost measured point | ABN02 red | Step 68 | Step 69 |
|---|---:|---:|---:|
| T at 0.01016 M☉ (K) | 252.92 | 103.31 | 104.33 |
| H₂ mass fraction at 0.01016 M☉ | 0.001401 | 0.001103 | 0.001112 |
| Radial velocity at 0.01000 M☉ (m/s) | −14.66 | −8.68 | −8.03 |

The [individual vertices](vertices.csv) retain the plotted coordinates,
including log temperature and log mass. The velocity uses the two
adjacent faces with positive outward sign. The [median absolute
difference](abn.csv) over the 47 velocity measurements is 0.134 km/s
at step 69. The central temperature ranges from 101.33 to 101.92 K.
These results reproduce the large temperature discrepancy in Run 57.

## Resolution, chemistry and constraints

The shortest [Jeans length in cell widths](resolved.csv) at step
69 is 20.48 in shell 77. The step spans 1.68 free-fall times at the
target density. At its final central density the ratio is 1.82,
rising to 3.13 by step 72. The [acoustic and force data](acoustics.csv)
sample each accepted state. Spatial sampling alone cannot certify that
the time evolution is resolved.
The [step 69 refinement](step69/README.md) compares one, two, four
and eight advances through exactly the same interval.
The [continuous replay from step 49](window/README.md) reaches every
original clock, midpoint and quarter point on its finest path.
At the final time the central density changes by −7.73% and the
innermost measured temperature by +4.15 K. Adding quarter points
to the midpoint replay changes that temperature by +0.082 K.

At step 72 the neutral three-body channel supplies 75.43% of
[central net H₂ formation](central.csv) and 0.231% of the
[volume-integrated net rate](integrated.csv). The central fraction
of hydrogen nuclei in H₂ is 0.001557. These are net formation
diagnostics, distinct from the luminosity in H₂ lines.

All radii at the origin remain exactly zero. The
[central velocity](core.csv) is +1.19214e−38 cm/s at step 72
while the next face is −1.54250e−4 cm/s. This violates the prescribed
velocity despite its tiny magnitude. The [Run 57 boundary test](../../z19-density/boundary/README.md)
is a separate solver trial. Run 60 retains its original state.
The first two temperatures differ by at most 2.31e−9 K through step 72.

## Budgets

Steps 34–72 used [194.6 s of timed solves](cost.csv) without a retry.
For comparison to the [previous archive](../../z19-density/crossing/README.md),
sum the [energy rows](lines.csv) over **35–72** in both runs. Their
adaptive clocks differ, ending at 4.02761 and 4.03316 Myr. These
measurements cannot isolate the effect of one solver change.

| Energy (erg) | Run 57 | Run 60 |
|---|---:|---:|
| Integrated H₂ escape | 2.913e47 | 2.921e47 |
| Sum of absolute step imbalances | 2.314e43 | 8.183e39 |
| Sum of absolute continuum residuals | 7.233e38 | 6.366e38 |

## Reproduce

Use the [Run 60 inputs](../README.md) and a new OUT directory.
The prefix check uses the original Run 60 data. A fresh calculation
has different file digests and timings.

```sh
d=docs/verification/z19-gravity-time
c="$d/crossing"
python3 -B scripts/cloud_prefix.py "$Z" 72 "$OUT" --extend
cat "$d/startup/prefix.sha256" "$d/continuation/prefix.sha256" "$c/prefix.sha256" | cmp - "$OUT/prefix.sha256"
python3 -B scripts/red_reversal.py "$Z" 72 --core --z19 --report-origin > "$OUT/core.csv"
python3 -B scripts/cloud_line_budget.py "$OUT" > "$OUT/lines.csv"
for f in solver diagnostics conservation radiation_budget radiation_midpoints h2_stages lines core
do
  awk -F, 'NR==1 || $1+0>=34' "$OUT/$f.csv" | cmp - "$c/$f.csv"
done
python3 -B scripts/cloud_cost.py "$OUT" 33 36 68 69 72 | cmp - "$c/cost.csv"
python3 -B scripts/cloud_acoustics.py "$Z" 34 72 | cmp - "$c/acoustics.csv"
python3 -B scripts/cloud_chemistry.py "$Z" 34 72 | cmp - "$c/central.csv"
python3 -B scripts/cloud_chemistry.py "$Z" 34 72 --zone integrated | cmp - "$c/integrated.csv"
python3 -B scripts/cloud_resolution.py "$Z" 34 36 68 69 72 | cmp - "$c/resolved.csv"
python3 -B scripts/cloud_density.py "$Z" --shell 77 --density 1.8516069328435103e-18 | cmp - "$c/peak.csv"
python3 -B scripts/abn02_compare.py "$Z" 69 red --summary | cmp - "$c/abn.csv"
python3 -B scripts/abn02_compare.py "$Z" 68 red > "$OUT/vertices.csv"
python3 -B scripts/abn02_compare.py "$Z" 69 red | tail -n +2 >> "$OUT/vertices.csv"
cmp "$OUT/vertices.csv" "$c/vertices.csv"
```
