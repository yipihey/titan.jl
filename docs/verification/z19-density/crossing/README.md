# Does the z = 19 trajectory reach the red cloud?

Run 57 first brackets the red central density at 3.726 to 3.807 Myr
after the blue profile. It reaches a **much colder** state than the
red initialization. The numerical changes since Run 56 leave that
discrepancy intact. The nominal age of the red output is +9 Myr.
The blue solution has no imposed transition at the red density.

## Compare like quantities

The target is the [initial shell density](../../continuum/angular/continued/core.csv)
of 1.8516069328435103e−18 g/cm³. Both the central and peak densities
[bracket it](peak.csv) in steps 68–69. The central temperatures are
100.87 and 101.29 K. The reconstructed red plateau starts at 254.14 K.
The two endpoints are separated by 81,600 yr. They do not specify
an exact crossing time or temperature.

The [direct comparison](vertices.csv) uses the innermost measured
mass of each red curve, with linear interpolation in the plotted
coordinates and no extrapolation. This avoids comparing a single
shell to an unresolved central extrapolation of a plotted quantity.

| Quantity | Enclosed gas mass (M☉) | Red input | Step 68 | Step 69 |
|---|---:|---:|---:|---:|
| Gas temperature (K) | 0.01016 | 252.92 | 102.84 | 103.67 |
| H₂ mass fraction | 0.01016 | 0.001401 | 0.001103 | 0.001111 |
| Radial velocity (m/s) | 0.01000 | −14.66 | −8.70 | −8.06 |

H₂ mass fraction here uses 0.75 times the hydrogen fraction in H₂.
Velocity uses the mean of adjacent faces, positive outward. Over
[all 47 velocity vertices](abn.csv) at step 69 the median absolute
difference is 0.135 km/s. This includes the outer gas. A small central
velocity difference cannot establish agreement for the envelope.

At step 69 the [smallest measured Jeans length](resolved.csv)
is 20.49 radial cell widths in shell 77. Inside its outer face the
pressure moment is 1.0016 times the magnitude of gravity. The step
spans 1.67 gas free-fall times at the target density. At step 72
the [duration](acoustics.csv) reaches 3.01 such times at that step's
final central density. Neither the moment ratio nor the Jeans
resolution is a time convergence test. The previous [step refinements](../../z19-wide/README.md)
measure local errors in Run 56. They cannot validate the integrated
collapse age in Run 57.

## Diagnostics through 4.028 Myr

The [three-body channel](central.csv) overtakes H⁻ in central
net molecular production between steps 70 and 71. At step 72 its
share is 74.55% centrally and [0.212% integrated over volume](integrated.csv).
The local fraction of hydrogen in H₂ is still 0.001552.

The [energy history](lines.csv) for steps 35–72 has 2.3144e43 erg
of absolute step imbalances compared with [2.3133e43 erg](../../z19-wide/crossing/lines.csv)
in Run 56 over those steps. Absolute radiation row errors decreased
from 3.0675e40 to 7.2327e38 erg. The earlier decrease of total
energy error no longer holds here. The controller selected slightly
different clocks after step 35. Treat this as a comparison of two
trajectories. The [38 solves](cost.csv) took 183.35 s with no retries.

The [origin audit](core.csv) initially failed. Radius is exactly
zero in every checkpoint. Velocity there is −4.30e−92 cm/s at step
71 and +4.15e−38 cm/s at step 72. The first positive-radius face has
speed above 1e−4 cm/s in both states. The error breaks the wall
constraint even though it is much too small to explain the transient.
The largest absolute difference between temperatures in the first
two shells on steps 35–72 is 2.72e−10 K or less. The original
checkpoints are unchanged. The reporting option below retains
both velocities. This solver branch predates integration of the
separate [velocity constraint fix](../boundary/README.md).

## Repeat

Use the original Run 57 directory with the [previous intervals](../README.md)
and an empty OUT. The peak table includes the run directory name.
The live simulation can advance beyond this prefix.

```sh
set -eu
d=docs/verification/z19-density
c="$d/crossing"
python3 -B scripts/cloud_prefix.py "$RUN" 72 "$OUT" --extend
cat "$d/startup/prefix.sha256" "$d/continuation/prefix.sha256" "$c/prefix.sha256" | cmp - "$OUT/prefix.sha256"
python3 -B scripts/red_reversal.py "$RUN" 72 --core --z19 --report-origin > "$OUT/core.csv"
python3 -B scripts/cloud_line_budget.py "$OUT" > "$OUT/lines.csv"
for f in solver diagnostics conservation radiation_budget h2_stages lines core
do
  awk -F, 'NR==1 || $1+0>=35' "$OUT/$f.csv" | cmp - "$c/$f.csv"
done
python3 -B scripts/cloud_cost.py "$OUT" 34 36 68 69 72 | cmp - "$c/cost.csv"
python3 -B scripts/cloud_acoustics.py "$RUN" 35 72 | cmp - "$c/acoustics.csv"
python3 -B scripts/cloud_chemistry.py "$RUN" 35 72 | cmp - "$c/central.csv"
python3 -B scripts/cloud_chemistry.py "$RUN" 35 72 --zone integrated | cmp - "$c/integrated.csv"
python3 -B scripts/cloud_resolution.py "$RUN" 35 36 68 69 72 | cmp - "$c/resolved.csv"
python3 -B scripts/cloud_density.py "$RUN" --shell 77 --density 1.8516069328435103e-18 | cmp - "$c/peak.csv"
python3 -B scripts/abn02_compare.py "$RUN" 69 red --summary | cmp - "$c/abn.csv"
python3 -B scripts/abn02_compare.py "$RUN" 68 red > "$OUT/vertices.csv"
python3 -B scripts/abn02_compare.py "$RUN" 69 red | tail -n +2 >> "$OUT/vertices.csv"
cmp "$OUT/vertices.csv" "$c/vertices.csv"
```
