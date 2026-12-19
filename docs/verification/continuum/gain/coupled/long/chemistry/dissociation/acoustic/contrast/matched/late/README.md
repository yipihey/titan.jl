# Lower diffusion through step 389

The [128-step continuation](../README.md) of the 100-shell α_t = 0.01
experiment on 601792e reached its [step budget](status.toml) at
136885998194732.78 s, about 1,019 years past the matched output.
The density maximum stayed in the first shell. At the
[last checkpoint](latest.toml) it was 4.12546e−14 g cm⁻³ at 838.41 K
with 22.57% of hydrogen nuclei in H₂. The [crossings](crossings.csv)
bracket peak densities of 1, 2, 3 and 4 × 10⁻¹⁴ g cm⁻³ without
interpolation. No protostar was detected. The [time refinement](../time/README.md)
shows material sensitivity even at the earlier matched output.

## Gravity and acceleration

The [128 accepted states](window.csv) give 12,672 interior faces.
For every face, gravity computed from saved enclosed gas mass and
the independent halo evaluation matches the recorded acceleration
after Float32 rounding. Integrating density over the spherical
volumes instead changes 434 rounded values across 78 states. The
largest fractional mass discrepancy (saved minus integrated, divided
by integrated) is −5.928e−7 at shell 2, step 381. The two checks
separate consistency of the acceleration with its inputs from
consistency of the inputs themselves. The strict density-based
comparison still fails on these states.

Through shell 65 (1.32514e16 cm), pressure divided by the absolute
gravity moment falls from 0.8731 at step 262 to 0.7613 at 389.
The net moment in the same units goes from −0.2869 to −0.3480.
These are integrated dynamical terms including the boundary weight
described [here](../README.md#gravity-pressure-and-heat). The
[final](end.csv) outer velocity of this shell is −1.806 km/s.

## Work

Keep the first step after restart separate in the [cost table](work.csv).
Throughput drops from 13.51 million simulated seconds per solver
second at 263–273 to 0.849 million at 361–389. Those last 29 steps
advanced 69.0 years in 2,565 solver seconds and required 27,964
GMRES iterations. Seven steps had Newton retries and accounted for
1,389 seconds including their accepted solves. Steps 263–389 had
31 Newton rejections and zero time error rejections. Process peak
resident memory was 6,178,930,688 bytes including Julia and compilation.

## Reproduce

Use the original continued trial as RUN and this directory as HERE
from the analysis checkout. The history directory retains its original
name. The hash list now covers all 390 checkpoints. On the public
explorer, run27 matched all 390 frames including 19,344,000 profile bytes.

```sh
set -e
mkdir "$OUT"
prefix="$HERE/../../alpha273"
python3 -B scripts/cloud_prefix.py "$RUN" 389 "$prefix"
python3 -B scripts/cloud_cost.py "$prefix" 261 262 273 300 330 360 389 > "$OUT/work.csv"
python3 -B scripts/cloud_density.py "$RUN" --shell 65 --steps 389 > "$OUT/end.csv"
python3 -B scripts/cloud_density.py "$RUN" --shell 65 --window 262 389 > "$OUT/window.csv"
python3 -B scripts/cloud_density.py "$RUN" --shell 65 --density 1e-14 2e-14 3e-14 4e-14 > "$OUT/crossings.csv"
for f in work end window crossings
do
  cmp "$OUT/$f.csv" "$HERE/$f.csv"
done
```
