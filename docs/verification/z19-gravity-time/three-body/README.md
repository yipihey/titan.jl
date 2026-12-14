# Three-body heating through step 110

At 4.349428 Myr the centre has reached 619.51 K and
3.957e−15 g/cm³. The [central fraction of hydrogen nuclei in H₂](central.csv)
has increased from 1.216% at step 92 to 3.074%. The
[stellar diagnostic](diagnostics.csv) has yet to identify a protostar.
The [explorer check](../../explorer/transfer/README.md#live-history-and-performance-rows)
verified live data through this point.

The [instantaneous binding power](binding.csv) from neutral three-body
formation reaches 58.34% of the central H₂ line loss and 5.15% of
the volume integral at step 110. These are diagnostics of energy
already accounted for in the gas equation of state. Adding this
power as a separate heat source would count it twice.
The maximum share of positive H₂ cooling in any one shell was
10.67% during steps 93–110. The first two [shell temperatures](core.csv)
remained within 1.28e−7 K. The central velocity constraint remains
inexact with a maximum absolute error of 7.59e−26 cm/s rounded up.

Integrated over these 18 steps, the [H₂ escape energy](lines.csv)
is 4.449e45 erg. The sum of absolute total energy imbalances is
1.038e41 erg. At step 96 the accepted duration reaches 0.326 of
the [central free-fall time](acoustics.csv) and up to 0.141 of
the [local net H₂ production time](integrated.csv) across shells.
These samples cannot establish convergence of the thermal evolution.

## Solver cost

Over [steps 93–110](total.csv), 932.5 timed seconds advance
3,273 years. Five accepted steps with at least one retry consume
535.8 seconds including the eventual successful attempts. The solver
records seven Newton rejections and zero error-estimate rejections.
[Step 107](cost.csv) alone takes 139.2 seconds and 3,090 GMRES
iterations after two rejections. The next three steps together take
92.2 seconds and 1,980 iterations. The timings do not identify
which nonlinear equation causes the extra work.

## Reproduce

Use the [original Run 60 directory](../README.md) as Z, a new
directory OUT and the recorded checkpoints and timings.

```sh
d=docs/verification/z19-gravity-time
f="$d/three-body"
python3 -B scripts/cloud_prefix.py "$Z" 110 "$OUT" --extend
python3 -B scripts/cloud_cost.py "$OUT" 92 104 105 106 107 110 > "$OUT/cost.csv"
python3 -B scripts/cloud_line_budget.py "$OUT" > "$OUT/lines.csv"
python3 -B scripts/red_reversal.py "$Z" 110 --core --z19 --report-origin > "$OUT/core.csv"
python3 -B scripts/cloud_acoustics.py "$Z" 93 110 > "$OUT/acoustics.csv"
python3 -B scripts/cloud_chemistry.py "$Z" 93 110 > "$OUT/central.csv"
for k in integrated binding
do
  python3 -B scripts/cloud_chemistry.py "$Z" 93 110 --zone "$k" > "$OUT/$k.csv"
done
cat "$d"/{startup,continuation,crossing,origin,three-body}/prefix.sha256 | cmp - "$OUT/prefix.sha256"
for k in solver core diagnostics conservation radiation_budget radiation_midpoints h2_stages lines
do
  awk -F, 'NR==1 || $1+0>92' "$OUT/$k.csv" | cmp - "$f/$k.csv"
done
for k in central acoustics integrated binding cost
do
  cmp "$OUT/$k.csv" "$f/$k.csv"
done
python3 -B scripts/cloud_cost.py "$OUT" 92 110 | cmp - "$f/total.csv"
```
