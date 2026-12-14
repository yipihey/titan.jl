# Steps 111–140 of Run 60

The [solver](solver.csv) advances 670.96 years in
[1,701.1 timed seconds](total.csv). Seven accepted steps require
nine Newton retries. They consume 766.4 seconds including successful
attempts. Step 140 alone takes 142.2 seconds with two retries,
3,311 GMRES iterations and 14 H₂ transfers. The [radiation midpoint
fraction](radiation_midpoints.csv) stays below 8.68e−11 at every
recorded check. Its limit is 0.005, and no such check requests a retry.
The error estimator records no rejections in this interval.
These counts locate expensive steps. They do not distinguish a failed
Newton stage from a failure of the outer molecular iteration.
The [instrumented replays](stages/README.md) identify the failed
endpoint solves at steps 140 and 151 and measure their discarded work.

At step 140 the [central temperature](central.csv) is 652.23 K,
the density is 6.364e−15 g/cm³ and 4.746% of the central hydrogen
nuclei are in H₂. The instantaneous neutral [binding energy release](binding.csv)
is 69.08% of the central H₂ line cooling and 8.69% of the volume
integral. During these 30 steps the maximum fraction of positive H₂
cooling from one shell is 10.25% rounded up. The first two
[temperatures](core.csv) agree within 5.38e−8 K. The largest absolute
origin velocity reaches 6.72e−25 cm/s. This small violation of the
boundary constraint persists. The radius there is exactly zero.

Using the [stage weights](lines.csv), H₂ escape totals 1.416e45 erg
and the sum of absolute energy imbalances is 1.194e40 erg.
The shortest Jeans length in units of local cell width among the
[six sampled profiles](resolved.csv) is 16.89. At step 139 the accepted
timestep is 0.0680 times the [central free-fall time](acoustics.csv)
and up to 0.0487 times the [net H₂ production time](integrated.csv)
over shells. Those maxima give no bound on earlier accumulated errors.

## Reproduce

Use the [original Run 60 directory](../README.md) as Z and a fresh
directory OUT for the audit. The previous checkpoint hashes are required.

```bash
set -eo pipefail
python3 -B scripts/cloud_prefix.py "$Z" 140 "$OUT" --extend
python3 -B scripts/cloud_cost.py "$OUT" 110 125 130 139 140 > "$OUT/cost.csv"
python3 -B scripts/cloud_line_budget.py "$OUT" > "$OUT/lines.csv"
python3 -B scripts/red_reversal.py "$Z" 140 --core --z19 --report-origin > "$OUT/core.csv"
python3 -B scripts/cloud_acoustics.py "$Z" 111 140 > "$OUT/acoustics.csv"
python3 -B scripts/cloud_chemistry.py "$Z" 111 140 > "$OUT/central.csv"
for k in integrated binding
do
  python3 -B scripts/cloud_chemistry.py "$Z" 111 140 --zone "$k" > "$OUT/$k.csv"
done
python3 -B scripts/cloud_cost.py "$OUT" 110 140 > "$OUT/total.csv"
python3 -B scripts/cloud_resolution.py "$Z" 111 118 125 128 135 140 > "$OUT/resolved.csv"
d=docs/verification/z19-gravity-time
f="$d/retries"
cat "$d"/{startup,continuation,crossing,origin,three-body,retries}/prefix.sha256 | cmp - "$OUT/prefix.sha256"
for k in solver core diagnostics conservation radiation_budget radiation_midpoints h2_stages lines
do
  awk -F, 'NR==1 || $1+0>110' "$OUT/$k.csv" | cmp - "$f/$k.csv"
done
for k in central acoustics integrated binding cost total resolved
do
  cmp "$OUT/$k.csv" "$f/$k.csv"
done
```
