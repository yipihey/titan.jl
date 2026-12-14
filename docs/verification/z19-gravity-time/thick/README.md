# First optically thick H₂ line in Run 60

The 9.665 μm transition from (v, J) = (0, 5) to (0, 3), line 23,
first reaches optical depth one on the solver grid between steps 215
and 216. The interval is 4.28 years. Both [central diameters](chords.csv)
and [annular rays](peaks.csv) bracket the event at the same saved states.

| Step | Central ρ (g cm⁻³) | T (K) | H nuclei in H₂ | Largest τ on solver grid |
|---:|---:|---:|---:|---:|
|215|2.14562e−14|748.32|0.14882|0.999594|
|216|2.16427e−14|749.09|0.14998|1.012659|
|220|2.19521e−14|750.36|0.15189|1.034424|

At the last [central state](central.csv), the [neutral three-body
binding power](binding.csv) is 87.50% of the H₂ gas loss at the
centre and 28.37% across the grid. Steps 194–220 advanced [57.25 years
in 1,396 s](cost.csv). The absolute energy imbalance summed over the
interval is 0.0647 parts per million of escaping H₂ energy.

## Which rays were checked

The [two bounds](../line-depth/README.md) keep every single transition
below one for every frequency and impact parameter through step 210.
They apply also to the solver's annular mean paths because integration
with positive weights preserves the upper bounds. From 211 through
220 only line 23 has a bound above unity. The independent reconstruction
covers 51,051 transition records through 220. Maximum discrepancy scaled
by the peak absolute value in each spectrum is below 1.75e−15.

From 210 through 220 the [discrete search](../../../../scripts/line_ray_peak.jl)
uses the native mean paths, projected velocities, two legs, frequency grid
and profile cutoff. For each pair of line and ray, twice the sum of
path length times the absolute peak absorption coefficient bounds
every bin. Examine candidates in descending order. Stop when all
remaining bounds fall below both unity and the largest absolute
depth found. A [small exhaustive test](../../../../test/check_line_ray_peak.jl)
covers inversions, Doppler shifts and different annulus counts.

With 1, 2 and 4 annuli per shell and respectively 2, 4 and 8 samples
per minimum thermal width, the maximum always lies on the innermost
ray at zero velocity offset. All 33 maxima agree with the independently
computed central diameters within 4.6e−13. This is a property of these
profiles and their small central cell. The diameter and the first
annular mean are distinct measurements. The discrete search does not
exclude an earlier crossing between bins, between sampled radii in
impact parameter, or between saved times. It excludes continuum opacity
and other transitions from each line depth.

## Line cooling at fixed gas state

At each of the three tabulated endpoints the [transfer replays](refinement.csv)
recompute populations and gas losses with the same continuum. The
native grid reproduces the archived populations exactly and the escaping
power equals the endpoint diagnostic. The [shell profiles](profile.csv)
include the returned continuum contribution once, subtracted from the
net molecular loss. In all 15 calculations the sum of absolute discrepancies
between shell loss and luminosity increment divided by the sum of
absolute shell losses stays below 3.01e−13.

Doubling frequency sampling alone changes the loss profiles by less
than 4.4e−16 in that same norm relative to the original loss. At step
220, doubling angular sampling alone changes them by 1.284e−4. With
both sampling rates quadrupled the change is 1.6723e−4, and the
escaping luminosity decreases by 0.01672%. Relative to the finest
profile the intermediate grid (2, 4) differs by 3.89e−5. These
figures quantify sensitivity at fixed gas state. A coupled evolution
on a different grid may accumulate additional differences.

## Reproduce

Use the [Run 60 environment](../README.md) and one thread for Julia
and each numerical library. G is the pinned solver project. Use a new
OUT and an existing directory for its parent.

```bash
set -eo pipefail
d=docs/verification/z19-gravity-time
p="$d/thick"
dir="$OUT/through220"
mkdir "$OUT"
python3 -B scripts/cloud_prefix.py "$Z" 220 "$dir" --extend
cat "$d"/{startup,continuation,crossing,origin,three-body,retries,formation,line-depth,fallback,recovery,thick}/prefix.sha256 | cmp - "$dir/prefix.sha256"
python3 -B scripts/cloud_line_budget.py "$dir" > "$dir/lines.csv"
for k in solver diagnostics h2_stages conservation radiation_budget radiation_midpoints lines
do
  awk -F, 'NR==1 || $1+0>193' "$dir/$k.csv" | cmp - "$p/$k.csv"
done
python3 -B scripts/cloud_cost.py "$dir" 193 220 | cmp - "$p/cost.csv"
python3 -B scripts/cloud_chemistry.py "$Z" 194 220 | cmp - "$p/central.csv"
python3 -B scripts/cloud_chemistry.py "$Z" 194 220 --zone binding | cmp - "$p/binding.csv"
python3 -B scripts/cloud_molecular_core.py "$Z" 194 220 | cmp - "$p/molecular.csv"
python3 -B scripts/cloud_acoustics.py "$Z" 194 220 | cmp - "$p/acoustics.csv"
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$G")
"${j[@]}" scripts/line_depths.jl "$TABLES" "$OUT/depth" "$Z" 0 220
python3 -B scripts/check_line_depths.py "$TABLES" "$Z" "$dir" "$OUT/depth" --chords > "$dir/chords.csv"
head -169 "$dir/chords.csv" | cmp - "$d/line-depth/chords.csv"
awk -F, 'NR==1 || $1+0>167' "$dir/chords.csv" | cmp - "$p/chords.csv"
"${j[@]}" test/check_line_ray_peak.jl
"${j[@]}" scripts/line_ray_peak.jl "$TABLES" "$OUT/rays" "$Z" 210 220 1 2 4
cmp "$OUT/rays/peaks.csv" "$p/peaks.csv"
"${j[@]}" scripts/line_refinement.jl "$TABLES" "$Z" "$dir/prefix.sha256" "$OUT/refinement" 215 216 220
cmp "$OUT/refinement/refinement.csv" "$p/refinement.csv"
cmp "$OUT/refinement/profile.csv" "$p/profile.csv"
```
