# Run 60 crosses the candidate protostar threshold

The [matched-time tests](controller/README.md) measure the costs and
errors of two growth limits from `5c940226`. The [step refinements
and Newton traces](refinement/README.md) identify a severe loss of
precision in the hot molecular budget. The [later radiation
audit](hot/README.md) extends the analysis through step 421. The
[shock error and refinement checks](hot/retries/README.md) cover
the subsequent interval through 516, with a detailed replay at 458.

The first positive [diagnostic](diagnostics.csv) is step 332, at
4,351,821.60 yr since the blue z = 19 initial profile. This is the
original Run 60 solver. No predictor or offline chemistry result
entered the evolution. The [surface replay](surface.csv) requires the
entire milestone state and configuration to match this checkpoint.
The [independent selection](../../../../test/check_cloud_surface.py)
reconstructs the candidate surface and shock from the [faces](faces.csv).
All ten samples through 341 show a sonic jump. Their [span](episodes.csv)
is only 159,759 s and this designation remains provisional.

| Step | Central T (K) | Hydrogen in H₂ | Slow core face | Surface face | Shock face | Surface mass (M☉) |
|---:|---:|---:|---:|---:|---:|---:|
| 332 | 6,964 | 0.2311 | 10 | 17 | 18 | 0.000803 |
| 341 | 18,923 | 0.0471 | 10 | 15 | 16 | 0.001434 |

The mass inside the slow core is only 8.31 × 10⁻⁶ M☉ at step 332.
Face numbers count outer shell boundaries. The [drop in surface
mass](changes.csv) between 333 and 334 includes +0.000197 M☉ inside
the old face and −0.000373 M☉ from moving the selected surface inward.
The apparent drop cannot by itself be taken as mass loss.

At the first crossing the [largest static mismatch](balance.csv)
inside the slow core is at face 1. Pressure including turbulence gives
+0.25346 cm s⁻² and gravity −0.24393 cm s⁻². Radiation contributes
+6.2 × 10⁻⁹ cm s⁻². This leaves 3.90% of gravity, and the full
velocity derivative including advection and changing face mass is
−0.0323 cm s⁻². At 341 the largest static mismatch is 1.99% at face 10.
The [central shell](edge.csv) starts at zero radius and is 0.574 K
hotter than shell 2 at 332. Shell 53 supplies 10.35% of the total
positive line losses, the largest contribution.

## Numerical limitations

* The step that first crosses the threshold spans 36,468 s. That is
  0.355 of the [central free-fall time](acoustics.csv) and 1.42 times
  the sound travel time across the slow core. It brackets the crossing
  with 331. The exact crossing time and surface mass need refinement.
* The [work](work.csv) is four gas solves, 17 Newton and 82 GMRES
  iterations at 332. Across steps 317–341, [25 accepted steps](cost.csv)
  cost 513 s to advance 23.4 days. There were six error retries and
  zero recorded Newton rejections.
* Over 332–341 the sum of absolute step [energy imbalances](lines.csv)
  is 3.77 × 10³⁵ erg or 1.01 × 10⁻⁶ of H₂ escape. The sum of absolute
  [radiation residuals](radiation_budget.csv) before cancellation is
  5.02 × 10³⁷ erg. Different normalizations answer different questions.
  A small global imbalance cannot certify the individual radiation groups.
* The [six exported channels](central.csv) sum to +3.23 × 10¹⁶
  molecules cm⁻³ s⁻¹ at 332 while the independently stored total
  is −4.16 × 10¹⁴. Rounding the large opposite channels to Float32
  loses the sign. Use the separate total for the solver's result.
  The [chemistry checks](chemistry/README.md) also investigate precision
  before export and the thermodynamic consistency of the rates.

The [controller study](controller/README.md) extends the history
through step 357 and compares the timestep changes in `5c940226`.
The [matched time refinements](refinement/README.md) reveal a severe
central H₂ continuity discrepancy in the hot core at 345 and 347.

## Reproduce

Use the [Run 60 environment](../README.md), an empty OUT, the original
solver G and input tables. Run from the verification checkout.

```bash
set -eo pipefail
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=docs/verification/z19-gravity-time/candidate
d="$OUT/through341"
s="$OUT/surface"
python3 -B scripts/cloud_prefix.py "$Z" 341 "$d" --extend
tail -25 "$d/prefix.sha256" | cmp - "$p/prefix.sha256"
python3 -B scripts/cloud_line_budget.py "$d" > "$d/lines.csv"
for f in diagnostics solver conservation h2_stages lines radiation_budget radiation_midpoints
do
  awk -F, 'NR==1 || $1+0>316' "$d/$f.csv" | cmp - "$p/$f.csv"
done
python3 -B scripts/cloud_line_work.py "$d" 317 341 "$d/work"
cmp "$d/work/work.csv" "$p/work.csv"
python3 -B scripts/cloud_cost.py "$d" 316 341 | cmp - "$p/cost.csv"
python3 -B scripts/cloud_chemistry.py "$Z" 317 334 | cmp - "$p/central.csv"
python3 -B scripts/cloud_acoustics.py "$Z" 317 334 | cmp - "$p/acoustics.csv"
python3 -B scripts/cloud_resolution.py "$Z" {317..334} --dissociation | cmp - "$p/edge.csv"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$G" \
  scripts/cloud_surface.jl "$TABLES" "$Z" "$d/prefix.sha256" "$s" 326 341 30
python3 -B test/check_cloud_surface.py "$s" "$d/diagnostics.csv" | cmp - "$p/changes.csv"
python3 -B test/check_cloud_surface.py "$s" "$d/diagnostics.csv" --balance | cmp - "$p/balance.csv"
python3 -B scripts/cloud_surface_episodes.py "$s/surface.csv" | cmp - "$p/episodes.csv"
```
