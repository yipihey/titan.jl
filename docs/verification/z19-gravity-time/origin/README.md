# Origin and gravity through step 92

Run 60 retains the same zero radius on its inner boundary throughout.
The imposed zero velocity drifts in 21 checkpoints starting at step 72.
The largest absolute value is 1.982e−27 cm/s. The largest absolute
[temperature difference](core.csv) between shells one and two during
steps 73–92 is 1.464e−7 K rounded up. These measurements show no
large thermal spike there. The velocity constraint still needs exact
enforcement. This run has no state edits.

The [gravity check](gravity.csv) covers 99 interior faces at each of
93 checkpoints. Both the stored enclosed mass and an independent sum
of shell masses, each combined with the static halo, reproduce all
9,207 exported Float32 gravitational accelerations. The largest relative
discrepancy between the two gas masses is 1.825e−12 rounded up at step 82.
This checks consistency of the force calculation for the chosen halo.
It cannot establish that the initial cloud has the correct balance of forces.

## Different collapse times

The [peak density brackets](paired.csv) overlap between runs at
10⁻¹⁷ and 10⁻¹⁶ g/cm³. At 10⁻¹⁵ g/cm³ the first saved crossings
are distinct, with time measured from the initial z = 19 profile.

| Run | Steps | Lower time (yr) | Upper time (yr) |
|---|---:|---:|---:|
| 57 | 93–94 | 4,347,100.5 | 4,348,210.0 |
| 60 | 91–92 | 4,345,206.6 | 4,346,155.3 |

The solver versions differ and the trajectories have independent step
controllers. The [central timestep](acoustics.csv) reaches 3.78 local
free-fall times at step 73. The [five spatial samples](resolved.csv)
have a minimum of 16.89 cell widths per Jeans length, in shell 67 at
step 92. Neither comparison demonstrates time convergence.

At step 92 the centre is at 533.28 K with 1.216% of the hydrogen nuclei
in H₂. The neutral three-body rate accounts for 99.32% of the
[central net formation](central.csv) and 67.47% of the
[volume-integrated net formation](integrated.csv). The fractions use
the signed net rate of change of molecule number from chemistry.

## Computational cost

Start at the common clock of step 33. Run 60 reaches step 91 in
[740.7 seconds of timed solves](trial.csv), with 11,379 GMRES iterations.
Run 57 brackets that age between [step 91](lower.csv) and
[step 92](upper.csv), after 874.1–908.5 seconds and 13,360–14,084
GMRES iterations. Host load and different adaptive paths limit this
comparison. Run 60 alone spends [512.4 seconds on steps 73–90](cost.csv),
including 233.5 seconds on steps that retried. None of the recorded
[radiation midpoint checks](radiation_midpoints.csv) calls for a retry
in steps 73–92.

## Live explorer

The [mobile browser check](live.jsonl) on the public route loaded
steps 0–102 in a 1,756,713 byte compressed profile. Adding steps
103 and 104 transferred 24,365 and 24,441 profile bytes respectively.
These counts exclude the history index, catalog and performance CSV.
The browser SHA-256 matched the original profile prefix each time.
Use the [live restart procedure](../README.md#live-restart-from-step-23)
on a growing run to sample three new versions.

## Reproduce

Use the [original inputs and run locations](../README.md), two fresh
output directories OUT and CONTROL, and the original saved runs for
digest and timing comparisons. The table fragments continue the
[previous record](../crossing/README.md).

```sh
d=docs/verification/z19-gravity-time
p="$d/origin"
python3 -B scripts/cloud_prefix.py "$Z" 92 "$OUT" --extend
cat "$d/startup/prefix.sha256" "$d/continuation/prefix.sha256" "$d/crossing/prefix.sha256" "$p/prefix.sha256" | cmp - "$OUT/prefix.sha256"
python3 -B scripts/red_reversal.py "$Z" 92 --core --z19 --report-origin > "$OUT/core.csv"
python3 -B scripts/cloud_line_budget.py "$OUT" > "$OUT/lines.csv"
for f in solver diagnostics conservation radiation_budget radiation_midpoints h2_stages lines core
do
  awk -F, 'NR==1 || $1+0>=73' "$OUT/$f.csv" | cmp - "$p/$f.csv"
done
python3 -B scripts/cloud_cost.py "$OUT" 33 72 90 91 92 | cmp - "$p/cost.csv"
python3 -B scripts/cloud_acoustics.py "$Z" 73 92 | cmp - "$p/acoustics.csv"
python3 -B scripts/cloud_chemistry.py "$Z" 73 92 | cmp - "$p/central.csv"
python3 -B scripts/cloud_chemistry.py "$Z" 73 92 --zone integrated | cmp - "$p/integrated.csv"
python3 -B scripts/cloud_resolution.py "$Z" 73 80 90 91 92 | cmp - "$p/resolved.csv"
python3 -B scripts/cloud_density.py "$Z" --shell 67 --window 0 92 | cmp - "$p/gravity.csv"
python3 -B scripts/cloud_density.py "$RUN" "$Z" --shell 67 --density 1e-17 1e-16 1e-15 | cmp - "$p/paired.csv"
python3 -B scripts/cloud_prefix.py "$RUN" 94 "$CONTROL" --extend
python3 -B scripts/cloud_cost.py "$CONTROL" 33 91 | cmp - "$p/lower.csv"
python3 -B scripts/cloud_cost.py "$CONTROL" 33 92 | cmp - "$p/upper.csv"
python3 -B scripts/cloud_cost.py "$OUT" 33 91 | cmp - "$p/trial.csv"
```
