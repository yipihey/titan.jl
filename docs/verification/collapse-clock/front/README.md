# Does the timestep limit move with the H₂ front?

The [two-grid follow-up](paired/README.md) checks front motion and the
cost of changing the timestep tolerance over a common physical interval.

Run 106, solver 471c4992, fixed 101-shell grid. During steps 702–775,
the shell limiting the timestep lay immediately inside the largest
outward jump in H₂ fraction on 70 of 74 accepted steps. The inward
sonic candidate also coincided with that interface on 64 of those 70.
These locations come from separate measurements in [track.csv](track.csv).
Face labels here count the shell whose outer face is sampled. Add one
for Julia array indices. The jump is the difference between cell means.
The sonic test uses the smaller adjacent sound speed in the grid frame.

| First step | Event |
|---:|---|
| 730 | Largest outward H₂ jump moves from face 15 to 16 |
| 734 | Error peak moves from shell 15 to 16 |
| 740 | First inward sonic candidate moves from face 15 to 16 |

The two radii are 0.863 and 1.117 solar radii. Discrete crossings alone
cannot establish a shock speed, its physical width or its entropy jump.
The central density reached a local maximum of 0.08916 g/cm³ at step
701 and fell to 0.07426 by step 775 while the front advanced outward.
Treat the earlier [formation flag](../formation/README.md) cautiously.

## Step 706 and its rejected attempt

One original interval reproduced both the error rejection and the saved
endpoint. The comparison splits **the accepted 411.763 s** into two and
four equal intervals from the same checkpoint, retaining both clock parts.
The maximum absolute difference in xH₂ over all shells dropped from
7.16e−7 for one versus two to 2.31e−7 for two versus four. The maximum
relative temperature difference dropped from 8.24e−7 to 1.49e−7.
See [resolution](resolution.csv) and [work](substeps.csv). The first call
includes compilation. These are local time comparisons only.

## Why the net rate can mislead

The [stage integrals](front.csv) use the same graded face fractions and
mixing conductances as the residual. Mass flux is positive outward.
Sum inner minus outer fluxes with TR and BDF weights 1/√2 and 1−1/√2.
In [budget.csv](budget.csv), x counts the fraction of hydrogen nuclei
in molecules. For initial fraction x₀ and final mass m, the advective
contribution is (integrated tracer inflow − x₀ × integrated mass inflow)/m.
Mixing and chemistry also divide by m. The tracer uses gas mass times x,
so its gram columns omit the common hydrogen mass fraction.

The inferred chemical contribution subtracts advection and mixing from
the measured change in x. It includes the unresolved tracer residual
and any mass closure error. It cannot independently validate kinetics or
identify the individual reaction channels.

| Shell | Steps | Integrated raw chemistry | Inferred from balance |
|---:|---:|---:|---:|
|12|1|+0.73943|+7.8601e−6|
|12|2|+0.07075|+7.8627e−6|
|12|4|−0.12415|+7.8634e−6|
|15|1|−0.0220305|−0.0150216|
|15|2|−0.0156372|−0.0150216|
|15|4|−0.0151519|−0.0150217|

For shell 15 in the original interval, advection contributes +0.0068024
and mixing −0.0001056. The observed change is −0.0083248. The raw
chemical integral leaves a +0.007009 closure gap. Its decrease under
subdivision in shell 15 does not extend to the inner shells.

[Endpoint probes](sensitivity.csv) perturb one value at a time in a
copy, holding other state variables fixed. The six channel rates are
molecules cm⁻³ s⁻¹, nH counts hydrogen nuclei cm⁻³ and rate_s is dx/dt.
At shell 12 the slope with respect to x is about −2.38e13 s⁻¹.
Changing x to the next larger Float64 shifts dx/dt by an amount which,
multiplied by the interval, is −0.058. This is a conditioning measure,
not a trajectory prediction. The actual change in x was +1.11e−5.
Temperature sensitivity and cancellations between large opposing
channels also matter. In shell 15 the single-increment tests alone
do not explain the closure gap. The [tolerance and arithmetic tests](precision/README.md)
isolate two sources of sensitivity at the same endpoint.
Avoid interpreting the sign of the plotted snapshot rate as proof of
net formation or destruction in the hot interior.

## Reproduce

Run from the audit checkout with the original project SRC, verified
tables LIT, managed run F and an empty OUT. Run the commands serially.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
julia --project="$SRC" --startup-file=no --compiled-modules=existing scripts/graded_surface.jl "$LIT" "$F" "$OUT/surface" 560 775
python3 -B scripts/graded_surface.py "$F" "$OUT/surface" > "$OUT/history.csv"
awk -F, 'NR==1 || ($1>=702 && $1<=775)' "$F/step_errors.csv" > "$OUT/peaks.csv"
python3 -B scripts/graded_front.py "$OUT/surface" "$OUT/peaks.csv" > "$OUT/track.csv"
julia --project="$SRC" --startup-file=no --compiled-modules=existing scripts/graded_front.jl "$LIT" "$F" "$OUT/refine" 706 12 19
python3 -B scripts/graded_front.py "$OUT/refine" > "$OUT/budget.csv"
julia --project="$SRC" --startup-file=no --compiled-modules=existing scripts/front_sensitivity.jl "$LIT" "$F" "$OUT/sensitivity.csv" 706 12 19
python3 -B test/test_collapse_clock.py
python3 -B test/test_graded_surface.py
```
