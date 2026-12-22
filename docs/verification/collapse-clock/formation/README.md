# What triggered Run 106's protostar indicator?

**Step 574 marks a molecular fraction threshold during rapid collapse.**
The indicator alone does not establish a hydrostatic protostar or a
resolved accretion shock. These are diagnostic events only. They save
milestone checkpoints without changing the step or physics.

The [92 consecutive intervals](history.csv) use checkpoints from steps
560–652 of the [101-shell cloud](../README.md). At steps 573 and 574
the slow region ended at face 15 and the inward sonic candidate was at
face 21. The central density was already above 1e−4 g/cm³. The fraction
of hydrogen nuclei in H₂ fell from 0.2592 to 0.2460, crossing 0.25.
The velocity change at step 574 was 0.904 sound speeds over six face
intervals and 0.178 over the last one. A smooth velocity ramp can pass
this test. Neither a shock jump in the moving shock frame nor entropy
production is established by the criterion.

In the inner 11 shells, the outward pressure moment including turbulent
pressure was 1.010 times the magnitude of gravity. Inward transport
contributed −0.575 on that scale. Central density and mass within the
fixed radius 0.307 R☉ were rising at logarithmic rates of 1.226 and
1.203 per endpoint free-fall time. The velocity change contributed
−0.144 and changing mass −0.379 to the step-averaged momentum rate.
By step 584 the central density rate was still 1.009. Before assigning
a formation time, follow the subsequent deceleration and support over
time and compare the shock structure and fluxes on a finer grid.

The first positive velocity moment change in this window occurs at
step 647 and remains positive through step 652. All nine interior
faces in the ten-shell slow core still have negative velocity over
those six steps. At 652, velocity_rate is +0.00303 and loading_rate
is −0.02438. Accumulating inward-moving mass explains why the momentum
rate can stay negative while infall slows. Central density and enclosed
mass rates are still +0.301 and +0.258 per local free-fall time.
This short interval does not establish sustained hydrostatic balance.
The [HD exchange discrepancy](../../graded-start/cycle.md) also affects
the interpretation of the dense chemistry.

## Reading the data

* dt and tff are seconds. The latter uses the endpoint central gas
  density rho in g/cm³ and the uniform-sphere free-fall formula.
  T is kelvin. Both logarithmic rates use the accepted interval
  verified against the two parts of the diagnostics clock.
  mass_rate always compares the same radius at both ends of a step,
  even when the selected core shrinks from one row to the next.
* formed is the original diagnostic flag. shells counts shells inside
  the contiguous Mach 0.1 core. sub and sonic are one-based faces
  counting the origin. The scan extends beyond the original six-face
  window to expose missed crossings. Only in_search crossings enter
  the shock test. mach, span and local divide inward speed, its increase
  from sub and its increase from the preceding face by the smaller of
  the two adjacent EOS speed estimates. density_jump and temp_jump
  are adjacent inner/outer ratios at sonic. The estimator uses
  √(5p/3ρ), a proxy during dissociation.
* The force columns use instantaneous endpoint accelerations on faces
  strictly inside the Mach 0.1 core, weighted by radius times half the
  sum of adjacent shell masses and normalized by the magnitude of the
  gravity moment. Positive is outward. net_absolute sums magnitudes.
  closure checks the force sum against net at Float32 export precision.
  velocity_rate and loading_rate use the same normalization and the
  exact product difference M_new Δu + u_old ΔM for dual mass M,
  divided by dt. Their sum is an interval average and can differ from
  instantaneous net.

## Reproduce

Use solver 471c4992 and the same verified tables as the
[energy audit](../ledger/README.md). OUT must be new. URL selects
Run 106 on the local explorer. Chrome and Playwright are needed only
for the browser comparison. The checked-in data contain the reduced
measurements. The scripts regenerate the detailed face records.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
julia --startup-file=no --project="$SOURCE" --compiled-modules=existing \
  scripts/graded_surface.jl "$TABLES" "$F" "$OUT" 560 652
python3 -B scripts/graded_surface.py "$F" "$OUT" > "$OUT/history.csv"
cmp "$OUT/history.csv" docs/verification/collapse-clock/formation/history.csv
python3 -B test/test_graded_surface.py
node test/explorer_formation.cjs "$URL" "$OUT/history.csv"
```
