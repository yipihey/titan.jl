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

## Does the slow core gain mass as the centre expands?

Run 106 continued through repeated reversals of central density.
The [time refinement and chemical check](reversal/README.md) follows
the minimum near step 835 without resetting the intermediate state.
Across steps 701–862 the pressure moment inside the selected slow
core ranged from 0.953 to 1.100 times the magnitude of gravity.
Central density peaked locally at 0.08916 g cm⁻³ on step 701 and
fell to 0.06532 at 794. Subsequent local extrema were at 816, 835,
856 and 860. The changing integration boundary and appreciable residual
forces preclude treating this interval as static. See [samples](core.csv).

Over the next 103374 s after step 701, the Mach 0.1 core grew by
0.000422 M☉. Changes of the selected face contributed +0.000602 M☉
and mass flow contributed −0.000181 M☉. On step 859 the boundary
retreated from 15 to 14 shells. The enclosed mass fell by 0.000479 M☉
while mass inside the new radius rose by 0.00000847 M☉.

For each interval compare the current core mass to the previous mass
at **the current radius**. The remaining change measures the boundary
shift at the earlier time. The separate accreting surface uses the
larger of the two radii. It gained 0.000824 M☉, including 0.000450 M☉
from net inflow and 0.000375 M☉ from boundary changes. These sums
follow different radii over time. Neither is the time integral of
`Mdot_surface`, an instantaneous estimate two faces farther out.

The explorer links `?run=run106&view=core-flow` and
`?run=run106&view=core-shift` select the fixed-radius rate in central
free-fall units and the boundary term in M☉. On fixed Eulerian clouds
with verified central work inputs, a full-precision mass at the
previous core, surface or shock radius takes precedence. Otherwise
the viewer reconstructs the earlier mass from a Float32 logarithm.
It displays the rounding bound and suppresses unresolved terms.
All 302 steps through 862 passed the phone viewport test, including
11 boundary changes and 10 reconstructions from the mass profile.

Use a new OUT and the same project as above. The CSV includes every
interval. The archive keeps boundary changes, surface changes and
density reversals with their neighboring extrema.

```sh
julia --startup-file=no --project="$SOURCE" --compiled-modules=existing \
  scripts/graded_surface.jl "$TABLES" "$F" "$OUT" 560 862
python3 -B scripts/core_mass.py "$F" "$OUT" > "$OUT/core.csv"
node test/explorer_core_mass.cjs "$URL&view=core-flow" "$OUT/core.csv" "$PWD/explorer/index.html"
```
