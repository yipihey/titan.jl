# Why does refining the timestep change the IR flux at face 33?

The leading sensitivity is the **repeated adjustment of angular
history to the energy equation**. A new adjustment at the first
stage of every substep feeds the next angular solve. We can isolate
this effect even when the three calculations start from exactly the
same saved radiation field. The measurement concerns one 13,076.76 s
interval in the [Run 100 trial](../README.md), starting at trial
checkpoint 1458. The continuous run is separate.

[Face differences](differences.csv) · [Stage terms](terms.csv) ·
[Pulse responses](pulse.csv) · [Step averages](propagation.csv) ·
[Interval averages](interval.csv) · [Raw data](stages.tar.xz) ·
[Checksums](inputs.sha256)

## What changes in the coupled calculations?

Face 33 is the outer edge of shell 32, at 4.85139 × 10¹² cm. All flux
values below are in erg cm⁻² s⁻¹, positive outwards. We use the
[weighted face equation](../../../../../../continuum-work/face/README.md)
at both TR-BDF2 stages of all seven accepted steps. The table gives
the change in interval-averaged comoving flux, finer minus coarser.

| Signed contribution | 1 → 2 | 2 → 4 |
| --- | ---: | ---: |
| Radiation pressure gradient | −181.2 | −345.3 |
| Inertia | −0.3 | −0.6 |
| Advection and work | −1.0 | −1.7 |
| Stationary sweep | −1,265.1 | −2,391.9 |
| Remaining history and finite timestep | +417.1 | +1,703.1 |
| Latest angular energy adjustments | +17,867.2 | +31,875.1 |
| Assembled residual | < 10⁻⁶ in magnitude | < 10⁻⁶ in magnitude |
| **Total** | **+16,836.7** | **+30,838.8** |

The largest change is 4.96 × 10⁻⁵ of the finer peak flux. Removing
the latest adjustment in shell 32 alone gives a sensitivity of
+34,276 on the second halving. This overlaps the terms above.
Removing incoming CMB light for a single sweep changes the weighted
face term by at most 1.20 × 10⁻⁷ over all 14 stages. See
[sensitivity checks](sensitivity.csv) and [surface flux](surface.csv).
Earlier radiation, including the initial CMB, remains in the histories.

## How much comes from each adjustment?

Here we isolate only shell 32 and examine the raw angular flux
**before** matching it to the moments at interior faces. This
diagnostic has different weights from the coupled table. Keep the
accepted extinction and sources at each stage. In each direction,
undo the most recent multiplicative energy adjustment by multiplying
the post-adjustment intensity by the shell shift divided by the
post-adjustment shell mean and subtracting that amount. Recover the
TR mean from the old and extrapolated TR endpoint rays, including
their stored low words. Leave the initial checkpoint untouched.

Let P be the prior endpoint adjustment and T the new TR mean
adjustment in one direction. With γ = 2 − √2, b = (1 − γ)/(2 − γ)
and B = (1 − γ)²/[γ(2 − γ)], the first sweep sees P. The second
sees 2(1+B)T − (1+2B)P from extrapolation. We check this separately
for every stored direction against differences measured in Julia
before and after the adjustment. The integrals over the half chords
must recover the respective shell energy changes. We then propagate
the two signed terms separately, and weight the stage fluxes by
1 − b and b. The largest discrepancy with direct subtraction of the
two raw sweeps is 1.94 × 10⁻⁷ or less.

| Substeps in the interval | From P | From T | Combined |
| ---: | ---: | ---: | ---: |
| 1 | 0 | 14,238 | 14,238 |
| 2 | 5,671 | 27,398 | 33,069 |
| 4 | 15,803 | 50,885 | 66,688 |

The zero in the first row follows from using the same accepted seed.
The term from T alone grows by 23,487 on the last halving. In the
last of four steps, P contributes +21,056 and T contributes +50,834.
The new term is large enough to matter even if the earlier direct
pulse has already passed the face.

## Independent light-travel test

Consider a single P perturbation in the last substep. Freeze the TR
coefficients throughout the test. Exclude further emission changes,
scattering back into the ray, moment matching and additional
adjustments. The result measures the uncollided part of the pulse.
The latest possible arrival at this sphere is 2r/c = 323.65 s.
The shortest TR interval is 1,915.05 s. The exact direct contribution
at either stage endpoint is therefore zero. The time integral is finite.

Use the same annular volumes as the solver, then subdivide the impact
annuli for a geometry check. For a chord segment of length L and
extinction χ, set w(x) = (1 − exp(−x))/x with w(0) = 1. The recovered
perturbation has profile P exp(−χs)/w(χL) at distance s from the
upstream edge. Both histories must be in the incident-mode regime.
At the downstream end this gives a constant pulse of amplitude
P exp(−χL)/w(χL) for duration L/c. An initially inward perturbation
also traverses the interior and the outward segment. Multiply by the
transmission of that additional path and delay by its light time.
Sum the pulse integrals with the projected ring areas and divide by
the area of the sphere and the full step duration.

For an independent time integration check, apply TR-BDF2 to the
same continuous translation and extinction problem. In distance
units h = bcΔt, the implicit sweep R averages the outgoing pulse
against exp(−s/h)/h. Applying R twice gives the kernel
(s/h) exp(−s/h)/h. Integrate both kernels over each delayed pulse.
The BDF endpoint is 2(1+B)R² − (1+2B)R applied to P. Combine it with
the first stage using the same quadrature weights. This is a
continuous-path calculation with frozen coefficients.

| Last step of four | Mean flux response |
| --- | ---: |
| Direct integral, one annulus per shell | 21,922 |
| Direct integral, uniform initial perturbation within each segment | 22,363 |
| Direct integral, 16 / 64 / 256 subdivisions per annulus | 21,517 / 21,519 / 21,519 |
| Continuous paths with both implicit stages | 23,073 |
| Prior adjustment in the recorded raw sweeps | 21,056 |

The two implicit stages give +71,900 and −94,807 individually in
the continuous-path test. The negative value is a signed response of
the time integrator to a positive perturbation. It does not imply a
negative total radiation intensity. The angular subdivisions reuse
the parent directional means and refine only the path geometry.

These measurements explain a sensitivity. They cannot determine the
fully coupled flux error. The solver adjusts the ray means to conserve
the energy transported by the moment flux. Simply dropping this
correction would lose that consistency. A candidate should match the
face power and shell energy together, reproduce time-integrated pulse
transport and reduce the sensitivity under coupled refinement. No
production physics, tolerances or saved solutions changed.

## Reproduction

Use Python 3.12 with h5dump and the [trial environment](../../README.md#reproduction).
The three new tables of raw measurements occupy a single compressed
archive. The gas and radiation states come from the parent reports.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/accretion-cost/ionization/correction/managed/refinement/pulse
w=$(mktemp -d)
for p in "$d" "$d/.." "$d/../.."; do (cd "$p" && shasum -a 256 -c inputs.sha256); done
tar -xJf "$d/../../measurements.tar.xz" -C "$w"
tar -xJf "$d/../replays.tar.xz" -C "$w"
tar -xJf "$d/stages.tar.xz" -C "$w"
python3 -B test/test_ir_refined_faces.py
python3 -B test/check_ir_refined_faces.py "$w/compare/trial" "$w/resolve" "$w" "$w/audit"
for f in "$w/audit/"*.csv; do cmp "$f" "$d/${f##*/}"; done
cmp "$w/audit/flux_refinement.csv" "$d/../peak.csv"
```

Regenerate the measurements with Julia 1.12.6, solver B at
`b5830409` and the v1 molecular data directory LIT. This also
checks each saved angular history and the entire one-step endpoint.

```bash
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
julia --project="$B" -t1 --startup-file=no --compiled-modules=existing -O1 \
    test/ir_refined_faces.jl "$LIT" "$w/compare/trial" "$w/resolve" "$w/check.csv" 1459
for s in '' .surface.csv .pulse.csv; do cmp "$w/check.csv$s" "$w/replay.csv$s"; done
```
