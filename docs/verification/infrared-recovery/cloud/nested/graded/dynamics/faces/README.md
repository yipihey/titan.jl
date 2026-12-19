# Central forces and the motion over a step

**The early first-face force is poorly resolved.** At step 166 in Run
106, changing one pressure by one Float64 spacing changes the first
face acceleration by 2.31 times local gravity. The instantaneous
velocity rate inferred there is −3.32 times gravity. Differencing
the saved velocities over that step gives −0.00230. The first two
faces continue contracting at almost the same fractional rate.

[Measurements](faces.csv) · [Gravity and pressure tests](../README.md) ·
[Earlier pressure study](../../../../../../pressure-precision/README.md)

## First two faces

The grid starts at r = 0. Face 1 is the outer edge of the first
sphere. Compare u/r on faces 1 and 2. In uniform contraction their
velocities differ but u/r agrees. The table uses local gravity
magnitudes as the reference. Pressure spacing is evaluated at the
later endpoint. The two gap columns compare changes in u/r using
both endpoint forces or the actual change in the saved states.

| Run | Step | Pressure spacing / gravity | Mean acceleration / gravity | Gap from endpoints | Measured gap |
|---|---:|---:|---:|---:|---:|
| 100 | 167 | 2.00 | −0.002350 | −3.557 | +5.15 × 10⁻¹³ |
| 101 | 167 | 2.17 | −0.002350 | −13.02 | +2.56 × 10⁻¹³ |
| 106 | 166 | 2.31 | −0.002297 | −4.156 | +2.89 × 10⁻¹³ |
| 100 | 321 | 0.000127 | −0.3060 | −0.00000243 | −6.43 × 10⁻¹² |
| 101 | 321 | 0.000138 | −0.3060 | +0.000453 | −4.14 × 10⁻¹² |
| 106 | 320 | 0.000131 | −0.3217 | −0.000231 | −2.00 × 10⁻¹² |

Each block covers the first saved crossing of 10⁶ or 10¹¹ cm⁻³
in primordial n_H. Across all six crossings in each run the largest
absolute measured central gap is 6.44 × 10⁻¹² or less. Near
initialization even a single pressure increment amounts to 155
times gravity in Run 106. The spacing is a resolution scale.
Equation of state errors and stage residuals are separate. A small
gap checks differential motion only. A common acceleration error,
temperature drift or wall heating could still affect both shells.

## Change in grid spacing

Runs 100 and 101 are the original 101- and 137-shell numerical
controls. Run 106 uses the revised transport on the coarse grid.
At Run 101 face 72 the refined logarithmic shells meet the original
spacing. At step 321, relative to face 71, the pressure contribution
increases by 0.019547 and the inward transport contribution by
0.019551 in units of the respective gravity magnitudes. The
instantaneous normalized rate difference is −4.41 × 10⁻⁶. Over
the accepted step the measured slope gap is +2.01 × 10⁻⁶. The
corresponding gap across faces 36 and 35 of Run 100 is +6.34 × 10⁻⁶.
Those faces span different intervals. The small residual after
cancellation does not justify correcting either term in isolation.

## Definitions and checks

The Julia replay evaluates gas plus turbulent pressure in each
shell. The Python check requires all 4,368 interior face pressure
accelerations to reproduce the original Float32 Explorer samples,
including sign and zeros. It also integrates gas and static halo
gravity independently. The pressure spacing uses the larger adjacent
Float64 spacing times area divided by the dual mass. Use the same
outward mass flux and [changing-mass correction](../README.md)
as in the integral checks. The continuum estimate in `smooth`
multiplies −u²/r by the discrete uniform contraction coefficient
and divides by the local gravity magnitude. It requires inflow.

The columns ending in `_gap` use face i minus the indicated other
face j. For instantaneous pressure, transport and velocity rate,
normalize each face by its own gravity magnitude before subtraction.
`gap_in_spacings` divides the rate gap by the sum of the two normalized
pressure increments. The sum is a comparison scale only.

For a saved interval write H = u/r, a = ∂u/∂t and ḡᵢ for the
mean magnitude of gravity on face i. Use the full checkpoint
velocities, both clock words and the saved Float32 gravity.

- `measured` is Δuᵢ / (Δt ḡᵢ).
- `measured_gap` is (ΔHᵢ − ΔHⱼ) rᵢ / (Δt ḡᵢ).
- `endpoint_gap` is the endpoint average of (aᵢ/rᵢ − aⱼ/rⱼ) rᵢ/ḡᵢ.
  The implicit solve uses intermediate states. An endpoint average
  does not reproduce that integration.

## Explorer

Select the step mean acceleration in the time history or probe
`step_accel` under Structure. The ± range comes from recovering
outer velocities from rounded shell means starting at the stationary
origin. All 90 tested values of `measured` fall within the displayed
half-width. The largest discrepancy uses 81% of the width. The
check also covers CSV, refresh and missing intervals. The much smaller
differences between adjacent face slopes require the checkpoints.

## Reproduction

Use the [original grids](../../../inner/README.md) and
[Run 106](../../README.md). Set F to the 471c4992 checkout with
an existing Julia cache and LIT to the verified v1 line tables.
The same Julia reader evaluates all three saved pressure histories.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONPATH=test:scripts
d=docs/verification/infrared-recovery/cloud/nested/graded/dynamics/faces
(cd "$d" && shasum -a 256 -c SHA256SUMS)
w=$(mktemp -d)
python3 -B test/check_core_balance.py "$w/out" "$RUN100" "$RUN101" "$RUN106" \
  --through 11 --capture "$LIT" "$F"
cmp "$d/faces.csv" "$w/out/faces.csv"
for rev in d8a19c71 ed0646ad 471c4992
do
  xz -dc "$d/$rev.sha256.xz" | cmp - "$w/out/$rev.sha256"
done
```

With Playwright and Chromium installed, set URL to the local Explorer
serving the three managed runs. Adjust identifiers for menu order.

```bash
node test/explorer_step_accel.cjs "$URL" "$d/faces.csv" run100 d8a19c71
node test/explorer_step_accel.cjs "$URL" "$d/faces.csv" run101 ed0646ad
node test/explorer_step_accel.cjs "$URL" "$d/faces.csv" run106 471c4992
```
