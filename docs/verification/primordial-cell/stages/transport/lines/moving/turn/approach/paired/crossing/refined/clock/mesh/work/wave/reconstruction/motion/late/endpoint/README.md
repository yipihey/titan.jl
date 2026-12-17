# The compression front at a common time

[Endpoint profiles](profiles.csv) · [Largest discrepancies](worst.csv) ·
[Root mean square differences](rms.csv) · [Inner velocities](inner.csv) ·
[Solver and radiation totals](steps.csv) · [Checksums](inputs.sha256)

All four moving-grid trials reached exactly 280,078.94998916204 s
after Run 69 checkpoint 260. The second clock word is zero in all
four. The [earlier comparison](../README.md) describes the scope of
these separate component calculations. They omit convection and
turbulence and initialize H⁻ and H₂⁺ to zero. They cannot be used to
continue the full z = 19 trajectory.

## Spatial resolution remains a limitation

Subdivide each original shell from 11 through 25 into four or eight
radial intervals. T uses minmod reconstruction. G also grades the
transition in shells 9 and 10. H₂ uses the parabolic thermal and
neutral partition reconstruction. The table compares the same mass
interval, original shell 22, ending at 7.15704 × 10³⁰ g. Velocities
are positive outward at the outer face.

| Grid | Shells | Pressure (10⁸ dyn cm⁻²) | T (K) | xH₂ | Velocity (km/s) |
|---|---:|---:|---:|---:|---:|
| 8× T | 205 | 2.9302 | 19220 | 0.09719 | −23.440 |
| 8× G | 209 | 2.9301 | 19219 | 0.09719 | −23.440 |
| 4× H₂ | 145 | 2.9266 | 17977 | 0.08822 | −19.710 |
| 8× H₂ | 205 | 3.4504 | 19981 | 0.08656 | −23.928 |

The 4× H₂ pressure is 15.18% lower than 8× H₂ at this mass.
Changing reconstruction alone on the 205-shell grid also changes
pressure by 15.08% relative to 8× H₂. The close agreement between
the first two rows measures sensitivity to grading only. It gives
little assurance of spatial convergence.

Over original faces 10–25 the RMS velocity difference between
the H₂ grids rose from 146–194 m/s near 200,000 s to **1,148 m/s**
at the endpoint. Even the smallest of the four differences obtained
using each run's final or penultimate sample is 1,121 m/s. The
corresponding endpoint RMS pressure difference is 6.80%. Temporal
refinement on a fixed mesh is needed to isolate the spatial error.
No interpolation was applied at the compression front.

Pressure uses volume weighting, density uses total mass over volume,
and temperature and H₂ fraction use mass weighting. Radii in cm and
velocities in cm/s come from the original outer faces. Other fields
use cgs units. In rms.csv and worst.csv, after compares the final
samples. The two extrema span all four choices of adjacent samples.
Relative fields divide by the right grid's final value. The RMS gives
each of the 16 intervals equal weight. The worst interval is selected
across all 100 original shells by the final absolute discrepancy
after normalization where indicated.

## Central motion and cost

| Grid | Accepted | Retries | Newton corrections | LW largest | LW alone | Peak first-face velocity (m/s) |
|---|---:|---:|---:|---:|---:|---:|
| 8× T | 646 | 8 | 3,788 | 763 | 0 | +269.96 |
| 8× G | 666 | 10 | 3,907 | 792 | 0 | +488.07 |
| 4× H₂ | 427 | 0 | 2,750 | 531 | 0 | +41.37 |
| 8× H₂ | 615 | 0 | 3,595 | 715 | 0 | +39.29 |

The first moving face now reverses on both H₂ grids. At the endpoint
it moves outward at 8.59 m/s on 4× and inward at 5.78 m/s on 8×.
The central cell accumulates zero direct viscous heat in all four
histories. That leaves the cause of the reversal open.

LW leads 2,801 of 14,040 accepted-attempt corrections. In each case
another residual or the face force also exceeded its limit. The same
test found zero isolated LW failures among 144 above-target evaluations
in rejected attempts. A change confined to the LW stopping test would
have saved zero corrections along these paths.

The maximum accumulated direct forward dissociation loss in any shell
is 3.29 × 10⁻⁶ or less in absolute H₂ fraction. Counting only steps
ending within the shielding fit range gives less than 2.85 × 10⁻¹¹.
The [source definitions](../README.md) exclude the inverse reaction
and cannot bound the effect of changing the coupled radiation field.

## Replay and validation

Use the explorer's front comparison at `front.html`. The published
histories have 646, 666, 427 and 615 frames respectively. The
extension added 312 frames on 8× G and 139 on 8× H₂. Previously served
records were verified byte for byte. Browser checks at widths 390 and
1100 compared all 400 original shell intervals with the independent
Python calculation. Face velocities and masses agreed exactly. For
weighted means, 16 machine epsilons allow rounding in two sums of at
most eight positive terms and the division. The checks also cover
mass selection, export, appending a frame and retaining data on a
failed request.

Set VIEW to the preserved binary directory. A local copy is in
`titan-line-checks/run69-step260-front-280078` under the Projects
directory. Use Bash and Python 3.11+ from the verification checkout.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
m=docs/verification/primordial-cell/stages/transport/lines/moving/turn/approach/paired/crossing/refined/clock/mesh/work/wave/reconstruction/motion
p="$m/late/endpoint"
w=$(mktemp -d)
(cd "$VIEW" && shasum -a 256 -c -) < "$p/inputs.sha256"
python3 -B test/test_ion_lw_work.py
python3 -B test/test_ion_lw_work.py "$VIEW" "$m"
python3 -B test/check_front_prefix.py "$VIEW" 200000 "$w/early"
for f in steps inner rms; do cmp "$m/late/$f.csv" "$w/early/$f.csv"; done
python3 -B test/check_front_prefix.py "$VIEW" endpoint "$w/end"
for f in steps inner rms worst profiles; do cmp "$p/$f.csv" "$w/end/$f.csv"; done
```

To rebuild VIEW from complete solver directories follow the
[original launch instructions](../../../README.md#reproduction)
and the [publisher](../../README.md#reproduction). Preserve the
four independent step sequences. The early Git archives cover
only the shorter intervals. To test a server with the full bundle
using Node, Playwright and Chromium, set URL to the mounted explorer.

```bash
node test/ion_front_view.cjs "${URL%/}/" "$m/history.csv" "" "$p/profiles.csv"
```
