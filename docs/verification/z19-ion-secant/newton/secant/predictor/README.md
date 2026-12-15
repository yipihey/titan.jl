# Using two H₂ corrections in the optically thick core

The [optical depths](../depth/README.md) and [signed residuals](215/defects.csv)
suggest a reason to retain one more transfer. On the original step 214
the first two midpoint solves have their largest thermal defect in
shell 2. The next three peak in 46, 45 and 47. The endpoint follows
a similar pattern. The strongest line has radial optical depth
3.05 in shell 46 and 4.53 × 10⁻⁵ in shell 2 at the saved endpoint.
A single scalar adjustment has to accommodate different responses
in the central gas and the surrounding opaque shells.

## Experiment

[Offline code](../../../../../../scripts/cloud_line_depth.jl) runs
the unchanged solver through 214 starting at 213 and requires exact
agreement with the archived state. Within each subsequent stage,
let r, p and q be the three most recent signed transfer defects in
local thermal units, newest first. Minimize the Euclidean norm of

    r + a (r − p) + b (p − q)

using a two-column least-squares solve. Apply the same coefficients
to consecutive differences in the freshly computed escape and intensity
coefficients and absorbed energy rate per mass. Keep the latest density
and spin guess. Fall back to the original secant proposal if only two
vectors exist, the second direction is unused or the result fails the
original admissibility checks. The predictor cannot authorize acceptance.
The unmodified transfer must be used in the final gas solve and the next
sweep must pass both original 10⁻⁶ closure tests. History never crosses
a stage, retry or checkpoint.

## One step at the same duration

[Both paths](215/summary.csv) advanced 238,064,162.769 s with no
rejections. The accepted step changed as follows.

| Measure | Run 63 | Two directions |
|---|---:|---:|
| Midpoint and endpoint gas solves | 10 + 12 | 8 + 9 |
| Newton iterations | 78 | 67 |
| GMRES iterations | 2,758 | 2,310 |
| Transfer sweeps | 23 | 18 |
| Absolute imbalance / escaped H₂ energy | 5.41 × 10⁻⁸ | 2.63 × 10⁻⁸ |
| Absolute continuum residual (erg) | 1.33 × 10³³ | 1.59 × 10³³ |
| Wall seconds | 129.7 | 111.4 |

The [recorded choices](215/depth.csv) include nine two-direction
predictions. The final thermal defects are 2.19 × 10⁻⁷ and
1.80 × 10⁻⁷. The [independent check](215/line-work.csv) reconstructs
the projected norms and tests orthogonality against both columns.
Each row of the signed defect file corresponds to the same row of
the decision log, with one column per shell, starting at the centre.
The peak final material defect is 9.63 × 10⁻¹⁴ or less.

[Maximum differences](215/fields.csv) are 6.79 × 10⁻⁵ K in
temperature and 1.37 × 10⁻⁹ in H₂ fraction. The density difference
relative to the reference peak is 2.95 × 10⁻⁸. These differences
measure sensitivity to iteration policy. They cannot certify spatial
accuracy. The wall times include different logging and machine load.
The [trial cost](215/cost.csv) reports cumulative allocations separately
from process peak resident memory, which includes compilation.
No change was made to the managed solver.

## Reproduction

Use the [parent environment](../README.md) and a fresh OUT. The
standalone work check can also run directly against the tracked CSVs.

```bash
p=docs/verification/z19-ion-secant/newton/secant/predictor
d="$OUT/through215"
q="$OUT/depth215"
python3 -B test/check_cloud_forecast.py
python3 -B test/check_projection_window.py
python3 -B scripts/cloud_line_work.py --forecast "$p/215" "$Y/config.toml" | cmp - "$p/215/line-work.csv"
python3 -B scripts/cloud_prefix.py "$Y" 215 "$d" --extend
cmp "$d/prefix.sha256" "$p/../forecast/through215.sha256"
"${j[@]}" scripts/cloud_line_depth.jl "$TABLES" "$Y" "$d/prefix.sha256" "$q" 214 215
h5diff -q "$Y/ck/ck_000000214.h5" "$q/trial-214.h5"
python3 -B scripts/compare_projection_window.py "$Y" "$d" "$q" 214 215 "$q/check"
for name in depth defects radiation sequence
do
  cmp "$q/$name.csv" "$p/215/$name.csv"
done
for name in line-work fields matched
do
  cmp "$q/check/$name.csv" "$p/215/$name.csv"
done
```
