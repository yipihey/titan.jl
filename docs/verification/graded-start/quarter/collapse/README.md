# Central collapse on three nested grids

[Data and checkpoint hashes](core.csv) for Runs 106, 107 and 108 use
the same sphere of radius 1.6118792043e9 cm, enclosing one, two or four
cells respectively. [Startup](../README.md) describes the refinement and
the small differences introduced by fitting the initial pressure.
All three runs here use CPU transfer. The [Metal interval](../../../graded-transfer/cloud209/metal/predictor/batches/README.md)
overlaps the 209-shell crossing at 10¹⁷ cm⁻³.

| log₁₀ n_H (cm⁻³) | Cells in grid | T (K) | 2 n_H₂/n_H | Face velocity (cm/s) | Pressure / inward gravity |
|---:|---:|---:|---:|---:|---:|
|12|101|1255.64|0.922994|−0.6294|0.929|
|12|137|1255.67|0.922997|−0.6294|0.848|
|12|209|1255.63|0.922989|−0.6295|0.835|
|15|101|2025.67|0.921394|−22.21|0.931|
|15|137|2025.75|0.921379|−22.19|0.830|
|15|209|2025.78|0.921366|−22.19|0.812|
|17|101|2592.68|0.869932|−225.00|0.974|
|17|137|2600.89|0.865988|−234.06|0.853|
|17|209|2603.48|0.864772|−236.36|0.826|
|18|101|3202.69|0.740692|−661.48|0.982|
|18|137|3211.77|0.735590|−708.80|0.865|
|18|209|3214.43|0.734048|−722.70|0.842|
|19|101|4125.97|0.561834|−1913.03|0.996|
|19|137|4139.61|0.555334|−2105.82|0.895|
|19|209|4143.40|0.553404|−2160.76|0.872|

At 10¹⁸ cm⁻³ the two finer grids differ by 2.66 K, 0.00154 in
molecular fraction and 13.9 cm/s in infall speed. The pressure ratio
shifts by 0.023 even on this last refinement. Dual masses and pressure
stencils change with the grid. Advection contributes −0.00128 cm/s²
on Run 108, larger in magnitude than gravity at that face. A pressure
ratio near unity alone cannot establish hydrostatic equilibrium.

At this crossing the innermost cell on Run 108 is 0.000212 K hotter
than its neighbor. The two bracketing checkpoints give 0.000195 and
0.000217 K. The first coarse sphere is 0.000932 K hotter than the next
coarse shell. These samples show no large central temperature spike.
At 10¹⁹ cm⁻³ the native Run 108 contrast reaches 0.00306 K while the
common sphere is 0.01106 K hotter than its adjacent shell. The latter
contrast is 0.01032 and 0.01092 K on the other grids. The two finer
grids still differ by 55 cm/s in infall speed and 0.0235 in pressure
ratio. These samples cannot exclude transients between crossings.

## Measurement

Match mean hydrogen nuclei density X M/(m_H V) with X = 0.75 and
m_H = 1.6735575e−24 g. Starting at the first central cell crossing,
check the preceding common mass and advance until the sphere brackets
the target. Interpolate linearly in enclosed gas mass across adjacent
checkpoints. Sum shell integrals before deriving mass-weighted T and
hydrogen fractions. Native cell values use density weighting in the
same interpolation. The adjacent shell is the next original shell.
The signed accelerations (cm/s², outward positive) come from saved
Float32 face diagnostics. Delays use both parts of each clock relative
to Run 106. Shell powers and chemical rates are integrated over the
sphere, in erg/s and molecules/s respectively.

Temperature varies by about 27 K and 47 K across the last two Run 108 brackets.
This span gives the sampling scale, not an error estimate. Separate
temporal refinement is needed to assign spatial convergence order.
The short hybrid replay's temperature and abundance differences are
much smaller than these mesh differences. That comparison does not
bound accumulated GPU drift.

Run from the repository root with Python 3.11+, h5dump and a fresh output path.

```sh
python3 -B scripts/graded_core_convergence.py "$F" "$J" "$Q" "$out" 12 15 17 18 19
cmp "$out" docs/verification/graded-start/quarter/collapse/core.csv
python3 -B -m unittest discover -s test -p test_graded_core.py
```
