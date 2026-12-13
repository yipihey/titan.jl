# Local cooling and pressure at 523,364.75 years

The two z = 19 cloud calculations reached exactly 16516135376983.941 s
after initialization. The 100-shell run took 93 accepted steps and the
199-shell run took 238. Both used solver 601792e, time tolerance 0.005,
the [same physical inputs](../README.md) and coupled H₂ line transfer.
Both are independent resolution tests. Neither has formed a protostar.

The full cloud radiated 0.0727% more H₂ energy on the finer grid.
Inside 0.16877 pc, however, the fine grid contains 11.6% less gas
and loses 41.7% less gas energy per second to H₂ at this time.
The hydrogen fraction bound in H₂ averaged by gas mass in that
sphere is 0.00117817 versus 0.00117101. Integrated line escape alone
is a poor test of convergence in the collapsing region.

## Molecular inventory at the common time

The [shell integrals](line-shells.csv) sum all fine shells bounded
by each pair of original faces. Inside coarse face 80 (0.16877 pc)
the H₂ inventory is 4.599e53 molecules on the coarse grid and
4.041e53 on the fine grid, a decrease of 12.1%. The instantaneous
net chemical production rates there are +7.737e38 and +5.378e38
molecules/s. These omit transport across the outer face. For the
whole cloud the inventories differ by just 0.096%.

At this same time the total outward H₂ luminosities are 6.1941e32 and
6.2421e32 erg/s. The instantaneous difference is 0.775%. The smaller
energy difference quoted above integrates the history. Each shell
temperature in the CSV is weighted by gas mass. The H₂ fraction uses
twice the molecule count divided by the number of hydrogen nuclei.
Each chemical channel is integrated over the actual shell volumes.

To repeat the additional calculation with the updated analysis scripts,
use the same BASE and GRID as below. The geometry checks require
exactly coincident faces. The shell comparison of forces and powers
reproduced the archived files byte for byte.

```sh
python3 -B scripts/compare_line_profiles.py "$BASE" 93 "$GRID" 238 --nested > "$OUT/line-shells.csv"
cmp "$HERE/line-shells.csv" "$OUT/line-shells.csv"
```

## Common radii

Each pair lists coarse then fine. The radii are rounded for display.
[Mass and cooling](powers.csv) include all shells inside each cut.
Cooling is the instantaneous integral of the gas loss, in erg/s.
[Temperature](regions.csv) is weighted by gas mass. Velocity
is at the shared face with positive values outward. These fixed faces
coincide exactly, so the comparison needs no spatial interpolation.

| Radius (pc) | Mass (solar) | Temperature (K) | Velocity (cm/s) | H₂ loss (erg/s) |
|---:|---:|---:|---:|---:|
| 0.04964 | 0.01732 / 0.01123 | 115.11 / 84.97 | +8361 / −4306 | 3.529e26 / 4.648e25 |
| 0.10345 | 0.1691 / 0.1459 | 116.69 / 105.37 | +1839 / −20924 | 3.752e27 / 2.041e27 |
| 0.16877 | 0.8761 / 0.7744 | 128.19 / 117.89 | −3073 / −13042 | 3.269e28 / 1.905e28 |
| 0.57380 | 29.08 / 28.72 | 157.30 / 153.92 | −14586 / −12841 | 2.588e30 / 2.311e30 |

Five shared velocities have opposite signs at coarse faces 75–78
and 82. At face 80 (fine face 159) both velocities are inward.
The [whole-sphere pressure moment](../regions/README.md#whole-shells-and-the-boundary-term)
divided by the magnitude of the gravity moment there is −2.3800
and −2.4346. Both pressure and gravity act inward in this integral.

For the [coarse](../../fixed.csv) and [fine](fixed.csv) histories,
the diagnostic sums only complete dual cells using rounded export
data. This excludes the last half shell. The respective endpoint
ratios are −3.2522 and −2.5710. The last sampled positive to negative
crossings lie in 455,779–468,365 and 412,543–414,650 yr. The intervals
are disjoint. The [individual accelerations](forces.csv) are in cm s⁻².
Sampling can miss additional changes between steps.

## Central gas

The innermost shell has the same outer radius of 2.0871e9 cm on
both grids. The central temperatures are 112.09 and 55.27 K.
The [100-shell time refinements](../time/quarter/README.md) give
110.28 and 109.57 K. The spatial difference exceeds those changes.
The fine mesh still needs its own time refinement to separate the
effects of space and time discretization.

The [fine centre](centre.csv) reached 233.01 K at step 121, then
223.10 K at step 122. At step 122 the convective contribution was
−1.297 erg g⁻¹ s⁻¹ while H₂ removed 0.000346 erg g⁻¹ s⁻¹.
These instantaneous rates cannot assign the finite temperature
change to one process. The density maximum is off centre in both
final profiles, in [shell 81](../../centre.csv) and shell 164.

## Energy and profile checks

| [Interval](ledger/intervals.csv) | 100 | 199 |
|---|---:|---:|
| Initial H₂ luminosity (erg/s) | 5.30859e32 | 5.29327e32 |
| Final H₂ luminosity (erg/s) | 6.19406e32 | 6.24205e32 |
| H₂ energy escaped (erg) | 9.30991e45 | 9.31667e45 |
| Recomputed signed imbalance / escaped energy | 5.4391e−7 | 4.1834e−8 |
| Final central density (g cm⁻³) | 2.36349e−21 | 2.09592e−21 |

The audit sums [increments](ledger/increments.csv) from checkpoint
energies reduced at 256-bit precision plus recorded flux work minus
recorded net sources. It uses Titan's equation of state. The explorer
sums recorded imbalances directly and gives 3.9365e−8 for the fine
run. Small signed residuals can hide cancellation. Convective heating
integrated over zones with positive contributions is 1.34e30 versus
1.39e31 erg/s. Cooling elsewhere offsets it. The outer convective
flux vanishes in both runs. Residuals from summing rounded Float32
rates do not measure escape.

The [profile distances](ledger/profiles.csv) integrate absolute
differences of piecewise constant fields over the union of shell
edges, normalized by the corresponding fine-grid integral. The
temperature weights use fine-grid gas mass. These are differences
between representations, including differences already present
at initialization. Neither grid is an exact reference.

| Field and weight | Initial | Final |
|---|---:|---:|
| Density, volume | 11.26% | 11.38% |
| Temperature, mass | 3.51% | 2.90% |
| H₂ gas loss per volume, volume | 12.46% | 13.59% |

## Cost and reproduction

The [fine run](../regions/fine/status.toml) reached the target without
a restart. Peak process memory including compilation was 6.26 GB.
It used 13,152 GMRES iterations, 18 Newton rejections, six error
rejections, 787 line transfers and 496 reuses. The 100-shell run used
4,636 GMRES iterations through step 93. Excluding compilation and
[known pauses](../regions/README.md#cost-through-step-176) including
step 191 leaves 204 fine steps with a median of 24.65 s and a total
of 6,441.15 s. The raw warm_s column includes pauses.

Use analysis d70598e, Python 3.11+, h5dump and Julia 1.12.6.
Set SOLVER to the instantiated solver checkout at
601792e5f5aab2c1b2d116464a96736509515d73. Use the original directory
names for [BASE and GRID](../README.md#time-refinement-control-and-reproduction).
Set HERE to this directory and OUT to a fresh path. The simulations
ran at optimization level 2 with one Julia thread and one BLAS thread.

```sh
set -e
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_THREADS=1
mkdir "$OUT"
python3 -B test/test_cloud_heat.py
python3 -B test/test_force_window.py
python3 -B scripts/cloud_prefix.py "$GRID" 238 "$HERE/../regions/fine"
python3 -B scripts/compare_cloud_forces.py "$BASE" 93 "$GRID" 238 > "$OUT/forces.csv"
for mode in regions powers; do
  python3 -B scripts/compare_cloud_forces.py "--$mode" "$BASE" 93 "$GRID" 238 > "$OUT/$mode.csv"
done
python3 -B scripts/force_window.py "$GRID" 1 238 --shells 159 169 175 > "$OUT/fixed.csv"
python3 -B scripts/cloud_centre.py "$GRID" 1 238 > "$OUT/centre.csv"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" \
  scripts/h2_interval.jl --reference-step=93 "$OUT/ledger" "$BASE" "$GRID"
for f in "$OUT"/*.csv "$OUT"/ledger/*.csv; do cmp "$f" "$HERE/${f#"$OUT"/}"; done
```
