# Recovering the v1 H₂ calculation

The [Run 39 energy audit](exchange/README.md) follows line and continuum
energy through the coupled equations and the accepted step budgets.
The [collision-induced absorption study](cia/README.md) recovers the
external v1 continuum and checks how it changes the line solution.

The v2 native column below records the earlier solver identified by inputs.toml.
The [conservative sweep and its refinement study](conservative/README.md)
supersede that column and add an independent boundary luminosity.
The [independent collider calculation](iterated/README.md) repeats the
three profiles with spin updates and exports them to the explorer.
The [implicit response study](material/README.md) checks derivatives,
thermal coupling and gravity work on an experimental stage. The
[evolution check](evolution/README.md) records coupled steps and a
restart comparison on the initial Eulerian cloud.
The [paired sweep comparison](sweep/) checks all nine radiation and
population arrays while timing the coupled cloud's line solver.

The archived v1 H2Lines and H2Levels files match the historical checkout byte
for byte. They use 63 states with v ≤ 2 and J ≤ 20, 231 ExoMol transitions,
and five Cloudy collision tables. The literature files are external. Supply a
directory containing H2lines and H2coll with the layout and SHA-256 digests
in [tables.toml](tables.toml). The script reads them without modifying them.

From the repository root with the [verification environment](../abn02-manifest.toml)
and fresh output directories, run

```sh
export JULIA_NUM_THREADS=1
bin/titan test h2
bin/titan h2-check cloud dense bounce --tables ../popiii_lit --native --out runs/h2-states
bin/titan h2-check dense --tables ../popiii_lit --study --out runs/h2-grid
```

The first command needs no external tables. The others use separate processes
so the v1 global caches never enter the v2 evolution. Each output contains
the input digests, runtime settings, shell profiles and summaries. See
[inputs.toml](inputs.toml) for the files used here. Both checks reproduced
the same dense shell CSV byte for byte. These fixtures come from several
development revisions. They do not establish a continuous evolution.

## Which energy is being measured?

The historical v2 runs in this comparison evaluated analytic H₂ cooling
in ZoneResponse and exchanged energy with the IR group. Current coupled
ABN02 runs replace that analytic contribution with level-resolved transfer.
HD and atomic lines have their own contributions.
The analytic column below is only the H₂ exchange with the stored IR field.
It includes electron collisions. The independent line calculations use the
same shell temperatures, velocities and abundances, a CMB boundary, no
stellar source and zero continuum extinction. They omit electron collisions.
This isolates line transport, including the hot inner shells that the v1
production driver could merge. The line power is **not an additive cooling
term** for the v2 calculation.

The Eulerian checkpoints pass the reference grid check but retain small
Newton residuals on the central face. At bounce the radius is −0.704 cm,
compared with a first shell radius of 2.09 × 10⁹ cm. Both ray solvers use
r = u = 0 at that face on private copies. The original values are in
[summary.csv](summary.csv). No saved state or continuation is altered.

| Fixture | Analytic IR exchange | v1 escaping | v1 formal rate | v2 standalone rate |
|---|---:|---:|---:|---:|
| cloud | 2.585e33 | 2.075e33 | 2.075e33 | 2.075e33 |
| dense | 2.145e36 | 7.211e35 | 7.951e35 | 7.369e35 |
| bounce | 2.200e36 | 7.213e35 | 8.016e35 | 7.369e35 |

All entries are in erg/s. The four columns use different radiation fields or
estimators. A ratio between them cannot calibrate a correction factor.

- In summary.csv, `formal_erg_s` integrates the v1 net radiative rate evaluated
  with the intensity from the last formal sweep. `emergent_erg_s` is the outer
  minus inner luminosity. Shell flux differences telescope to that luminosity.
- `v1_erg_s` and `v2_erg_s` compare local statistical equilibrium with identical
  v1 accelerated iteration coefficients and collider mixture. The maximum
  shell population L1 difference is below 7e-15 across the three inputs.
  The v1 relative population stopping criterion ignores very weak populations,
  so its last formal rate can differ from the local solution.
- [native.csv](native.csv) uses the independent v2 transport solver with the
  H₂ collider spin fractions fixed at the v1 solution. Its absolute population
  change limit of 1e-8 serves only to check iteration convergence. All three
  solves finished in three iterations. This solver reports rates, without
  an independent escaping luminosity.

## What limits the result?

The signed gap below is the volume integral of the v1 formal rate minus
escaping power, divided by the volume integral of the absolute local v1
rate. The [dense study](grid.csv) keeps the hydrodynamic state fixed.
Subdividing each original shell preserves piecewise constant gas properties
and linear velocity interpolation. It increases both radial and tangent-ray
resolution. The bin selection can also change.

| Dense transfer calculation | Signed gap |
|---|---:|
| Original 100 shells | 9.4042% |
| Trace every line, including optically thin lines | 9.4042% |
| Population tolerance 1e-9 in place of 1e-3 | 9.4042% |
| Two subdivisions | 4.1197% |
| Four subdivisions | 1.6741% |

At bounce the original grid gap is 10.19%. The dense refinement trend
warrants a conservative angular and radial integration check. Smaller
population tolerances alone leave the discrepancy essentially unchanged.

A separate issue arises near LTE. [precision.csv](precision.csv) repeats
the worst shell by volume-weighted absolute collision versus radiation
discrepancy using a 256-bit stationary distribution and energy sums with
the same input rates. In bounce shell 15 the Float64 collision sum gives
−27.39 erg/cm³/s. The 256-bit collision and radiative sums agree at
+0.00406036, matching the Float64 radiative sum. Near cancellation, use the
net radiative rate for energy exchange and keep the raw collision sum as
a conditioning diagnostic. Higher precision cannot remove errors in the
input tables or radiation field.

## Before coupling to evolution

In v1, PopIIIRun supplied radiation coefficients to PopIIIMaterial, which
re-solved the populations at the Newton iterate and returned continuum
absorption to the gas. A v2 implementation must account for line photons
only once across gas, continuum radiation and escaping luminosity. Verify
the energy balance under refinement, the derivative at fixed radiation
coefficients, updates of the nonlocal field, and restart equivalence before
enabling it. The historical ALI flag alone cannot perform those operations.
