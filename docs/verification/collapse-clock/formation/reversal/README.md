# Does the central density minimum survive shorter timesteps?

Yes, locally on the 101-shell grid. From Run 106 checkpoint 834,
advance 1022.841 s and then 1045.533 s with one, two or four TR-BDF2
steps per interval. Each path continues from its own intermediate
checkpoint. The control reproduced both complete saved states exactly.
Every path matched both components of each endpoint clock.

| Steps per interval | Central density at 835 (g/cm³) | At 836 (g/cm³) | Sum of absolute energy imbalances / sum of absolute energy changes |
|---:|---:|---:|---:|
| 1 | 0.0589364284 | 0.0590363669 | 9.55e−6 |
| 2 | 0.0589372028 | 0.0590385552 | 2.14e−5 |
| 4 | 0.0589374075 | 0.0590391205 | 4.88e−5 |

The starting density was 0.0589938707 g/cm³. In the [finest replay](steps.csv)
the last quarter of 835 starts at 0.0589360127 g/cm³. The first
interior face velocity changes from +128 to −226 cm/s during that
quarter. Central density has already begun to rise by the saved time.
The minimum sample alone cannot locate the exact turning time.

At [835](835.csv) and [836](836.csv) the largest relative density
change over all shells shrinks by factors of 3.78 and 3.87 on the
second halving. The maximum absolute H₂ fraction change falls to
5.32e−7 and 1.05e−6 or less. No attempt was rejected. The largest
line closure defect was 1.32e−10. The energy ratio above uses
the absolute values of imbalance and dE_tot in erg across both
intervals. The [stage audit](ledger/README.md) localizes most of
the imbalance to the ten outermost shells.
These two intervals do not bound long-term phase error, startup
effects or radial discretization error.

## Why is there still molecular hydrogen?

At 835 the centre has 2.64e22 hydrogen nuclei/cm³ at 42,663 K.
The [kinetic fraction](core.csv) 2n(H₂)/n(H nuclei) is 0.04084282.
A separate H/He equilibrium solve with the same free-energy model
gives 0.04084247. Removing both Coulomb and hard-sphere corrections
in the comparison gives 0.08456861. The comparison excludes radiation,
metals and deuterium and fixes X and Y to the saved values. Both solves
share Titan's partition functions. This is an internal check with
strong sensitivity to the adopted nonideal physics. Independent
validation of the dense gas equation of state remains necessary.

The ratio of the guarded to actual neutral density is neutral_factor.
Departure columns give ln[n(H)²/n(H₂)] − ln K₂ in cgs, or the
corresponding ionization residual for n(p)n(e)/n(H). The equilibrium
columns use their own densities and constants. The norm columns
record the solver residual. Columns hm through hd are signed H₂
source terms from an endpoint residual evaluation in molecules/cm³/s.
At 835 exchange with deuterium contributes −4.92e28, almost cancelling
all other channels combined. The reported net of −5.50e19 is only
5.6e−10 of the sum of magnitudes. Its sign and integral are sensitive
to [rate arithmetic](../../front/README.md) and the
[incompatible exchange equilibria](../../../graded-start/cycle.md).
Close abundances alone cannot establish correct individual rates.

## Replay

Use the [formation audit environment](../README.md) with two new
output directories. The step log includes compilation and local
machine timings. The resolution files are archived as 835.csv and
836.csv. Allocated bytes measure cumulative allocation per solve.

```sh
julia --startup-file=no --project="$SOURCE" --compiled-modules=existing \
  scripts/graded_reversal.jl "$TABLES" "$F" "$OUT" 835 836
python3 -B test/test_graded_reversal.py "$OUT"
julia --startup-file=no --project="$SOURCE" --compiled-modules=existing \
  scripts/graded_hot_core.jl "$TABLES" "$F" "$HOT" 560 574 620 650 701 795 834 835 836 862 900
```
