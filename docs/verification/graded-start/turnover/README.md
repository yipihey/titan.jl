# When does the central molecular fraction turn over?

Both grids reach a sampled maximum near 99% of hydrogen nuclei in
H₂. In the [same sphere](turnover.csv) of radius 1.6118792043e9 cm,
the chemical source changes from positive to negative between
the following saved states. The density and temperature brackets overlap.

| Shells | Steps | nH (cm⁻³) | Temperature (K) | Peak sampled xH₂ |
|---:|---:|---:|---:|---:|
| 101 | 384–385 | 1.073e13–1.167e13 | 1512.4–1520.3 | 0.9899397 |
| 137 | 386–387 | 1.110e13–1.206e13 | 1515.6–1523.3 | 0.9899216 |

The [neutral pair](neutral.csv) dominates the switch. Its collisional
dissociation rate divided by its three-body formation rate rises from
0.9034 to 1.0080 on the coarse grid and from 0.9486 to 1.0419 on the
fine grid. At the first negative coarse sample the forward and reverse
rates are 8.1765e30 and 8.2421e30 molecules/s. The Lyman–Werner term
is −8.39e12 molecules/s against a net of −6.24e28. The small
photochemical contribution here gives no bound on the later stellar field.

The fraction peaks at the first sampled negative source on each grid.
The number of molecules inside the fixed sphere keeps increasing at
that time as gas flows in. The source is an instantaneous chemical
rate, excluding transport. It cannot by itself determine the time
derivative of enclosed molecular mass or locate the precise maximum.
The enclosed H count uses the [solver convention](../../collapse-clock/ledger/inventory.md).
The density coordinate is the average mass density times 0.75/m_H.

## Checks

Each row of turnover.csv sums the same physical sphere (one coarse
or two fine shells). Temperature is mass weighted. Channels hm, ion,
neutral, electron, lw and hd are the H⁻, H₂⁺, neutral collider,
electron, Lyman–Werner and deuterium contributions in molecules/s.
Scale sums their magnitudes. Net is the independently exported total.
The frame reader checks the state against the checkpoint and verifies
the integrated line power. The neutral channel from the checkpoints
agrees with the saved channel to within 5.66e−8 relative across all
59 samples. This checks the export, not the physical rate coefficients.

The checkpoint calculation uses each run's solver and chemical
equilibrium constant. The neutral density guard equals one throughout.
An independent evaluation in Python uses the published forward fits
already implemented in cloud_chemistry.py. For the reverse rate it
multiplies exp(ln K₂) by n(H₂) directly, while the solver adds their
logarithms before exponentiation. Tests include the rounding of
the logarithm and sum when comparing these two evaluation orders.

## Reproduce

Use the [original runs](../README.md), their clean source projects
SRCF (471c4992) and SRCJ (c345dfc6), the verified TABLES and a new
OUT directory. Use the age table from the common-sphere comparison.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 -B scripts/graded_turnover.py "$F" "$J" docs/verification/graded-start/ages.csv > "$OUT/turnover.csv"
julia --startup-file=no --compiled-modules=existing --project="$SRCF" \
  scripts/graded_neutral.jl "$TABLES" "$F" "$OUT/base.csv" 383 411
julia --startup-file=no --compiled-modules=existing --project="$SRCJ" \
  scripts/graded_neutral.jl "$TABLES" "$J" "$OUT/fine.csv" 384 413
{ cat "$OUT/base.csv"; tail -n +2 "$OUT/fine.csv"; } > "$OUT/neutral.csv"
python3 -B test/test_graded_turnover.py
```
