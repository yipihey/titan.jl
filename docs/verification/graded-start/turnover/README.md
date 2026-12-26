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

## Why does the fraction increase again?

The [later samples](recovery.csv) show two distinct reversals in the
same central sphere. The chemical source becomes positive first.
The gas subsequently changes from net line cooling to heating.

| Grid | Sampled minimum xH₂ | Chemical sign change | Line sign change |
|---|---:|---|---|
| 101 | 0.916188 at 448 | 447–448, 2.13–2.31e15 cm⁻³ | 456–457, 4.48–4.87e15 cm⁻³ |
| 137 | 0.916139 at 449 | 449–450, 2.23–2.42e15 cm⁻³ | 458–459, 4.69–5.09e15 cm⁻³ |

The two power columns in erg/s integrate the endpoint luminosity
divergence and the coupled gas loss after continuum return. They agree
on the sign in every sample. Negative central power is compatible
with positive surface escape. These measurements alone do not
identify the origin of the incoming radiation.

Starting from zero at the origin, sum the shell powers to recover
the most negative luminosity (min_L), its face (min_r_cm), and the
surface value (escape). At steps 466 and 468 the minima are
−1.066e32 and −1.415e32 erg/s at 4.851e12 cm. These are individual
saved states with different densities. Their difference includes
sampling in time. Surface escape exceeds 2.05e36 erg/s in both.
The largest integrated gas loss (peak_loss in erg/s) occurs throughout
this later window in shell 54 or 90, with the same outer radius of
1.427e15 cm. The inner refinement leaves this shell unchanged.
The reported inward power is a net flux integrated over the sphere,
not a separation into inward and outward intensities.

The [neutral pair](pair.csv) already produces H₂ throughout this
interval. At step 448 its net production is 1.824e35 molecules/s.
Exchange with deuterium consumes 1.820e35 molecules/s. Including
all channels gives +5.26e32 molecules/s, just 0.288% of the neutral
contribution. The corresponding ratio at fine step 450 is 0.713%.
This cancellation makes the relative difference of net sources
sensitive to small changes in conditions.

The [checkpoint rates](exchange.csv) resolve this cancellation.
Multiply each volumetric rate by shell volume v before summing.
Neutral exchange nx makes HD. Ion exchange fr and the three-body
channel hd3 destroy it. Across all twelve sampled states the
magnitude of their sum stays below 9e−6 times integrated nx.
This is a partial reaction sum, excluding transport and other HD
channels. The equilibrium ratios qex and q3 differ by more than
a factor of three even at the first positive samples below the
2112 K fit boundary. Both grids share the [cycle inconsistency](../cycle.md).
Agreement on the reversal does not establish its physical origin.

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
python3 -B scripts/graded_turnover.py "$F" "$J" docs/verification/graded-start/ages.csv --decade 15 > "$OUT/recovery.csv"
julia --startup-file=no --compiled-modules=existing --project="$SRCF" scripts/graded_neutral.jl "$TABLES" "$F" "$OUT/coarse15.csv" 437 466
julia --startup-file=no --compiled-modules=existing --project="$SRCJ" scripts/graded_neutral.jl "$TABLES" "$J" "$OUT/fine15.csv" 439 468
{ cat "$OUT/coarse15.csv"; tail -n +2 "$OUT/fine15.csv"; } > "$OUT/pair.csv"
julia --startup-file=no --compiled-modules=existing --project="$SRCF" scripts/graded_exchange.jl "$TABLES" "$F" "$OUT/coarseHD" 437 447 448 456 457 466
julia --startup-file=no --compiled-modules=existing --project="$SRCJ" scripts/graded_exchange.jl "$TABLES" "$J" "$OUT/fineHD" 439 449 450 458 459 468
{ head -1 "$OUT/coarseHD/zones.csv" | sed 's/^/nz,/'; awk -F, '$2==1{print "101,"$0}' "$OUT/coarseHD/zones.csv"; awk -F, '$2==1||$2==2{print "137,"$0}' "$OUT/fineHD/zones.csv"; } > "$OUT/exchange.csv"
python3 -B test/test_graded_turnover.py
```
