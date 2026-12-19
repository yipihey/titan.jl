# What changes when the time tolerance is halved?

Both 100-shell calculations start at z = 19 with spectral H₂ transfer,
α_t = 0.01 and solver 601792e. They reach exactly 136853835481474.06 s.
Only the requested time tolerance differs. This is an early collapse
sensitivity test of the [lower-diffusion case](../README.md).
It does not select a physical value for α_t.

| Quantity | 0.005, step 261 | 0.0025, step 348 |
|---|---:|---:|
| Central density (g cm⁻³) | 6.58432e−15 | 5.99886e−15 |
| Central T (K) | 719.147 | 717.194 |
| Central 2 n(H₂) / n_H | 0.0333141 | 0.0298902 |
| Escaping H₂ luminosity (erg/s) | 8.65578e34 | 8.30375e34 |
| Escaped H₂ energy (erg) | 2.95010e47 | 2.94818e47 |
| Signed imbalance / escaped energy | 8.651e−5 | 5.380e−5 |
| Pressure moment / absolute gravity moment through shell 65 | 0.87610 | 0.88084 |
| All GMRES iterations | 36,201 | 42,294 |
| Newton / time error rejections | 28 / 8 | 29 / 17 |
| H₂ transfers | 970 | 1,268 |
| Peak process memory (decimal GB) | 6.524 | 6.336 |

The [central measurements](same-time.csv) show a density decrease
of 8.89%, a molecular fraction decrease of 10.28% and a temperature
decrease of 0.272%. The [line luminosity](lines.csv) drops by 4.07%,
even though the [integrated escape](intervals.csv) changes by just
−0.0648%. The [state differences](states.csv) reach 4.31 K in
shell 64 and 3968 cm/s at velocity index 65. The largest absolute
radiation energy change is 2.95e−7 erg cm⁻³ in group 1 of shell 2.
The [two tolerances](differences.csv) do not establish convergence.
Use the work counts above for comparison. The earlier run's timing
includes pauses.

## Collapse phase

At all three [density crossings](density.csv) the maximum density
is in shell 1. At 5e−15 g cm⁻³ the earlier run brackets T between
710.07 and 712.38 K at the two saved endpoints, and x between 0.02460
and 0.02672. The tighter run has 710.79 and 713.13 K, and 0.02377 and
0.02594. The intervals overlap. Phase differences could contribute to
the much larger equal-time change in x. Neither pair supplies the
state exactly at the crossing. No interpolation was used.

## Why the strict force comparison stopped

For each run we tested every interior face using both enclosed gas
mass variables and the independent halo integral. Using checkpoint
mass reproduces all [stored accelerations](forces.csv) after Float32
rounding. Using the density integral fails at one face in the tighter
run. The standard region check still rejects that pair.

At shell 8 the checkpoint mass is 3.898600797538608e16 g. The density
integral gives 3.898600807476106e16 g. The relative discrepancy is
−2.55e−9. Corresponding accelerations of −1.94149652559e−11 and
−1.94149653054e−11 cm s⁻² round to adjacent Float32 values. The
largest relative gas mass mismatch in each calculation occurs at
shell 2, with magnitudes 3.49e−9 and 2.58e−9. The moments in the
table use the actual recorded forces and density-derived shell
weights. The same rows report the mass error and count of mismatches.
No archived value or acceptance threshold has changed.

## Reproduce

Use the [run and comparison commands](../README.md) with TRIAL,
TIGHT and CHECK. HERE is this directory. CHECK contains the
Julia increments, intervals and differences. Run the following
from the analysis checkout.

```sh
set -e
python3 -B scripts/cloud_prefix.py --at-least "$TRIAL" 261 "$HERE/../../alpha273"
python3 -B scripts/cloud_prefix.py "$TIGHT" 348 "$HERE/../tighter30"
python3 -B scripts/compare_cloud_states.py --refine-time \
  "$TRIAL/ck/ck_000000261.h5" "$TIGHT/ck/ck_000000348.h5" > "$CHECK/states.csv"
python3 -B scripts/compare_cloud_forces.py "$TRIAL" 261 "$TIGHT" 348 > "$CHECK/forces.csv"
python3 -B scripts/compare_line_profiles.py "$TRIAL" 261 "$TIGHT" 348 > "$CHECK/lines.csv"
python3 -B scripts/cloud_density.py "$TRIAL" "$TIGHT" --shell 65 --refine-time \
  --steps 261 348 > "$CHECK/same-time.csv"
python3 -B scripts/cloud_density.py "$TRIAL" "$TIGHT" --shell 65 --refine-time \
  --density 1e-15 3e-15 5e-15 > "$CHECK/density.csv"
for f in increments intervals differences states forces lines same-time density
do
  cmp "$CHECK/$f.csv" "$HERE/$f.csv"
done
```

The command below reproduces the separate failed density-integral
check. Expect a gravity mismatch at shell 8.

```sh
python3 -B scripts/compare_cloud_forces.py --regions "$TRIAL" 261 "$TIGHT" 348
```
