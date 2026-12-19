# Same time and first crossings in the donor experiment

At 136853835481474.06 s (4.33664 Myr) the donor experiment has a
hotter centre than the original first-law cloud. Its peak density is
also 50% higher. Comparing first crossings of two peak densities
reduces the apparent temperature difference. The spacing of the saved
times limits what can be inferred about the remaining difference.

Both calculations started independently from the same gas at z = 19.
Only the radiation work implementation differs in the solver source.
Each uses its own adaptive steps. This comparison combines changes in
the numerical operator and the step sequence. Both experiments are
still collapsing. Neither has produced a protostar at this epoch.

| At the same time | 341bbab, step 239 | 2596df8, step 266 |
|---|---:|---:|
| Central temperature (K) | 1,005.6 | 1,318.6 |
| Central density (g cm⁻³) | 1.0085e−15 | 1.1693e−15 |
| Central 2 n(H₂)/n_H | 0.007978 | 0.011402 |
| Shell of maximum density | 42 | 43 |
| Peak density (g cm⁻³) | 1.5091e−15 | 2.2601e−15 |
| Temperature there (K) | 672.0 | 682.2 |
| Surface line luminosity (erg/s) | 4.218e34 | 5.085e34 |
| Central convective power (erg/s) | 2.008e14 | 1.200e15 |
| Central line loss (erg/s) | 1.925e14 | 1.155e15 |
| Pressure moment / magnitude of gravity moment through 65 | 0.944 | 0.930 |
| Net moment / magnitude of gravity moment through 65 | −0.174 | −0.202 |

The [shell profiles](lines.csv) show where the gas is dense. The
[convective and line powers](powers.csv) at the centre nearly cancel
at the endpoint, but [heat can change sign within a step](../refinement/).
The [regional force moments](regions.csv) retain the boundary pressure
and gas motion. A negative net moment is inward. The [face terms](forces.csv)
show outward pressure acceleration at the first interior face in both
clouds. Neither comparison assumes hydrostatic equilibrium. See also the
[full state differences](states.csv).

## Compare the progress of contraction

At a target peak density of 1.5091254036110263e−15 g cm⁻³ the donor
trial crosses between steps 263 and 264, 659 to 1,101 years before
the reference reaches the target. Its centre is at 1,086 and 1,161 K
at the two samples, compared with 1,006 K in the reference. At the
higher target of 2.2601388085895564e−15 g cm⁻³ the reference crosses
between 242 and 243, 885 to 1,167 years after the donor trial. Its
central temperatures there are 1,157 and 1,228 K, compared with
1,319 K in the trial.

These are [bracketing samples](density.csv). No interpolation or
assumption of monotone temperature was used. The four crossing intervals
span 0.17–0.26 local free-fall times at the target densities. At all
eight endpoints, recomputing the enclosed gas mass and tabulated halo
gravity reproduces the saved acceleration at every interior face to
Float32 precision. The largest absolute relative discrepancy between
gas mass integrated from density and gas mass in the checkpoints is
below 2e−13. This checks consistency of the gravitational acceleration.
It does not determine the spatial or temporal truncation error.

## Cost and reproduction

Excluding the first step, the [donor](donor-cost.csv) took 3,624 solver
seconds with 19,834 GMRES iterations, compared with 3,117 seconds and
16,408 iterations in the [reference](reference-cost.csv). These are
observations on a shared laptop. The trial's [target status](status.toml)
and [checkpoint digest](latest.toml) were captured before its first
subsequent accepted step. The public explorer reproduced 267 frames
and 13,243,200 profile bytes at the target.

Follow the [run protocol](../) and use BASE for z19-spectral-adiabat,
DONOR for z19-spectral-radiation-work and HERE for this directory.
Choose a new OUT. Perform the comparison from the analysis checkout.

```sh
set -e
python3 -B scripts/cloud_prefix.py --at-least "$BASE" 243 "$HERE/../../../../adiabat"
python3 -B scripts/cloud_prefix.py --at-least "$DONOR" 266 "$HERE/../donor"
python3 -B scripts/compare_line_profiles.py "$BASE" 239 "$DONOR" 266 --report "$OUT"
python3 -B scripts/cloud_density.py "$BASE" "$DONOR" --shell 65 \
  --density 1.5091254036110263e-15 2.2601388085895564e-15 > "$OUT/density.csv"
python3 -B scripts/cloud_cost.py "$HERE/../donor" 1 266 > "$OUT/donor-cost.csv"
python3 -B scripts/cloud_cost.py "$HERE/../../../../adiabat" 1 239 > "$OUT/reference-cost.csv"
for file in states lines forces regions powers density donor-cost reference-cost
do
  cmp "$HERE/$file.csv" "$OUT/$file.csv"
done
```

For the original trial the next command used the same clean 2596df8
project, manifest, tables, optimization and thread settings.

```sh
bin/titan resume "$DONOR" --h2-tables "$TABLES" --every 1 --snap 1 \
  --steps 128 --wall 10800
```
