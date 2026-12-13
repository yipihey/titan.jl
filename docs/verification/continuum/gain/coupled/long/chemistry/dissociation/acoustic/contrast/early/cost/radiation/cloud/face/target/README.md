# Three radiation work calculations at 4.337 Myr

At 136853835481474.06 s the reconstructed energy trial is between the
other two in both peak density and central temperature. The difference
in the time of contraction matters. At the first crossing of the
reconstructed trial's peak density, the reference centre is still
cooler in both bracketing samples. This comparison does not establish
which discretization is more accurate. The time steps also differ.

| Quantity at the common time | Reference 341bbab | Donor 2596df8 | Reconstructed af78d1e |
|---|---:|---:|---:|
| Accepted step | 239 | 266 | 235 |
| Central T (K) | 1,006 | 1,319 | 1,199 |
| Central 2 n(H₂) / n_H | 0.007978 | 0.011402 | 0.010368 |
| Peak density (10⁻¹⁵ g cm⁻³) | 1.509 | 2.260 | 2.051 |
| Peak shell | 42 | 43 | 42 |
| Temperature there (K) | 672 | 682 | 681 |
| Surface H₂ luminosity (10³⁴ erg/s) | 4.218 | 5.085 | 4.876 |
| Pressure moment / absolute gravity moment through shell 65 | 0.944 | 0.930 | 0.933 |
| Net moment / absolute gravity moment through shell 65 | −0.174 | −0.202 | −0.196 |
| Solver seconds excluding the first step | 3,117 | 3,624 | 3,207 |

The [density crossings](density.csv) bracket the first sample at or
above 2.0511353260849662e−15 g cm⁻³. For the reference this is
between steps 241 and 242, about 586 to 885 years after the comparison
time, with central temperatures of 1,096 and 1,157 K. For the donor it
is between steps 265 and 266, with temperatures of 1,243 and 1,319 K.
The brackets span 0.19–0.20 local free-fall times. The reconstructed
trial has a sample at the target itself. Temperatures between samples
are unknown. None of these states has a protostar.

See the [reference and donor](../../matched/) results, [shell profiles](lines.csv),
[force moments](regions.csv), [heat and cooling powers](powers.csv) and
[cost](cost.csv). The timings include retries and depend on machine load.
Use the [run instructions](../../) and a fresh OUT. Set HERE to this
directory. The last comparison uses checkpoint precision.

```sh
set -e
python3 -B scripts/compare_line_profiles.py "$BASE" 239 "$FACE" 235 --report "$OUT"
python3 -B scripts/cloud_cost.py "$HERE/.." 1 235 > "$OUT/cost.csv"
python3 -B scripts/cloud_density.py "$BASE" "$DONOR" "$FACE" --shell 65 \
  --density 1.5091254036110263e-15 2.0511353260849662e-15 > "$OUT/density.csv"
for file in states lines forces regions powers density cost
do
  cmp "$HERE/$file.csv" "$OUT/$file.csv"
done
```
