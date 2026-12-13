# First-law parcel response at the same collapse time

At 136853835481474.06 s, [pilot](../../../../../../README.md) step 330
and [first-law trial](../../../README.md#coupled-test-of-the-first-law-correction)
step 239 have identical clocks. Both start from the same 100 shells at
z = 19 and use α_t = 1, the original eddy opacity and spectral H₂
transfer. The comparison checked initial fields, controls, boundaries
and grid. The trial uses 341bbab. Its numerical changes and the
[earlier separation](../README.md) matter when interpreting the result.

| Quantity | Pilot | First-law trial |
|---|---:|---:|
| Central gas temperature (K) | 3,959 | 1,006 |
| Central density (g cm⁻³) | 1.587e−15 | 1.008e−15 |
| Central 2 n(H₂)/n_H | 1.734e−6 | 0.007978 |
| Central convective heating (erg/s) | 1.232e19 | 2.008e14 |
| Central H₂ loss (erg/s) | 5.725e12 | 1.925e14 |
| Peak-density shell | 40 | 42 |
| Peak density (g cm⁻³) | 8.785e−15 | 1.509e−15 |
| Temperature there (K) | 731 | 672 |
| Instantaneous escaping line luminosity (erg/s) | 9.991e34 | 4.218e34 |
| Cumulative escaped line energy (erg) | 2.957e47 | 2.929e47 |
| Signed imbalance / escaped line energy | 6.244e−5 | 1.223e−4 |

The central [heat input](powers.csv) divided by H₂ loss is 2.15 million
in the pilot and 1.043 in the trial. These are instantaneous terms.
They omit compression, continuum radiation, chemistry and mass transport.
A ratio near one cannot establish thermal equilibrium. [Shell profiles](lines.csv)
show that the density maximum is away from the centre in both cases.
The peaks differ by a factor of 5.82, so these calculations have also
reached different stages of contraction. At the [first crossings of
the same peak density](../density/README.md) the temperature difference
is much smaller. A discrepancy remains even at similar peak densities.

At the first interior face [pressure acceleration](forces.csv) is
+1.380e−3 versus +1.790e−12 cm s⁻². Gravity there is −9.260e−13
versus −5.885e−13 cm s⁻². Through shell 65, the [pressure moment](regions.csv)
divided by the magnitude of the gravitational moment is +0.859
versus +0.944, and the net moment ratio is −0.300 versus −0.174.
Both clouds are still contracting over that region. The [endpoint
comparison](differences.csv) and [states](states.csv) quantify the
differences elsewhere. Reaching this time precedes the pilot stop.
It cannot establish that the trial avoids a later heating instability.

The [energy reduction](intervals.csv) uses 256-bit sums of extensive
terms. After the first step, solver times were 9,386 and 3,117 s.
They cover different numbers of steps along different trajectories.
The [trial record](../adiabat/solver.csv) includes retries.
The [target status](status.toml) and [checkpoint digest](latest.toml)
were preserved before continuation.

## Reproduce

Use the two original run directories RUN and TRIAL with the original
basenames, solver checkout ADIABAT at 341bbab, Julia 1.12.6, h5dump
and Python 3.12. HERE is this directory and OUT must be fresh. Use
one thread including BLAS. Select the exact time so the comparison
remains possible after further steps.

```sh
set -e
python3 -B scripts/cloud_prefix.py "$RUN" 377 "$HERE/../../../../../.."
python3 -B scripts/cloud_prefix.py --at-least "$TRIAL" 240 "$HERE/../adiabat"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$ADIABAT" \
  scripts/compare_clouds.jl --at-time=136853835481474.06 "$OUT" "$RUN" "$TRIAL"
python3 -B scripts/compare_cloud_states.py "$RUN/ck/ck_000000330.h5" \
  "$TRIAL/ck/ck_000000239.h5" > "$OUT/states.csv"
python3 -B scripts/compare_cloud_forces.py "$RUN" 330 "$TRIAL" 239 > "$OUT/forces.csv"
for kind in regions powers
do
  python3 -B scripts/compare_cloud_forces.py "--$kind" "$RUN" 330 "$TRIAL" 239 > "$OUT/$kind.csv"
done
python3 -B scripts/compare_line_profiles.py "$RUN" 330 "$TRIAL" 239 > "$OUT/lines.csv"
for file in intervals differences states forces regions powers lines
do
  cmp "$HERE/$file.csv" "$OUT/$file.csv"
done
head -331 "$HERE/../../opacity/stop/base/increments.csv" > "$OUT/combined.csv"
tail -n +2 "$HERE/increments.csv" >> "$OUT/combined.csv"
cmp "$OUT/combined.csv" "$OUT/increments.csv"
```

To continue once from the saved target, use the same clean solver and
line data. Use the original -O2 runtime. The resume command checks
the stored configuration, checkpoint and runtime before advancing.

```sh
bin/titan resume "$TRIAL" --h2-tables "$TABLES" --every 1 --snap 1 \
  --steps 128 --wall 10800
```

### First new step

The [continuation](../adiabat/solver.csv) reached step 240 at
136863084386073.48 s. Its first new step of 9.248904599421875e9 s
advanced the clock past the pilot stop. It took 15 Newton iterations
and 144 GMRES iterations without a rejected attempt. Exclude its
356.26 solver seconds from warm timings because of compilation.

The centre reached 1,047.12 K at 1.0895e−15 g cm⁻³ with no
protostar detected. Both [line stages](../adiabat/h2_stages.csv)
used two coupling iterations. The original [energy report](../adiabat/conservation.csv)
gave 4.00947e44 erg escaping in H₂ lines and signed imbalance
+4.46542e40 erg over this step. These are the solver's original
Float64 totals.

Extending the [verified history](../adiabat/prefix.sha256) preserved
all input and checkpoint digests and all accepted history bytes through
239. The public explorer reproduced all 241 frames through step 240
including 11,953,600 profile bytes. This establishes a published
continuation of the trial. It does not test an uninterrupted replay
at this particular boundary or establish accuracy past the pilot stop.
