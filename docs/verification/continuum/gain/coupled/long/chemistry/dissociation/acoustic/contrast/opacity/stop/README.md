# Two numerical stops before protostar formation

The [face-opacity trial](../README.md) failed at step 348. All 349
checkpoint clocks and hashes match the [record](../../eddy348/prefix.sha256).
At the [last committed time](../../eddy348/status.toml) of
136832387158883.22 s, the spacing of Float64 values is 0.015625 s.
Adding the attempted 0.005135151051435824 s leaves this time unchanged.
The last accepted duration was 0.010270302102871647 s and advanced
one tick. The earlier [pilot](../../../../../../README.md)
stopped for the same reason. Neither trajectory reached stellar death
or a credible protostar. Neither was continued by changing its clock.

## Central dynamics

Over [317–348](acoustics.csv), central temperature rose from 6,227 to
10,384 K while density fell from 1.2575e−15 to 1.2523e−15 g cm⁻³.
At 348 the first face moved outward at 0.5265 km/s. Its pressure
acceleration was +641.69 cm s⁻² and gravity −7.31e−13 cm s⁻².
The net acceleration was +616.51 cm s⁻². Over the accepted duration
the momentum increase divided by time and final dual mass was
+615.01 cm s⁻². The central sound crossing time was 1,934 s.

The [first interior face](enthalpy.csv) carried 1.4011e25 erg/s inward.
The corresponding central heating was 2.9380e11 erg g⁻¹ s⁻¹. H₂
lines contributed **heating** of 1.586 erg g⁻¹ s⁻¹ at the centre
while the integrated cloud emitted 1.0043e35 erg/s. The [central
chemical rate](chemistry.csv) was positive. The line transfer and
chemical diagnostics cannot explain the magnitude of convective
heating. The trajectory provides a failure case for transport tests.

## Precision of the energy difference

The native ledger subtracts two totals over the entire grid.
In the final contiguous interval where that subtraction returned
zero, compare the reported imbalance to an independent reduction.
The two intervals are defined separately and sample different times.

| Measure | [Pilot](base/stop.csv) | [Face opacity](ledger/stop.csv) |
|---|---:|---:|
| Steps | 345–377 | 323–348 |
| Sum of accepted durations (s) | 66.07015 | 14.61426 |
| Elapsed clock time (s) | 66.015625 | 14.609375 |
| Solver time (s) | 524.95 | 521.34 |
| GMRES iterations | 1,166 | 1,307 |
| Sum of absolute H₂ escape energies (erg) | 6.601e36 | 1.468e36 |
| Reported signed imbalance (erg) | 1.144e37 | 2.538e36 |
| Recomputed signed imbalance (erg) | 4.120e35 | 3.086e35 |
| Recomputed imbalance / absolute line energy | 6.24% | 21.03% |

In the [trial increments](ledger/increments.csv), the last step had
a change of −4.13e32 erg and an imbalance of +1.37e33 erg after the
reduction. See also the [pilot increments](base/increments.csv).
The [whole pilot](base/intervals.csv) and [whole trial](ledger/intervals.csv)
gave signed imbalance divided by escaping line energy of 6.24e−5
and 8.73e−5. A small ratio over the full run hides the local problem.
The trial took 8,861 solver seconds after the first step. Peak resident
size was 5.96 GB including compilation.

The independent calculation promotes extensive products and sums
to 256-bit precision before differencing. It retains the stored
Float64 state, volumes, equation of state, halo potentials and
stage flux and source terms. This isolates loss in the reduction
but cannot recover changes below the resolution of those inputs.
The residual alone cannot distinguish under-resolved state changes
from a defect in the equations. Escaping line energy supplies a
comparison scale, not an attribution to line transfer.

## Reproduce

Use Julia 1.12.6, Python 3.12 and h5dump. Set PILOT and FACE to clean,
instantiated solver checkouts at 601792e and a2b2b48 respectively.
Use the original managed RUN and FACE_RUN directories with their
original basenames, HERE for this directory and OUT for a fresh path.
Run from the analysis checkout.

```sh
set -e
mkdir "$OUT"
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
pilot="$HERE/../../../../../.."
trial="$HERE/../../eddy348"
python3 -B scripts/cloud_prefix.py "$RUN" 377 "$pilot"
python3 -B scripts/cloud_prefix.py "$FACE_RUN" 348 "$trial"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$PILOT" \
  scripts/h2_interval.jl "$OUT/base" "$RUN"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$FACE" \
  scripts/h2_interval.jl "$OUT/ledger" "$FACE_RUN"
python3 -B scripts/cloud_stop.py "$pilot" "$OUT/base" > "$OUT/base/stop.csv"
python3 -B scripts/cloud_stop.py "$trial" "$OUT/ledger" > "$OUT/ledger/stop.csv"
python3 -B scripts/cloud_acoustics.py "$FACE_RUN" 317 348 > "$OUT/acoustics.csv"
python3 -B scripts/cloud_enthalpy.py "$FACE_RUN" 317 348 1 > "$OUT/enthalpy.csv"
python3 -B scripts/cloud_chemistry.py "$FACE_RUN" 317 348 > "$OUT/chemistry.csv"
for file in "$HERE"/*.csv "$HERE"/base/*.csv "$HERE"/ledger/*.csv
do
  cmp "$file" "$OUT/${file#"$HERE"/}"
done
```

The [revised ledger](precision.md) measures these changes using two
Float64 parts and checks all 725 steps against the independent sums.
