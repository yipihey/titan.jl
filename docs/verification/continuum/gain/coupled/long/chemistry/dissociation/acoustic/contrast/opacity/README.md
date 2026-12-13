# Central heating with the face opacity

The [coupled trial](../../README.md#coupled-comparison-protocol) at
a2b2b48 uses 100 shells with spectral H₂ transfer. All [initial
fields](initial.csv) checked against pilot 601792e agree, including
the 6,300 level populations and each group flux. The Planck weights
also changed in this revision. The trajectories have different clocks.
This is a check for recurrence of the heating problem, not an estimate
of the isolated opacity effect. The [history](../eddy348/solver.csv)
ends at step 348 and 136832387158883.22 s, short of the target
136853835481474.06 s. The [numerical stop](stop/README.md) came
when the proposed step was too small to advance the clock.

| Step | Central T (K) | Central ρ (g cm⁻³) | Δt (s) | Δt / crossing | Convective heating (erg g⁻¹ s⁻¹) | H₂ line loss (erg g⁻¹ s⁻¹) |
|---:|---:|---:|---:|---:|---:|---:|
| 289 | 3,336 | 1.917e−15 | 8.89e6 | 2,601 | 426 | 0.930 |
| 299 | 3,900 | 1.642e−15 | 3.30e5 | 104 | 6.87e4 | 0.0995 |
| 309 | 4,715 | 1.368e−15 | 1,936 | 0.674 | 8.41e6 | 0.0166 |
| 316 | 5,982 | 1.260e−15 | 99.27 | 0.0389 | 4.82e8 | 0.0112 |

The [central shell](cloud_acoustics.csv) heats as its density falls.
In the [later interval](fast/cloud_acoustics.csv), step 309 is the first
to last less than the shell sound crossing time. At 316 the backward
logarithmic temperature rate times that crossing time is 1.33. The
pressure acceleration at the first interior face is +77.63 cm s⁻²,
compared with gravity −7.36e−13, viscosity −9.80 and advection −1.35.
The net endpoint acceleration is +66.48 cm s⁻². The momentum increment
divided by final dual mass and duration gives +52.98 cm s⁻². These
sample different times within a rapidly changing step.

At 316 the first interior face carries an [inward heat flux](fast/enthalpy.csv)
of 422.81 erg cm⁻² s⁻¹ at a turbulent speed of 21.17 cm s⁻¹. The implied
F/w is −19.97 erg cm⁻³. Its magnitude is 7.89 million times the local
evolved radiation energy density and 35,524 times the mean ρ k T / m_H.
See the [reconstruction](../early/README.md) for rounding bounds. These
ratios diagnose a problem with interpreting the parcel heat transport.
They supply no limiter. Face opacity alone cannot be assumed to resolve
the hot, expanding centre. This is not evidence of protostar formation.

## Instantaneous H₂ balance

At all 11 endpoints in [steps 289–299](balance.csv), outgoing gas carries
the same abundance as the central shell. Its removal changes the mass
but contributes zero to dx/dt for x = 2 n(H₂)/n_H. Mixing compensates
95.59–99.70% of the net chemical loss. At 299 the two contributions
are +6.0831e−11 and −6.3640e−11 s⁻¹. The duration times the absolute
[chemical rate](cloud_chemistry.csv) divided by x is 11.23. Including
mixing reduces the corresponding value to 0.496. Neither endpoint
estimate integrates the stage equations. By 316 [net chemistry](fast/cloud_chemistry.csv)
has changed sign. The earlier cancellation should not be extrapolated.

The replay reads the actual face opacity on this revision and the
arithmetic pair on the archived solver. The three archived samples at
pilot step 324 (shells 1, 2 and 40) were unchanged. At the original
optimization level the populations and ten Float32 profiles across
100 shells matched exactly at every endpoint from 289 through 299.
The [first face](convection.csv) gives the full precision rates. The
[reconstructed heat flux](enthalpy.csv) and chemical rate agree with
replay within their export rounding allowances. The live explorer
also reproduced 317 frames through 316, including 15,723,200 profile
bytes, from the managed run.

With -O0 the exact population check failed at 299. A [separate
measurement](populations.txt) finds two of 6,300 entries differ by
one Float64 spacing, at most 4.14e−25 absolute. At 298 all agree.
Steps 289–298 gave identical convection tables under both settings.
Keep the original runtime and exact replay requirement.

## Reproduce

Use the analysis checkout, Julia 1.12.6, Python 3.12 and h5dump.
Set HERE to this directory, FACE to the clean a2b2b48 checkout,
RUN to the pilot, FACE_RUN to the trial and TABLES to the original
line data. Set OUT to a fresh path. The last two commands quantify
the effect of changing optimization without writing to the simulation.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
mkdir "$OUT" "$OUT/fast"
python3 -B scripts/cloud_prefix.py "$FACE_RUN" 348 "$HERE/../eddy348"
python3 -B scripts/compare_cloud_states.py "$RUN/ck/ck_000000000.h5" \
  "$FACE_RUN/ck/ck_000000000.h5" > "$OUT/initial.csv"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$FACE" \
  scripts/cloud_convection.jl "$TABLES" "$OUT/all" "$FACE_RUN" {289..299}
awk -F, 'NR==1 || $2==1' "$OUT/all/convection.csv" > "$OUT/convection.csv"
python3 -B scripts/cloud_central_h2.py "$FACE_RUN" "$OUT/convection.csv" > "$OUT/balance.csv"
for interval in "289 299 ." "300 316 fast"
do
  read -r first last subdir <<< "$interval"
  for script in cloud_acoustics cloud_chemistry
  do
    python3 -B "scripts/$script.py" "$FACE_RUN" "$first" "$last" > "$OUT/$subdir/$script.csv"
  done
  python3 -B scripts/cloud_enthalpy.py "$FACE_RUN" "$first" "$last" 1 > "$OUT/$subdir/enthalpy.csv"
done
python3 -B test/check_central_replay.py "$OUT" 289 299
for file in "$HERE"/*.csv "$HERE"/fast/*.csv
do
  cmp "$file" "$OUT/${file#"$HERE"/}"
done
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$FACE" \
  scripts/check_cloud_populations.jl "$TABLES" "$FACE_RUN" "$HERE/../eddy348/prefix.sha256" \
  298 299 > "$OUT/populations.txt"
cmp "$HERE/populations.txt" "$OUT/populations.txt"
```
