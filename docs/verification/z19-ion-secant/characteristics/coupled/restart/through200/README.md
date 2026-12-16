# Run 66 through step 200

## Collapse and energy transport

Over [82.31 years](leg/steps.csv) the fraction of central hydrogen
nuclei in H₂ rose from 0.7906 to 0.9715. At [4.351868 Myr](checked.csv)
the central density was 6.520 × 10⁻¹² g cm⁻³ and the temperature
was 1350.38 K. This is still cloud collapse. The maximum sampled IR
depth at 200 was 6.93 × 10⁻⁶. These data cannot validate the
optically thick regime.

At the centre the [net formation rate](chemistry/centre.csv)
reached 79.43 molecules cm⁻³ s⁻¹. The neutral three-body channel
contributed 79.39. In the forward direction H₂ as the third body
contributed 49.94 compared with 23.41 from H and 6.54 from He.
The instantaneous step duration times the net chemical rate divided
by the molecular density was 0.00646 at the centre and reached
[0.0240 in shell 53](chemistry/integrated.csv). The largest value
in the leg was 0.08374 in shell 54 at step 191. The calculation
also transports molecules between shells.

The [central binding power](chemistry/power.csv) fell from 114.97
to 87.36 erg g⁻¹ s⁻¹ as the central gas became mostly molecular.
The central H₂ line loss increased from 127.50 to 149.43 erg g⁻¹ s⁻¹.
At 200 their ratio was 58.47% locally and 78.70% integrated over
the sphere. The equation of state already includes binding energy.
The largest relative discrepancy between the integrated line loss
and the endpoint escape power was 1.41 × 10⁻⁸ over the ten steps.

The sum of [absolute adjusted energy defects](energy/closure.csv)
divided by integrated H₂ escape was 6.46 × 10⁻⁸ in the leg and
7.89 × 10⁻⁷ over the full history. The largest unexplained
remainder in the leg was 3.83 × 10⁻¹² of step escape.

## Lyman–Werner band and computation

The [LW share of absolute H₂ reaction rates](lw/summary.csv) was
1.19 × 10⁻¹⁸ at the centre and peaked at 7.88 × 10⁻⁷ in shell 100.
All 560 new thin faces met the flux bound. Over the whole evolution
20 of 16,205 faces exceeded it and 39 first-face signs disagreed
with the [angular solution](lw/history.csv). None of these sign
disagreements arose in this leg.

The [largest fractional change from LW alone](lw/lw-step.csv) at
step 200 was 1.397 × 10⁻¹⁴ in shell 97. The central value was
7.67 × 10⁻²¹. This uses Δt |R_LW| / n(H₂) with the net rate held
at its endpoint value. All 100 shells had positive H₂. A channel
can dominate a very slow network or have large opposing rates
near equilibrium. Neither this estimate nor its share of the network
measures the error caused by an approximate radiation field.

The explorer link parameter `view=lw-step` selects this diagnostic.
It shows the radial profile and exports time histories of the peak,
its shell, the number of valid shells and the values at the centre
and density maximum. The profile uses the existing binary fields.
The step estimate is undefined for the initial frame or zero H₂.
The independent table uses the same recorded rates with native
checkpoint densities and abundances. The mobile and desktop checks
compare all ten peaks and central values allowing for Float32 logs
and abundances, and require the same peak shell.

The [reference calculation](leg/stages.csv) used 799 Newton and
23,901 GMRES iterations, 28,928 IR calls, 224 H₂ transfers and nine
transfer reuses. There were no rejected attempts. [Step timers](leg/cost.csv)
totalled 2167.13 s with 6.58 GB peak process RSS. The accelerated
[comparison](../through190/interval/README.md) covers the previous
leg and has its own independent checkpoints.

## Restart and replay

The driver repeated step 190 from 189 before loading the original
190 to continue. All ten subsequent native bundles are preserved.
[Separate reads](bundles.csv) checked the first and last. The
[last checkpoint](checkpoint-200/sha256) holds 214 source slabs.
The [view](view) contains 201 frames including the initial state.
The compressed profiles use 3,263,485 bytes for 11,658,000 decoded
bytes. During validation one automated profile export timed out.
Both a diagnostic run and a repeat of the original mobile and desktop
test passed. No timeout or export settings were changed.

## Reproduction

Check the saved archive from the repository root. This needs Python
3.11 or newer, the HDF5 tools, and a Julia environment with HDF5.jl.

```bash
python3 -B test/check_stream_archive.py docs/verification/z19-ion-secant/characteristics/coupled/restart/through200
```

Use the [previous environment and inputs](../through190/README.md#reproduction)
to regenerate the leg. Only two previous native bundles are needed
to replay 190 and advance through 200. Verification of the entire
chronology needs the earlier series. Always use a fresh output root.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
v="$r/through200"
prior="$r/through190"
leg="$OUT/leg200"
seed="$OUT/seed200"
"${j[@]}" scripts/pack_ir_coupled.jl unpack "$prior/cloud.h5" "$seed"
cp -R "$prior"/checkpoint-{189,190} "$seed/"
"${j[@]}" -L scripts/stream_energy_observer.jl scripts/cloud_stream_observe.jl \
    "${inputs[@]}" "$seed" "$leg" 190 200
for table in steps parent-stages stages; do cmp "$leg/$table.csv" "$v/leg/$table.csv"; done
"${j[@]}" test/check_stream_history.jl "$Y" "$pin" "$OUT/schedule.csv" "$OUT/bundles200.csv" \
    "$leg/checkpoint-191" "$leg/checkpoint-200"
```

To repeat the chronological checks use the earlier series and trace
directories from the previous setup. Keep each leg's energy exports
with its own checkpoints, since the digests include file metadata.

```bash
series="$OUT/through200"
python3 -B scripts/stream_series.py "$OUT/through190" "$leg" \
    "$OUT/through190/checkpoint-190" 200 "$series"
"${j[@]}" scripts/cloud_stream_frames.jl "${inputs[@]}" "$series" "$OUT/frames200" 200
cmp "$v/checked.csv" "$OUT/frames200/checked.csv"
"${j[@]}" scripts/pack_ir_coupled.jl pack "$series" "$OUT/series200.h5" ray "$pin" 200
h5diff -q "$v/cloud.h5" "$OUT/series200.h5"
"${j[@]}" scripts/stream_lw.jl "${inputs[@]}" "$series" "$OUT/lw200"
"${j[@]}" scripts/pack_ir_coupled.jl boundary "$OUT/series200.h5" "$OUT/boundary200.csv"
python3 -B test/check_stream_closure.py "$series" "$leg" "$OUT/closure200.csv" \
    --export="$OUT/verified200.json"
stages=("$r/through150/leg/parent-stages.csv" "$r"/through{150,160,170,180,190}/leg/stages.csv "$leg/stages.csv")
powers=("$OUT"/powers{160,170,180,190}.json "$OUT/verified200.json")
python3 -B scripts/pack_stream_frames.py --boundary="$OUT/boundary200.csv" --lw="$OUT/lw200" \
    "${powers[@]/#/--energy=}" "${stages[@]/#/--recorded=}" \
    "$series" "$OUT/frames200" "$OUT/view200" "$z" \
    "$OUT/pair120" "$OUT/newton114" "$OUT/weak" "$OUT/late" "$OUT/newton133"
python3 -B test/check_stream_frames.py "$series" "$OUT/view200" "$OUT/lw200" "$OUT/summary200.csv"
gzip -cn "$OUT/lw200/faces.csv" > "$OUT/faces200.csv.gz"
python3 -B test/check_stream_continuation.py "$series" "$OUT/frames200/checked.csv" \
    "$OUT/faces200.csv.gz" "$OUT/cont200"
python3 -B test/archive_stream_leg.py "$OUT" 200 "$OUT/rebuilt200"
python3 -B test/check_stream_chemistry.py --lw-step "$v" "$v" "$OUT/chem200"
cmp "$v/lw/lw-step.csv" "$OUT/chem200/lw-step.csv"
```

The archive builder selects the steps listed in the finished leg,
regenerates the chemistry and publishes the directory only after
independent reconstruction of nine tables and exports. Existing
destinations are refused. With the regenerated viewer running at
`$URL`, check phone and desktop replay and CSV export.

```bash
node test/explorer_ir_stream.cjs "$URL" "$v/checked.csv" "$z/fixed/check/work.csv" \
    "$OUT/pair120/stages.csv" "$OUT/newton114/stages.csv" "$OUT/weak/stages.csv" \
    "$OUT/late/stages.csv" "$OUT/newton133/stages.csv" "${stages[@]}" \
    --boundary="$OUT/boundary200.csv" --centre="$OUT/cont200/history.csv" \
    "${powers[@]/#/--energy=}" --rates="$OUT/summary200.csv" \
    --chemistry="$OUT/rebuilt200/chemistry/integrated.csv" --lw-step="$OUT/chem200/lw-step.csv"
```
