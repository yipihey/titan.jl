# Run 66 through step 210

## Central H₂ abundance turns over

The [reference calculation](checked.csv) advanced 22.324 years to
4.35189016 Myr. At step 210 the central gas had reached 1,629.25 K
and 8.325 × 10⁻¹¹ g cm⁻³. The maximum recorded IR optical depth
at this endpoint was 9.82 × 10⁻⁵. This is still a collapsing cloud.

| Step | Central T (K) | H nuclei in H₂ (%) | Net H₂ source (cm⁻³ s⁻¹) | Binding power (erg g⁻¹ s⁻¹) | H₂ line loss (erg g⁻¹ s⁻¹) |
|---|---:|---:|---:|---:|---:|
| 205 | 1,499.16 | 99.0817 | +54.42 | +16.42 | 161.04 |
| 206 | 1,526.02 | 99.0764 | −91.03 | −20.99 | 156.10 |
| 210 | 1,629.25 | 98.2467 | −1,763.15 | −152.03 | 146.92 |

The [central rate](chemistry/centre.csv) switches sign in the neutral
three-body channel. At 210, the positive forward terms sum to about
47,195 molecules cm⁻³ s⁻¹, mostly from H₂ acting as the third body.
The reverse rate is larger by about 1,764. The [binding power](chemistry/power.csv)
is the neutral net rate times the dissociation energy. Its negative
sign indicates energy absorbed by dissociation. Titan accounts for
this through the equation of state. Adding it as an explicit source
would count it twice.

At step 206 the net chemical rate was negative in the inner 40 shells.
By step 210 this region included 43 shells out to 1.077 × 10¹⁴ cm.
Over the [whole cloud](chemistry/integrated.csv) net formation still
exceeded destruction by 1.83 × 10⁴⁷ molecules s⁻¹. The tabulated
rates describe instantaneous chemistry. The central abundance change
also includes transport. Resolving the time of reversal requires
refinement between these saved states.

## Lyman–Werner contribution and numerical checks

The [endpoint LW estimate](lw/lw-step.csv) at 210 was 1.26 × 10⁻²¹
at the centre and peaked at 4.42 × 10⁻¹⁵ in shell 97. It uses the
absolute net rate times the step duration divided by the local H₂
number density. The largest [share of absolute H₂ reaction rates](lw/summary.csv)
was 7.88 × 10⁻⁷ in shell 100. All 518 new thin faces satisfied the
flux bound. Earlier [disagreements](lw/history.csv) remain, with 20
of 16,723 faces above the bound and 39 first-face sign discrepancies.

The sum of absolute [adjusted energy defects](energy/closure.csv)
relative to integrated line escape was 4.34 × 10⁻⁸ for this leg
and 7.87 × 10⁻⁷ for the full history. The ten [steps](leg/steps.csv)
took 682 Newton and 18,790 GMRES iterations, 23,075 IR calls,
188 H₂ transfers and nine reuses. There were no retries.
[Step timers](leg/cost.csv) totalled 1,706 s with peak process
RSS of 6.68 GB. The [accelerated replay](../through200/native/README.md)
is separate from these data.

## Restart and explorer

The driver repeated step 200 from 199 before continuing from the
original 200 checkpoint. The [first and last bundles](bundles.csv)
were independently read. The last one retained 234 source slabs.
The [binary archive](view) contains 211 frames in 3,431,462 compressed
profile bytes for 12,238,000 decoded bytes. The ten regenerated
tables and exports matched. Mobile and desktop replay passed,
including the new LW channel diagnostic. The public manifest
matched the archived frames and all 195 retired data routes
returned HTTP 404.

## Reproduction

Check the saved archive from the repository root. This needs Python
3.11 or newer, the HDF5 tools, and a Julia environment with HDF5.jl.

```bash
python3 -B test/check_stream_archive.py docs/verification/z19-ion-secant/characteristics/coupled/restart/through210
```

Use the [previous environment and inputs](../through200/README.md#reproduction)
to regenerate the leg. Only two previous native bundles are needed
to replay 200 and advance through 210. Verification of the entire
chronology needs the earlier series. Always use a fresh output root.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
v="$r/through210"
prior="$r/through200"
leg="$OUT/leg210"
seed="$OUT/seed210"
"${j[@]}" scripts/pack_ir_coupled.jl unpack "$prior/cloud.h5" "$seed"
cp -R "$prior"/checkpoint-{199,200} "$seed/"
"${j[@]}" -L scripts/stream_energy_observer.jl scripts/cloud_stream_observe.jl \
    "${inputs[@]}" "$seed" "$leg" 200 210
for table in steps parent-stages stages; do cmp "$leg/$table.csv" "$v/leg/$table.csv"; done
"${j[@]}" test/check_stream_history.jl "$Y" "$pin" "$OUT/schedule.csv" "$OUT/bundles210.csv" \
    "$leg/checkpoint-201" "$leg/checkpoint-210"
```

To repeat the chronological checks use the earlier series and trace
directories from the previous setup. Keep each leg's energy exports
with its own checkpoints, since the digests include file metadata.

```bash
series="$OUT/through210"
python3 -B scripts/stream_series.py "$OUT/through200" "$leg" \
    "$OUT/through200/checkpoint-200" 210 "$series"
"${j[@]}" scripts/cloud_stream_frames.jl "${inputs[@]}" "$series" "$OUT/frames210" 210
cmp "$v/checked.csv" "$OUT/frames210/checked.csv"
"${j[@]}" scripts/pack_ir_coupled.jl pack "$series" "$OUT/series210.h5" ray "$pin" 210
h5diff -q "$v/cloud.h5" "$OUT/series210.h5"
"${j[@]}" scripts/stream_lw.jl "${inputs[@]}" "$series" "$OUT/lw210"
"${j[@]}" scripts/pack_ir_coupled.jl boundary "$OUT/series210.h5" "$OUT/boundary210.csv"
python3 -B test/check_stream_closure.py "$series" "$leg" "$OUT/closure210.csv" \
    --export="$OUT/verified210.json"
stages=("$r/through150/leg/parent-stages.csv" "$r"/through{150,160,170,180,190,200}/leg/stages.csv "$leg/stages.csv")
powers=("$OUT"/powers{160,170,180,190,200}.json "$OUT/verified210.json")
python3 -B scripts/pack_stream_frames.py --boundary="$OUT/boundary210.csv" --lw="$OUT/lw210" \
    "${powers[@]/#/--energy=}" "${stages[@]/#/--recorded=}" \
    "$series" "$OUT/frames210" "$OUT/view210" "$z" \
    "$OUT/pair120" "$OUT/newton114" "$OUT/weak" "$OUT/late" "$OUT/newton133"
python3 -B test/check_stream_frames.py "$series" "$OUT/view210" "$OUT/lw210" "$OUT/summary210.csv"
gzip -cn "$OUT/lw210/faces.csv" > "$OUT/faces210.csv.gz"
python3 -B test/check_stream_continuation.py "$series" "$OUT/frames210/checked.csv" \
    "$OUT/faces210.csv.gz" "$OUT/cont210"
python3 -B test/archive_stream_leg.py "$OUT" 210 "$OUT/rebuilt210"
python3 -B test/check_stream_chemistry.py --lw-step "$v" "$v" "$OUT/chem210"
cmp "$v/lw/lw-step.csv" "$OUT/chem210/lw-step.csv"
```

The archive builder selects the steps listed in the finished leg,
regenerates the chemistry and publishes the directory only after
independent reconstruction of ten tables and exports. Existing
destinations are refused. With the regenerated viewer running at
`$URL`, check phone and desktop replay and CSV export.

```bash
node test/explorer_ir_stream.cjs "$URL" "$v/checked.csv" "$z/fixed/check/work.csv" \
    "$OUT/pair120/stages.csv" "$OUT/newton114/stages.csv" "$OUT/weak/stages.csv" \
    "$OUT/late/stages.csv" "$OUT/newton133/stages.csv" "${stages[@]}" \
    --boundary="$OUT/boundary210.csv" --centre="$OUT/cont210/history.csv" \
    "${powers[@]/#/--energy=}" --rates="$OUT/summary210.csv" \
    --chemistry="$OUT/rebuilt210/chemistry/integrated.csv" --lw-step="$OUT/chem210/lw-step.csv"
```
