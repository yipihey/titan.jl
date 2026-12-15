# Run 66 at step 110

The [continuation to 120](../through120/README.md) includes an
exact replay of the failed first stage at step 114.

The experimental ABN02 cloud reaches **4.34976 Myr**. Its [central
state](checked.csv) is at 630.34 K and 4.635 × 10⁻¹⁵ g cm⁻³.
The central fraction of hydrogen nuclei bound in H₂ is 0.03539.
The stop at 110 is an output limit. The cloud is far from stellar
evolution. The early [ABN02 temperature mismatch](../continuation/README.md)
and the validity of transport beyond the thin regime remain open.

These [14 steps](leg/steps.csv) follow the [step 96 archive](../through96/README.md)
without a further process restart. They advance 2,433 physical
years in [1,517 wall seconds](leg/cost.csv) on one thread. Work
amounts to 399 accepted Newton iterations, 15,870 GMRES iterations
over all attempts, 80 H₂ transfers and 35.78 GB cumulative allocation.
The maximum of both H₂ closure measures in accepted stages is
2.23 × 10⁻⁸. The [controller log](leg/restart.csv) shows two
stage failures at 99 and one each at 105 and 108. It shows no
time-error rejection. The later stage failures need separate
attribution. The evidence on [86 and 92](../through96/README.md)
does not establish the cause of the later ones.

The original controller, angular history and model were kept
throughout. Neither the [growth trials](../../fluence/retries/README.md)
nor the [radiation constraint](../through96/wien/README.md) feed this
trajectory. The initial 23 durations are prescribed for comparison.

## Restart and explorer

The [restart bundle](checkpoint-110/sha256) holds the native state
and 34 source intervals. The [isolated reader](bundles.csv)
recreates all 51,467 angular pieces and the same angular digest as
the replay of all 220 stages. It needs only 6 intervals at step 96.
Both bundles therefore exercise history that spans multiple stages.
The read check does not establish the path of a future continuation.

The [binary explorer](view/snapshot.json) includes the initial state
and 110 accepted steps. The [Float64 archive](cloud.h5) retains
the recorded fields and stage diagnostics. All 5,393,200 decoded
profile bytes through 96 are unchanged. The new 6,171,600 bytes
compress to 1,719,356. The viewer checks cover 66,000 profile samples
and 440 history values. The maximum normalized shell transport defect
is 6.24 × 10⁻¹⁶. The sum of absolute adjusted step imbalances is
6.575 × 10⁻⁷ of total H₂ escape. The stage counts used for the
accepted and discarded work plots are measured only on steps 74–82.

## Reproduction

Use the [step 96 instructions](../through96/README.md#reproduction)
for the environment, inputs, comparison schedule and original first
40 steps. In a fresh OUT directory, verify the versioned data with

```bash
set -eo pipefail
r=docs/verification/z19-ion-secant/characteristics/coupled/restart
u="$r/through110"
z="$r/../fluence/retries"
"${j[@]}" scripts/pack_ir_coupled.jl unpack "$u/cloud.h5" "$OUT/read110"
python3 -B test/check_stream_frames.py "$OUT/read110" "$u/view"
python3 -B bin/titan explore "$u/view"
```

With URL set to the explorer address, test both browser layouts
and the sparse solver measurements.

```bash
node test/explorer_ir_stream.cjs "$URL" "$u/checked.csv" "$z/fixed/check/work.csv"
```

To repeat the simulation use a new leg starting from step 40.
The verification outputs retain the full precision of both clock words.

```bash
anchor="$OUT/full/checkpoint-40"
"${j[@]}" scripts/cloud_ir_coupled.jl --ray-rows --checkpoints=110 --resume="$anchor" \
    "${inputs[@]}" "$OUT/leg110" 128
cmp <(cat "$r/through96/leg/steps.csv"; tail -n +2 "$u/leg/steps.csv") "$OUT/leg110/steps.csv"
python3 -B scripts/stream_series.py "$OUT/full" "$OUT/leg110" "$anchor" 110 "$OUT/through110"
"${j[@]}" scripts/cloud_stream_frames.jl "${inputs[@]}" "$OUT/through110" "$OUT/frames110" 110
cmp "$OUT/frames110/checked.csv" "$u/checked.csv"
"${j[@]}" test/check_stream_history.jl "$Y" "$pin" "$OUT/schedule.csv" "$OUT/bundles.csv" \
    "$OUT/leg110/checkpoint-96" "$OUT/leg110/checkpoint-110"
cmp "$OUT/bundles.csv" "$u/bundles.csv"
"${j[@]}" scripts/pack_ir_coupled.jl pack "$OUT/through110" "$OUT/series110.h5" ray "$pin" 110
h5diff -q "$u/cloud.h5" "$OUT/series110.h5"
python3 -B scripts/pack_stream_frames.py "$OUT/through110" "$OUT/frames110" "$OUT/view110" "$z"
python3 -B test/check_stream_frames.py "$OUT/through110" "$OUT/view110"
```
