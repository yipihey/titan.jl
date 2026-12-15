# Run 66 through step 120

This is a continuation from the unmodified [step 110
checkpoint](../through110/README.md). At step 120 the experimental
cloud has reached 4.35029 Myr. The [central state](checked.csv) is
at 659.40 K and 7.028 × 10⁻¹⁵ g cm⁻³ with 0.05208 of the hydrogen nuclei
bound in H₂. The calculation still uses thin infrared transport.
The earlier mismatch with ABN02 remains unresolved. The stop at
120 is an output limit.
The [next leg](../through130/README.md) continues to 130 and
checks the proposed growth limit after a Newton rejection.

## Why the durations shrink

The [controller history](leg/restart.csv) shows a stage rejection at
111, 114 and 117. Each retry halves the original proposal. After each
of the first two rejections the next step holds its duration. Two
consecutive growth factors of 1.2 then lead to another rejection.
The ratio of successive post-retry durations is 1.2²/2 = 0.72.
At 120 the larger proposal succeeds. The sequence does not continue
indefinitely. No time-error rejection occurs in these ten steps.
All [accepted error estimates](leg/steps.csv) are below 0.038.

| Step | Accepted duration (yr) | Accepted Newton | GMRES across all attempts | Stage retries |
|---|---:|---:|---:|---:|
| 111 | 67.39 | 38 | 2,687 | 1 |
| 114 | 48.52 | 44 | 3,096 | 1 |
| 117 | 34.93 | 27 | 2,492 | 1 |
| 120 | 50.30 | 36 | 1,168 | 0 |

The [replay](newton/verified.csv) restores the native and angular
checkpoint at 113 and verifies the accepted state, step ledger,
two stage datasets and angular digest at 114 exactly. The [first
stage](newton/stages.csv) costs 1,750 discarded GMRES iterations,
56.5% of the total. Its first gas solve converged in 16 iterations.
The [line field](newton/114/closure.csv) still differed by 7.45 × 10⁻⁵
in thermal units, above the prescribed 10⁻⁶. The next gas solve
used 25 fallback corrections in 25 iterations and failed.

All 50 [linear calls](newton/114/linear.csv) in that failed solve
met their internal targets. In all 300 finite [search trials](newton/114/trials.csv)
the largest departure from ideal Newton contraction was a constrained
Lyman–Werner energy equation. In 200 trials the constrained rows
alone exceeded the search threshold. The largest starting weighted
residual on the final iteration was row 5 in shell 1. These are
different diagnostics. The [earlier failures at 86 and 92](../through96/README.md)
had a similar search problem at the endpoint. Here the failure is
in the first stage, before cross-stage reuse can occur.

The retry accepted two gas solves in each stage for 684 + 662
GMRES iterations. The guarded endpoint retry in `085e20cc` cannot
save the failed first stage. The [projection test](../through96/projection/README.md)
shows the cost and accuracy tradeoff at two earlier times. Neither
change is part of the current trajectory. The cause of the other
two failures in this interval has not been traced.

The [gas energy and time refinement study](energy/README.md)
replays 114 and 115 over the same physical interval. A projected
search cuts linear iterations from 4,110 to 2,251. Against four
subdivisions the difference in H₂ escape rises from 14 to 77 parts
per million. The saved reference continues with the original solver.

## Cost and verification

Ten [advances](leg/cost.csv) on one Julia thread took 1,798 s for
533 physical years. The first advance includes 344.5 s of compilation.
There were 342 accepted Newton iterations, 15,134 GMRES iterations
across all attempts, 57 H₂ transfers and nine cache hits. Cumulative
allocation of 64.01 GB includes 38.09 GB on the first advance. Peak
process RSS was 6.66 GB. These include compiler and workspace
costs. Allocation volume remains high for 100 shells.

The [restart test](bundles.csv) reconstructs the radiation history
from the saved sources at 111 and 120. At 120 there are 54 source
intervals and 90,544 angular pieces. The complete chronological
replay checks the angular digest independently. The [archive](cloud.h5)
stores the recorded profiles and stage quantities. Continue only
from the [restart bundle](checkpoint-120/sha256).

The [Lyman–Werner flux audit](lw/README.md) finds a large local
flux discrepancy on a small set of fully thin faces. The
[binary explorer](view/snapshot.json) identifies compilation
at steps 1, 41 and 111. Sparse work measurements cover 74–82, 86,
92 and 114. All other steps have missing stage counts. The profile
payload including the new band fields compresses from 6,921,200 to
1,990,871 bytes. Before adding the four new radial fields, the prefix
through step 110 is byte-identical before encoding. The viewer audit
checks 72,000 radial samples and 480 history values. The maximum
normalized shell transport defect is 7.19 × 10⁻¹⁶ and the sum of
absolute adjusted step imbalances is 7.416 × 10⁻⁷ of H₂ escape.
Desktop and mobile browser checks cover 121 frames, the sparse
work series and CSV exports.

## Reproduction

Start with the [step 110 procedure](../through110/README.md#reproduction)
and the [input definitions](../through96/README.md#reproduction).
Use the matching replay files for each checkpoint archive. Checkpoint
digests include HDF5 file metadata and can change on regeneration.
Use the original verification checkout and pinned solver environment.

```bash
set -eo pipefail
v="$r/through120"
leg="$OUT/leg120"
trace="$OUT/newton114"
anchor="$OUT/through110/checkpoint-110"
"${j[@]}" scripts/cloud_ir_coupled.jl --ray-rows --checkpoints=120 --resume="$anchor" \
    "${inputs[@]}" "$leg" 128
cmp "$v/leg/steps.csv" "$leg/steps.csv"
"${j[@]}" test/check_stream_history.jl "$Y" "$pin" "$OUT/schedule.csv" "$OUT/bundles120.csv" \
    "$leg/checkpoint-111" "$leg/checkpoint-120"
cmp "$v/bundles.csv" "$OUT/bundles120.csv"
"${j[@]}" scripts/cloud_stream_newton.jl "${inputs[@]}" "$leg" "$trace" 114
python3 -B test/check_stream_newton.py "$leg" "$trace" "$trace/stages.csv"
cmp "$v/newton/stages.csv" "$trace/stages.csv"
series="$OUT/through120"
python3 -B scripts/stream_series.py "$OUT/through110" "$leg" "$anchor" 120 "$series"
"${j[@]}" scripts/cloud_stream_frames.jl "${inputs[@]}" "$series" "$OUT/frames120" 120
cmp "$v/checked.csv" "$OUT/frames120/checked.csv"
"${j[@]}" scripts/pack_ir_coupled.jl pack "$series" "$OUT/series120.h5" ray "$pin" 120
h5diff -q "$v/cloud.h5" "$OUT/series120.h5"
"${j[@]}" scripts/cloud_stream_newton.jl "${inputs[@]}" "$series" "$OUT/pair120" 86 92
python3 -B test/check_stream_newton.py "$series" "$OUT/pair120" "$OUT/pair120/stages.csv"
"${j[@]}" scripts/stream_lw.jl "${inputs[@]}" "$series" "$OUT/lw120"
python3 -B scripts/pack_stream_frames.py --lw="$OUT/lw120" "$series" "$OUT/frames120" "$OUT/view120" \
    "$z" "$OUT/pair120" "$trace"
python3 -B test/check_stream_frames.py "$series" "$OUT/view120" "$OUT/lw120" "$OUT/lw120.csv"
cmp "$OUT/lw120.csv" "$v/lw/summary.csv"
```

The saved data also support offline verification without a simulation.
Open the packed viewer separately with `bin/titan explore` and use
its printed address as URL for the browser checks.

```bash
python3 -B test/test_stream_stage_replay.py
python3 -B test/check_stream_newton.py "$v/leg" "$v/newton" "$OUT/check114.csv"
cmp "$v/newton/stages.csv" "$OUT/check114.csv"
"${j[@]}" scripts/pack_ir_coupled.jl unpack "$v/cloud.h5" "$OUT/read120"
python3 -B test/check_stream_frames.py "$OUT/read120" "$v/view" "$v/lw" "$OUT/test-lw.csv"
cmp "$OUT/test-lw.csv" "$v/lw/summary.csv"
NODE_PATH=$(npm root -g) node test/explorer_ir_stream.cjs "$URL" "$v/checked.csv" \
    "$z/fixed/check/work.csv" "$r/through96/newton/stages.csv" "$v/newton/stages.csv"
```
