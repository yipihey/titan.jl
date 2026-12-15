# Run 66 through step 150

The [previous leg](../through140/README.md) ends at 140. In a fresh
process the [stage recorder](../../../../../../../scripts/cloud_stream_observe.jl)
repeated 140 from checkpoint 139. It required the step record, native
state, HDF5 datasets, radiation digest and source history to match
exactly. Steps 141–150 used the original checkpoint 140. No solver
trial contributes any state to this trajectory.

## Cloud and radiation

Over 102.23 yr the central gas density rose from 1.233 × 10⁻¹⁴
to 1.429 × 10⁻¹⁴ g cm⁻³. At 4.35090 Myr the [innermost shell](checked.csv)
is at 713.73 K and 10.22% of its hydrogen nuclei are in H₂, up
from 8.89%. The last step spans 13.92 yr or 2.50% of the local
gas free-fall estimate of 557 yr. These are fixed-volume data from
the thin infrared experiment. The free-fall estimate uses the
central gas density alone. This calculation is still in collapse.

The profile audit reconstructed 90,000 infrared samples and 600
history entries, with a maximum normalized shell defect of
7.19 × 10⁻¹⁶. The sum of absolute adjusted step imbalances through
150 divided by integrated H₂ escape was 7.98 × 10⁻⁷. Both
[restart checks](bundles.csv) reproduced the angular field.
The [final checkpoint](checkpoint-150/sha256) retains 114 source
intervals. Archive unpacking and the independent frame audit
reproduced the same results.

Use `?run=run66&view=energy-h2` to inspect the signed step imbalance
divided by the magnitude of H₂ escape. The [boundary table](boundary.csv)
retains both stage contributions. For each stage take its integration
length (light speed times the quadrature interval) times the difference
between ray and lab powers divided by light speed. Add both corrections
to the standard signed ledger. Only the direct ray expression appears
in the solved energy row. The correction changes the accounting,
never the solution. The viewer also exports the unadjusted ledger and
the boundary correction separately. Pinning 140 and selecting 150
gives a sum of absolute adjusted imbalances equal to 2.155 × 10⁻⁷
of H₂ escape over these ten steps. The largest absolute imbalance
in this interval occurred at 142.

**Local LW accuracy remains unresolved.** None of the 690 new
[thin faces](lw/summary.csv) exceeded the flux bound. Across all
13,053 samples the original 20 failures persist. At the first
shell's outer edge five new [sign disagreements](lw/history.csv)
bring the total to 29. At 150 the measured power was +0.774 erg s⁻¹
and the angular equation required −47.46 erg s⁻¹. These are small
absolute powers. To inspect both, use `?run=run66&view=lw-centre&step=150`.
The [BDF experiment](../through140/endpoint/README.md) evaluates
a possible remedy on a separate path.
The [second BDF trial](endpoint/README.md) starts at checkpoint 140
and directly tests the next retry.

## Where computation went

The [ten accepted steps](leg/steps.csv) used 440 Newton iterations
on accepted attempts, 19,323 GMRES iterations across all attempts,
24,397 IR sweeps requested and 65 H₂ transfers excluding nine cache
hits. The [retained stages](leg/stages.csv) account for 13,896 GMRES
iterations. The remaining 5,427 (28.1%) occurred at the three steps
with Newton retries. These counts include any internal work outside
retained stages. They cannot by themselves identify which solve failed.

| Step | Newton retries | GMRES across attempts | Outside retained stages |
|---|---:|---:|---:|
| 141 | 1 | 3,471 | 1,714 |
| 143 | 2 | 3,546 | 2,183 |
| 144 | 1 | 2,800 | 1,530 |

The maximum accepted time error divided by tolerance was 0.01076.
There were no time-error retries. Following two Newton retries at
143, holding the accepted duration still led to another retry at
144. The [recovery screen](recovery.csv) lists the alternative
proposal in `5c940226` without assuming it would converge. The
[direct replay](growth/README.md) follows that proposal to the
original step 148 clock.

[Step timers](leg/cost.csv) sum to 1,692 s, excluding startup and
the independent replay of 140. Cumulative allocation was 39.05 GB,
peak process RSS 6.46 GB. The latter includes Julia compilation
and runtime memory. This single-thread run shared the machine.
The [viewer](view/snapshot.json) stores 8,637,200 raw profile bytes
in 2,436,675 compressed bytes. In Steps, pin 140 and select 150
to reproduce the totals. The replayed parent is excluded.

## Reproduction

Use the [previous setup](../through140/README.md#reproduction),
including its pinned solver, tables, schedule and single-thread
settings. For the stored archive use an empty output directory.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
v="$r/through150"
"${j[@]}" scripts/pack_ir_coupled.jl unpack "$v/cloud.h5" "$OUT/read150"
"${j[@]}" scripts/pack_ir_coupled.jl boundary "$v/cloud.h5" "$OUT/boundary150.csv"
cmp "$v/boundary.csv" "$OUT/boundary150.csv"
cp "$v/history/"*.csv "$OUT/read150/"
python3 -B test/check_stream_frames.py "$OUT/read150" "$v/view" "$v/lw" "$OUT/summary150.csv"
cmp "$OUT/summary150.csv" "$v/lw/summary.csv"
python3 -B test/check_stream_continuation.py "$OUT/read150" "$v/checked.csv" \
    "$v/lw/faces.csv.gz" "$OUT/cont150"
cmp "$OUT/cont150/history.csv" "$v/lw/history.csv"
cmp "$OUT/cont150/recovery.csv" "$v/recovery.csv"
```

To repeat the solve, first regenerate the previous native series
and trace directories. The packed analysis archive lacks the full
set of restart bundles. File metadata, timings and throughput can
vary. Keep the existing leg and the new output separate.

```bash
leg="$OUT/leg150"
series="$OUT/through150"
"${j[@]}" scripts/cloud_stream_observe.jl "${inputs[@]}" "$OUT/through140" "$leg" 140 150
for table in steps parent-stages stages; do cmp "$leg/$table.csv" "$v/leg/$table.csv"; done
python3 -B scripts/stream_series.py "$OUT/through140" "$leg" \
    "$OUT/through140/checkpoint-140" 150 "$series"
"${j[@]}" test/check_stream_history.jl "$Y" "$pin" "$OUT/schedule.csv" "$OUT/bundles150.csv" \
    "$leg/checkpoint-141" "$leg/checkpoint-150"
cmp "$v/bundles.csv" "$OUT/bundles150.csv"
"${j[@]}" scripts/cloud_stream_frames.jl "${inputs[@]}" "$series" "$OUT/frames150" 150
cmp "$v/checked.csv" "$OUT/frames150/checked.csv"
"${j[@]}" scripts/pack_ir_coupled.jl pack "$series" "$OUT/series150.h5" ray "$pin" 150
h5diff -q "$v/cloud.h5" "$OUT/series150.h5"
"${j[@]}" scripts/stream_lw.jl "${inputs[@]}" "$series" "$OUT/lw150"
"${j[@]}" scripts/pack_ir_coupled.jl boundary "$OUT/series150.h5" "$OUT/rerun-boundary150.csv"
python3 -B scripts/pack_stream_frames.py --boundary="$OUT/rerun-boundary150.csv" --lw="$OUT/lw150" \
    --recorded="$leg/parent-stages.csv" --recorded="$leg/stages.csv" \
    "$series" "$OUT/frames150" "$OUT/view150" "$z" "$OUT/pair120" "$OUT/newton114" \
    "$OUT/weak" "$OUT/late" "$OUT/newton133"
python3 -B test/check_stream_frames.py "$series" "$OUT/view150" "$OUT/lw150" "$OUT/lw150.csv"
cmp "$v/lw/summary.csv" "$OUT/lw150.csv"
```

With the packed view open at `$URL`, the browser test exercises a
375-pixel mobile viewport and a desktop viewport. It checks every
step, the pinned interval, CSV downloads, missing data and live
progress when the server has a newer checkpoint.

```bash
node test/explorer_ir_stream.cjs "$URL" "$v/checked.csv" "$z/fixed/check/work.csv" \
    "$OUT/pair120/stages.csv" "$OUT/newton114/stages.csv" "$OUT/weak/stages.csv" \
    "$OUT/late/stages.csv" "$OUT/newton133/stages.csv" \
    "$v/leg/parent-stages.csv" "$v/leg/stages.csv" \
    --boundary="$v/boundary.csv" --centre="$v/lw/history.csv"
```
