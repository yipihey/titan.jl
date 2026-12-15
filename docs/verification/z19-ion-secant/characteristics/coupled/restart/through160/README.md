# Run 66 through step 160

After [step 150](../through150/README.md) the stage recorder repeated
the final parent step from checkpoint 149. The stage table, accepted
step, material state, ray digest, HDF5 fields and source history
matched the parent. The continuation loaded checkpoint 150 from the
original run. The [gas experiments](energy/README.md) are separate.

## Cloud and transport

The [last ten steps](leg/steps.csv) advanced 4.85351 × 10⁹ s. At
[160](checked.csv) the central temperature was 735.17 K and the
central density was 1.8441 × 10⁻¹⁴ g cm⁻³. This is a thin-cloud
test of the streamed infrared field. The reported maximum IR depth
at 160 was 9.90 × 10⁻⁸. The calculation has yet to demonstrate
protostar formation.

Across [13,734 thin LW faces](lw/summary.csv), 20 exceeded the flux
bound, all before this leg. The [first face](lw/history.csv) had
six new sign disagreements, bringing the count to 35. At step 160
the measured outward luminosity was 1.090 erg s⁻¹ and the local
equation required 1.816 erg s⁻¹. The early sign failures and local
errors remain visible in the explorer under `?run=run66&view=lw-centre`.

The [energy view](boundary.csv) uses the same direct IR boundary
correction as the [previous leg](../through150/README.md). Between
150 and 160 the absolute signed defects summed to 8.019 × 10⁻⁶
of the total escaped H₂ energy. Step 151 contributed 97.19% of that
sum. The [stage audit](energy/closure152.csv) identifies a gas
equation residual as its main contributor.

## Solver work

The [ten steps](leg/steps.csv) used 434 accepted-attempt Newton
iterations, 16,962 GMRES iterations in all attempts and 21,053
IR calls. There were [75 H₂ transfers and nine cache hits](leg/restart.csv).
The [retained stages](leg/stages.csv) account for 13,710 GMRES
iterations. At 153 and 154 a Newton rejection occurred on each step.
Respectively 1,513 and 1,739 iterations fell outside the retained
stages. There were no time-error retries. At 160 all 2,175 GMRES
iterations belong to the accepted stages. Each needed four material
solves, with 34 Newton iterations in TR and 30 in BDF.

[Step timers](leg/cost.csv) totalled 1,548 s on one thread, excluding
parent replay. Peak process RSS was 6.63 GB. The [packed replay](view)
holds 161 frames including the initial state. Its compressed profile
payload uses 2,592,371 bytes for 9,338,000 bytes of Float32 data.
The scientific restart requires a native checkpoint with angular
history. Use [checkpoint 160](checkpoint-160/sha256) to continue.

The [small optical depth experiment](short-sweep/README.md)
compares a shorter series with this trajectory at every stage and
measures the full solver on steps 151 and 152.

## Inspect the residual by shell

Use `?run=run66&view=energy-h2&step=151` to see the signed ledger.
**Inspect gas by shell** opens the zone with the largest absolute
stage contribution. The direct link is
`?run=run66&view=gas-residual&step=151`. Both stage profiles divide
signed, time-weighted shell work by the same magnitude of whole-step
H₂ escape. These fractions can be negative. They do not measure
fractional temperature errors. The two new Float32 columns added
4,556 compressed bytes to this replay.

Only 151 and 152 have [verified powers](energy/verified.json).
Unmeasured terms stay blank in the CSV, even when the overall
imbalance is known. The packer checks the checkpoint, both clock
words, angular digest, source version, H₂ quadrature, shell sums
and adjusted balance. The [independent audit](energy/README.md)
also checks the underlying HDF5 datasets.

## The next retry

The [step 161 comparison](retry/README.md) measures the cost of the
failed proposal, then tests two full steps from checkpoint 160
against the reference at the same physical time. The LW estimate
reduced both the iteration count and the thin-face flux defect.

## Reproduction

Use the [previous setup](../through150/README.md#reproduction),
including its pinned solver, tables, schedule and single-thread
settings. For the stored archive use an empty output directory.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
v="$r/through160"
prior="$r/through150"
"${j[@]}" scripts/pack_ir_coupled.jl unpack "$v/cloud.h5" "$OUT/read160"
"${j[@]}" scripts/pack_ir_coupled.jl boundary "$v/cloud.h5" "$OUT/boundary160.csv"
cmp "$v/boundary.csv" "$OUT/boundary160.csv"
cp "$v/history/"*.csv "$OUT/read160/"
python3 -B test/check_stream_frames.py "$OUT/read160" "$v/view" "$v/lw" "$OUT/summary160.csv"
cmp "$OUT/summary160.csv" "$v/lw/summary.csv"
python3 -B test/check_stream_continuation.py "$OUT/read160" "$v/checked.csv" \
    "$v/lw/faces.csv.gz" "$OUT/cont160"
cmp "$OUT/cont160/history.csv" "$v/lw/history.csv"
cmp "$OUT/cont160/recovery.csv" "$v/recovery.csv"
```

To repeat the solve, first regenerate the previous native series
and trace directories. The packed analysis archive lacks the full
set of restart bundles. File metadata, timings and throughput can
vary. Keep the existing leg and the new output separate.

```bash
leg="$OUT/leg160"
series="$OUT/through160"
"${j[@]}" scripts/cloud_stream_observe.jl "${inputs[@]}" "$OUT/through150" "$leg" 150 160
for table in steps parent-stages stages; do cmp "$leg/$table.csv" "$v/leg/$table.csv"; done
python3 -B scripts/stream_series.py "$OUT/through150" "$leg" \
    "$OUT/through150/checkpoint-150" 160 "$series"
"${j[@]}" test/check_stream_history.jl "$Y" "$pin" "$OUT/schedule.csv" "$OUT/bundles160.csv" \
    "$leg/checkpoint-151" "$leg/checkpoint-160"
cmp "$v/bundles.csv" "$OUT/bundles160.csv"
"${j[@]}" scripts/cloud_stream_frames.jl "${inputs[@]}" "$series" "$OUT/frames160" 160
cmp "$v/checked.csv" "$OUT/frames160/checked.csv"
"${j[@]}" scripts/pack_ir_coupled.jl pack "$series" "$OUT/series160.h5" ray "$pin" 160
h5diff -q "$v/cloud.h5" "$OUT/series160.h5"
"${j[@]}" scripts/stream_lw.jl "${inputs[@]}" "$series" "$OUT/lw160"
"${j[@]}" scripts/pack_ir_coupled.jl boundary "$OUT/series160.h5" "$OUT/rerun-boundary160.csv"
python3 -B test/check_stream_closure.py "$series" "$v/energy/observer" "$OUT/closure160.csv" \
    "$v/energy/gas" --export="$OUT/powers160.json"
cmp "$v/energy/closure152.csv" "$OUT/closure160.csv"
python3 -B scripts/pack_stream_frames.py --boundary="$OUT/rerun-boundary160.csv" --lw="$OUT/lw160" \
    --energy="$OUT/powers160.json" \
    --recorded="$prior/leg/parent-stages.csv" --recorded="$prior/leg/stages.csv" --recorded="$leg/stages.csv" \
    "$series" "$OUT/frames160" "$OUT/view160" "$z" "$OUT/pair120" "$OUT/newton114" \
    "$OUT/weak" "$OUT/late" "$OUT/newton133"
python3 -B test/check_stream_frames.py "$series" "$OUT/view160" "$OUT/lw160" "$OUT/lw160.csv"
cmp "$v/lw/summary.csv" "$OUT/lw160.csv"
```

With the packed view open at `$URL`, the browser test exercises a
375-pixel mobile viewport and a desktop viewport. It checks every
step, the pinned interval, CSV downloads, missing data and live
progress when the server has a newer checkpoint.

```bash
node test/explorer_ir_stream.cjs "$URL" "$v/checked.csv" "$z/fixed/check/work.csv" \
    "$OUT/pair120/stages.csv" "$OUT/newton114/stages.csv" "$OUT/weak/stages.csv" \
    "$OUT/late/stages.csv" "$OUT/newton133/stages.csv" \
    "$prior/leg/parent-stages.csv" "$prior/leg/stages.csv" "$v/leg/stages.csv" \
    --boundary="$v/boundary.csv" --centre="$v/lw/history.csv" --energy="$v/energy/verified.json"
```
