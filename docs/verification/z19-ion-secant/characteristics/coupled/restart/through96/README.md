# Run 66 through step 96

This is the [same streaming cloud](../continuation/README.md)
continued from step 40. No controller experiments enter the series.
At step 96 the clock reads 4.34732 Myr, the central temperature is
556.31 K and the central density is 1.6131 × 10⁻¹⁵ g cm⁻³. The central
fraction of hydrogen nuclei bound in H₂ is 0.01482. This is still
a cloud. The discrepancy with ABN02 at the earlier red epoch remains
unresolved. The transport treatment is restricted to thin IR.

Steps 74–96 took [1,505 wall seconds](leg/cost.csv) on one thread
for 248,458 physical years. Cumulative allocation was 37.38 GB.
The recorded process high water mark includes Julia compilation.
There were 514 accepted Newton iterations and 15,072 GMRES iterations
across all attempts. The [controller](leg/restart.csv) counted seven
time-error retries and three stage failures. The [first six steps](../../fluence/retries/README.md)
show how the controller can repeatedly reject a converged solution.
The largest [accepted H₂ closure measure](leg/steps.csv) is 9.63 × 10⁻⁷.

## Why two later steps stalled

Restoring the step [85](checkpoint-85/sha256) and [91](checkpoint-91/sha256)
bundles reproduced the native states at [86](checkpoint-86/sha256)
and [92](checkpoint-92/sha256), both stages and the angular histories
exactly. The [stage audit](newton/stages.csv) attributes linear
iterations to every material solve, including the discarded attempts.
The H₂ cache starts cold in each replay. Ignore timing in these traces.

| Step | Discarded TR | Discarded BDF | Retained GMRES | Failed gas solve | Cauchy corrections in that solve |
|---|---:|---:|---:|---:|---:|
| [86](newton/86/solves.csv) | 340 | 1,176 | 592 | First BDF solve | 22 of 25 |
| [92](newton/92/solves.csv) | 304 | 1,134 | 519 | Second BDF solve | 25 of 25 |

The two failing gas solves met their linear targets on 49/49 and
50/50 calls. Other solves in these attempts did miss linear targets.
In both cases the failing solve reached the limit of 25 nonlinear
iterations. The preceding TR stage used 17 and 12 iterations respectively.
This exceeds the ten-iteration threshold for sharing the previous
stage's matrix. The [guarded recovery](../../../../newton/infrared/recovery/solver/README.md)
idea from `5c940226` cannot remove this cost.

In the [first trace](newton/86/newton.csv), the peak scaled residual
settles near 7.90 × 10⁻⁷ in shell 49 on row 10. This is group 3
radiation energy, the 11.2–13.589935 eV Lyman–Werner interval.
At [92](newton/92/newton.csv) the peak near the end of the failed solve
is instead central gas energy. The dominant starting residual and
the obstacle to reducing it can be different equations.

At each damping factor α compare the actual scaled residual with
(1 − α) times the starting residual, keeping the row scales fixed.
A constrained group 3 energy equation has the largest absolute gap
in 265 of 267 finite [trials at 86](newton/86/trials.csv) and
300 of 300 [at 92](newton/92/trials.csv). Holding a variable fixed
does not hold its equation fixed. The linear solve skips constrained
rows, while the full line search still tests their response to the
other variables. The constrained contribution alone exceeds the
descent threshold on 264 and 225 trials. At 92 the remaining rows
alone pass that threshold in every trial. These observations reproduce
an [earlier failure mode](../../../../newton/README.md). They do not
justify dropping any equation from the convergence test.

The [extra weak-group constraint in 5c940226](wien/README.md) reduces
work in both tests. The LW energy distribution remains sensitive
to the solver rule even at equal physical times.
The [projected correction study](projection/README.md) tests a
different search direction with the same constraints and compares
both approaches with smaller timesteps.

## Explorer and verification

The [binary replay](view/snapshot.json) contains 97 frames.
The 5,393,200 bytes of radial profiles occupy 1,489,661 bytes compressed.
All 4,114,400 decoded profile bytes from the earlier 74 frames are
unchanged. The [audit](checked.csv) reconstructs both angular
intervals at each step. Checking the packed data against the
[Float64 archive](cloud.h5) covers 57,600 radial samples and 384
history values. The maximum normalized shell transport defect is
5.084 × 10⁻¹⁶. The sum of absolute step imbalances after replacing
lab boundary power with ray power is 4.150 × 10⁻⁷ of H₂ escape.

The steps view now separates GMRES iterations in the recorded gas
solves from work outside them for steps 74–82. Those nine steps have
[exact replays](../../fluence/retries/audit/comparison.csv).
Elsewhere these fields are missing. Zero discarded work at 80 and
81 is measured. Replaying 86 and 92 for the Newton analysis did
not populate the separate H₂ stage ledger.

## Reproduction

Use the [parent environment](../README.md#reproduce-the-solve), a
fresh OUT, and the verification checkout. The first commands need
only the versioned data and the pinned Julia project.

```bash
set -eo pipefail
r=docs/verification/z19-ion-secant/characteristics/coupled/restart
n="$r/through96"
z="$r/../fluence/retries"
python3 -B test/test_stream_stage_replay.py
python3 -B test/check_stream_newton.py "$n/leg" "$n/newton" "$OUT/stages.csv"
cmp "$n/newton/stages.csv" "$OUT/stages.csv"
"${j[@]}" scripts/pack_ir_coupled.jl unpack "$n/cloud.h5" "$OUT/read96"
python3 -B test/check_stream_frames.py "$OUT/read96" "$n/view"
python3 -B bin/titan explore "$n/view"
```

With the explorer open set URL to the printed address, then run
the browser checks in a terminal with Playwright and Chromium.

```bash
node test/explorer_ir_stream.cjs "$URL" "$n/checked.csv" "$z/fixed/check/work.csv"
```

To regenerate, use the original first 40 steps, inputs, Y and pin as
in the parent experiment. Replaying existing diagnostics must use the
same source and environment as the original run. The checkpoint SHA
includes file metadata. Recreating the file can change it. The reader
checks the complete loaded state and angular history independently.

```bash
anchor="$OUT/full/checkpoint-40"
"${j[@]}" scripts/cloud_ir_coupled.jl --ray-rows --checkpoints=96 --resume="$anchor" \
    "${inputs[@]}" "$OUT/leg96" 128
cmp "$OUT/leg96/steps.csv" "$n/leg/steps.csv"
python3 -B scripts/stream_series.py "$OUT/full" "$OUT/leg96" "$anchor" 96 "$OUT/through96"
"${j[@]}" scripts/cloud_stream_frames.jl "${inputs[@]}" "$OUT/through96" "$OUT/frames96" 96
cmp "$OUT/frames96/checked.csv" "$n/checked.csv"
"${j[@]}" scripts/pack_ir_coupled.jl pack "$OUT/through96" "$OUT/series96.h5" ray "$pin" 96
h5diff -q "$n/cloud.h5" "$OUT/series96.h5"
python3 -B scripts/pack_stream_frames.py "$OUT/through96" "$OUT/frames96" "$OUT/view96" "$z"
python3 -B test/check_stream_frames.py "$OUT/through96" "$OUT/view96"
"${j[@]}" scripts/cloud_stream_newton.jl "${inputs[@]}" "$OUT/leg96" "$OUT/newton" 86 92
python3 -B test/check_stream_newton.py "$OUT/leg96" "$OUT/newton" "$OUT/replayed.csv"
cmp "$OUT/replayed.csv" "$n/newton/stages.csv"
```
