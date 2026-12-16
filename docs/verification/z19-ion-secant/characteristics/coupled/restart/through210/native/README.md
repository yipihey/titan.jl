# A warm LW solver comparison through step 210

The trial repeats the [one-step experiment](../../through200/native/README.md)
and continues with its own adaptive controller. All eleven steps from
200 through 210 matched both clock words and the accepted durations.
The trial started from the original checkpoint at 199. It never
overwrote a reference state. There were no retries.

## Work at equal physical time

The [timing comparison](timing.csv) excludes the cold replay of 200.
Steps 201–210 cover 704,491,552.71 s or 22.324 years. The step timers
include the experimental diagnostics. Compilation inside the ten
timers was zero for both processes. Timings are single observations on
a shared machine, with one Julia thread and one BLAS thread per run.

| Quantity | Original | Native experiment |
|---|---:|---:|
| Elapsed time (s) | 1,706.07 | 1,173.36 |
| Newton iterations | 682 | 633 |
| GMRES iterations | 18,790 | 2,648 |
| IR transport calls | 23,075 | 12,930 |
| H₂ transfers | 188 | 187 |
| Total allocations (GB) | 39.87 | 54.76 |
| Peak process RSS (GB) | 6.68 | 6.82 |

The elapsed time fell 31.2% while cumulative allocations increased
37.3%. RSS includes compilation and diagnostic data. No memory
improvement is established. The original solver used the pinned
project at `7dafa1ed`. The experiment used `436ed0f4` and the
process-local cloud driver. The accelerated path remains experimental.

## How many corrections could be saved?

The [block counts](block-counts.csv) cover exactly the warmed steps.
One local linear solve estimates a correction at every test, including
the last test that applies no update. There were 99 such solves before
the BDF gas predictions, 334 after the gas predictions in both stages
and 177 after the joint Newton solves. These are separate from GMRES.

Only eight of the 610 local solves arose from applying more than
one correction per block. Skipping those updates and their subsequent
tests could remove 1.31% of this work by count if the rest of the
path stayed identical. This is not a measured time saving. A different
predictor can change subsequent joint work, the timestep and the
number of retries. All 177 final tests passed without additional
updates here. The [irradiated case](../pulse/README.md) needed another
correction. Retain those checks.

## Accuracy

All [198 joint solves](trial/verification.csv) took one joint Newton
iteration after prediction and correction. All 573 [thin face checks](audit/band.csv)
passed. The maximum scaled flux discrepancy was 8.14 × 10⁻¹⁶ or less.
Over [all 11 endpoints](compare.csv) the maximum temperature difference
was 1.50 × 10⁻⁹ K and the maximum H₂ fraction difference was
1.47 × 10⁻¹³. The largest difference in LW energy was 9.52 × 10⁻⁵
of the reference peak at that time. Gas agreement alone cannot
establish radiation accuracy. The [integrated H₂ escape](audit/matched.csv)
difference over all eleven steps was 1.61 × 10⁻¹⁴ in relative terms.
These differences are much smaller than the observed gas and escape
changes under [timestep refinement](../refinement/README.md).

The first checkpoint reproduces every decoded material and angular
value of the standalone test. The longer trial records an extra
source digest and stop step. Its first bundle is 108 bytes larger.
Each file size and SHA-256 is verified against its own record.

## Reproduction

Use the [parent setup](../README.md#reproduction) with the same LW
project and Manifest as in the single-step test. Prepare the original
profiles and checkpoints as follows. Run the checks in a fresh folder.

```bash
export PYTHONPATH=test:scripts
v="$r/through210"
d="$v/native"
a="$OUT/reference"
single="$r/through200/native/trial"
"${j[@]}" scripts/pack_ir_coupled.jl unpack "$v/cloud.h5" "$a"
cp "$v/history/"{restart,cost}.csv "$a/"
cp -R "$r/through200"/checkpoint-{199,200} "$v"/checkpoint-2{01,02,03,04,05,06,07,08,09,10} "$a/"
python3 -B test/check_lw_timing.py "$a" "$d/trial" "$OUT/timing.csv" "$OUT/block-counts.csv"
cmp "$OUT/timing.csv" "$d/timing.csv"
cmp "$OUT/block-counts.csv" "$d/block-counts.csv"
python3 -B test/check_lw_native.py "$Y/config.toml" "$a" "$d/trial" "$OUT/compare.csv"
cmp "$OUT/compare.csv" "$d/compare.csv"
"${j[@]}" test/check_lw_native.jl "${inputs[@]}" "$a" "$LW" "$d/trial" "$OUT/audit" 200 210 "$single"
diff -r "$d/audit" "$OUT/audit"
```

To repeat the integration, use one thread per numerical library and
the original input and schedule files. Wall time and allocations vary.

```bash
julia --project="$LW" --startup-file=no --compiled-modules=existing -t1 -O2 \
    -L scripts/native_lw_window.jl scripts/cloud_lw_native.jl \
    "${inputs[@]}" "$r/through200" "$OUT/trial" 200 210
cmp "$d/trial/steps.csv" "$OUT/trial/steps.csv"
```
