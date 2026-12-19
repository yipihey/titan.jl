# Atomic line precision on four rejected proposals

Across four Run 102 replays the integrated precision option reduced
GMRES iterations from **1,294 to 719** (44.4%). All four proposals
still failed the time accuracy test for the same variables at the
same locations. The accepted attempts needed just two gas solves per
stage, down from three to six. The total number of H₂ transfer
requests stayed at 48.

[Work](cost.csv) · [Energy](physics.csv) · [Profile changes](changes.csv) ·
[Resource use](timing.csv) · [Trial states and tables](candidate.tar.xz) ·
[Checksums](checksums.sha256)

| Step | First limit | Total GMRES, original → trial | Discarded GMRES | Accepted gas calls |
|---|---|---:|---:|---:|
| 1762 | Velocity at face 29 | 404 → 187 | 280 → 101 | 9 → 4 |
| 1763 | Velocity at face 28 | 257 → 175 | 128 → 86 | 10 → 4 |
| 1770 | H₂ in shell 26 | 387 → 179 | 254 → 87 | 9 → 4 |
| 1771 | H₂ in shell 26 | 246 → 178 | 115 → 94 | 10 → 4 |

The solver accepted all 64 local correction attempts across the four
free trials. Newton iterations on accepted attempts fell from 67 to 45.
The GMRES savings on discarded attempts alone were 409 iterations.
The accepted attempts saved another 166. The sample deliberately
selects unusually expensive retries. A continuous benchmark including
ordinary steps is needed to estimate savings over an accretion history.

## State and energy at matched times

Steps 1762, 1763 and 1770 reached exactly the original times. Step
1771 advanced 75.42 ns farther on its free retry. The high words of
the timestamps agree. Comparing the low words detects the difference.
The separate capped replay used for the state comparison took 85
GMRES iterations with no retry. The cost table retains all 178
iterations of the free trial.

* Maximum fractional changes across shells were 1.62 × 10⁻¹³ or less
  in temperature and 1.14 × 10⁻¹⁵ or less in density. The largest
  absolute change in the fraction of hydrogen nuclei in H₂ was
  6.33 × 10⁻¹⁵. The maximum relative change in escaped H₂ energy
  was 1.86 × 10⁻¹⁴ or less.
* The sum of absolute radiation equation residuals in erg fell by
  factors of 132,000–283,300. The sum takes the absolute value of
  each weighted stage contribution separately across groups and
  shells. The peak column divides each shell sum by that shell's
  final radiation energy and takes the maximum. The largest peak
  fell from 0.0838 to 8.35 × 10⁻⁷.
* The signed whole-system energy imbalance is a separate measure.
  Its magnitude fell on three steps and **rose** from 2.05 × 10³⁴
  to 2.74 × 10³⁴ erg on step 1771. Small equation residuals by
  themselves cannot establish conservation or physical accuracy.

The two warm H₂-limited steps took 264.9 s in the instrumented
control and 149.6 s in the trial. Cumulative allocations were
3.91 and 1.70 GB respectively. Process peak resident sizes including
compilation were 6.55 and 6.72 GB. The first step included compilation
and brief pauses. Step 1763 also had a brief pause in the trial.
The two solvers used different diagnostic observers and shared the
machine with other activity. Treat timings as indicative. Iteration
counts are the more reproducible comparison.

## Method and replay

The [original retry audit](../README.md) identifies the gas checks that
caused repeated solves. Here each trial starts independently from the
same preceding checkpoint with empty transfer caches. It changes only
`solver.compensated_atomic_lines` in the configuration. The option
combines more precise atomic emission and absorption with a guarded
local thermal correction. This comparison measures their joint effect.

The free trial uses the original first proposal as the cap. It lets
the solver decide whether to retry and by how much. If its endpoint
differs, the script also starts over with a cap at the original accepted
duration. Only equal two-part clocks and identical grids qualify for
state comparisons. The cost table always uses the free trial, including
discarded work. Transfer requests count cache hits as well as evaluations.

Use Python 3.12 and HDF5 command-line tools from the verification
checkout. The input states and control traces are shared with the
parent study. The trial archive includes endpoint checkpoints, the
13 estimator maxima on each attempt, both accepted H₂ stages and
energy and work records.

```sh
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/controller/retries/precision
w=$(mktemp -d)
(cd "$d/.." && shasum -a 256 -c checksums.sha256)
(cd "$d" && shasum -a 256 -c checksums.sha256)
for f in "$d/../source.tar.xz" "$d/../traces.tar.xz" "$d/candidate.tar.xz"
do
  tar -xJf "$f" -C "$w"
done
export PYTHONPATH=scripts:test
python3 -B test/check_formation_line_cost.py \
  "$w/extended" "$w/traces" "$w/candidate" "$w/out"
for f in cost physics changes
do
  cmp "$w/out/$f.csv" "$d/$f.csv"
done
```

For a fresh trial set `$P` to a separate solver checkout at
`7c9555731060fcfd8f68859959f830eacdd18114`. Use the archived
Manifest.toml, Julia 1.12.6 and the original molecular tables at
`$LIT`. Run from the verification checkout after extracting the data
above. The [original replay](../README.md#reproduce) uses
`b5830409d6b7bbd651134ec692a7624db3da94f2`.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
julia --project="$P" --startup-file=no --compiled-modules=existing -t1 \
  test/formation_line_cost.jl "$LIT" "$w/extended" "$w/fresh" 1762 1763 1770 1771
python3 -B test/check_formation_line_cost.py \
  "$w/extended" "$w/traces" "$w/fresh" "$w/rechecked"
for f in cost physics changes
do
  cmp "$w/rechecked/$f.csv" "$d/$f.csv"
done
```
