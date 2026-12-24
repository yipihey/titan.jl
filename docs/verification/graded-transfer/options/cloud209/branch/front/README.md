# Run 110 at the shell 60 dissociation front

[Worker counters](allocations.csv) include retries. In these [windows](windows.csv)
the physical progress rate fell by a factor of 4.61 while wall time
per step rose by 12%. Run 108 ended at step 717. The later windows
cannot establish a speedup against that solver.

| Steps | Simulated s per wall s | Wall s per step | MB allocated per step | GC share |
|---|---:|---:|---:|---:|
| 695–717 | 10.29 | 65.62 | 767 | 0.116% |
| 718–754 | 4.80 | 68.29 | 862 | 0.125% |
| 755–776 | 2.23 | 73.54 | 912 | 0.135% |

Peak worker RSS stayed at 3.527 GB. Allocation totals count repeated
use over a step. The GC time alone cannot explain the slowdown.
Shell 60 H₂ controlled all 22 accepted [estimates](peaks.csv) in the
last window and one rejected attempt at 755. There were 93 transfers
in that window and no Newton failures.

## How much does the controller resolve?

At step 769 the controller measured 0.704 against a limit of 1.2.
For shifted abundances a, b, c at the initial, TR and final times,
let g = 2 − √2 and l = (1−g)a + gc. Before taking the absolute
value, split the curvature into (1−g) log a + g log c − log l
and log(l/b). Scale both by weight/(3g rtol). Even a linear path
in abundance contributes −0.089 from the log transformation. The
TR departure contributes +0.793. Their partial cancellation lowers
the score here. Replacing the log by a linearized variable would
not necessarily save work.

All paths started at checkpoint 768 and reached the **same two-part
clock** after 140.87089174686056 s. The one-step solution reproduced
the complete archived checkpoint. No attempt was rejected. The first
[replay timing](cost.csv) includes compilation. See [substeps](substeps.csv)
and [endpoints](resolution.csv) for individual records.

| Steps | Maximum controller score | Change in T at shell 60 (K) | Change in H₂ at shell 60 | Largest absolute H₂ change | Signed energy imbalance (erg) |
|---|---:|---:|---:|---:|---:|
| 1 | 0.704 | — | — | — | +3.70e34 |
| 2 | 0.177 | +0.005995 | −4.49e−8 | 2.61e−7 | −4.42e34 |
| 4 | 0.0446 | +0.002191 | −1.67e−8 | 9.23e−8 | +1.59e35 |

[Changes](changes.csv) are finer minus previous at fixed shell.
Worst values are signed at the largest absolute change. Temperature
uses K, density g/cm³ and chemical components 1, 2, 5 and 6 are H⁺,
H₂, D⁺ and HD fractions. The largest H₂ change occurs in shell 61
on both halvings. It shrinks by a factor of 2.83. The controller
score shrinks faster. It describes curvature and does not directly
measure endpoint error. The signed energy imbalance changes sign
and grows in magnitude. Its absolute ratio to integrated flux work
rises from 1.10e−4 to 4.73e−4. The [earlier storage audit](../README.md)
concerns other steps. The cause here has not been established.
This local check does not justify loosening tolerances or predict
accumulated trajectory error.

## Reproduce

Use the pinned [Run 110 inputs](../README.md), solver checkout
f441d875, Julia 1.12.6 and a fresh output directory. Run 107 lent
its core during step 1173. Exclude that step from worker timings.

```sh
export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1
d=docs/verification/graded-transfer/options/cloud209/branch/front
(cd "$B" && shasum -a 256 -c -) < "$d/inputs.sha256"
python3 -B scripts/allocation_windows.py "$B" "$d/allocations.csv" 695-717 718-754 755-776
julia --project="$qt" --startup-file=no --compiled-modules=existing -t1 scripts/refine_cloud_step.jl "$LIT" "$B" "$out" 769 1 2 4
h5diff -q "$B/ck/ck_000000769.h5" "$out/bins-1.h5"
python3 -B scripts/refinement_cost.py "$B" "$out"
python3 -B scripts/graded_front_error.py "$B" "$out" | cmp - "$d/changes.csv"
python3 -B -m unittest test.test_graded_front_error
```
