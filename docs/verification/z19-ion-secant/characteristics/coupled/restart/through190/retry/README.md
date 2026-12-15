# Full proposal at step 181

The [original checkpoint](../../through180/checkpoint-180/sha256)
proposed 1.0812245423826058 × 10⁹ s. Run 66 failed Newton on
that proposal. It reached the target in two halves, 181 and 182.
The independent [LW predictor](../../through180/interval/README.md)
took the full proposal with the original joint criteria and
an embedded estimate of 0.414 of tolerance. The extra angular
preconditioner was absent in this comparison.

| Measurement | Run 66 | Partitioned LW |
|---|---:|---:|
| Accepted steps | 2 | 1 |
| Newton retries | 1 | 0 |
| Newton iterations in accepted attempts | 128 | 47 |
| All GMRES iterations | 6,854 | 599 |
| IR calls | 8,321 | 1,381 |
| H₂ transfers | 36 | 16 |
| Step timers (s) | 602.40 | 526.11 |
| Compilation within timers (s) | 0 | 403.55 |

The [trial](work.csv) used 95 GMRES iterations to predict material
conditions and 504 to check all equations after the LW solve.
The reference spent 2,747 iterations on the retry alone.
The largest [unshielded direct loss exposure difference](held.csv)
from the temporary LW hold was 1.49 × 10⁻⁹ or less at frozen
conditions. No weak-field threshold was used.

At [identical physical time](audit/checked.csv), the [largest
profile differences](audit/matched.csv) were 0.06580 K,
0.06440% in density and 0.0002975 in the H₂ nuclei fraction.
Integrated H₂ escape was 0.05141% greater in the trial.
The absolute energy defect relative to escape was 2.19 × 10⁻⁸
versus 4.66 × 10⁻⁸ for Run 66 after IR boundary correction.
Different time grids mean that this comparison includes time
discretization. See the [previous time refinement](../../through180/refinement/README.md)
for a same-step solver comparison.

## Reproduction

Use the [parent setup](../README.md#reproduction) with the original
inputs. In a new output directory unpack the reference data and copy
the native checkpoints. Verify the archived trial as follows.

```bash
d="$v/retry"
series="$OUT/read190"
"${j[@]}" scripts/pack_ir_coupled.jl unpack "$v/cloud.h5" "$series"
cp "$v/history/"*.csv "$series/"
cp -R "$prior/checkpoint-180" "$v"/checkpoint-{181,182} "$series/"
export PYTHONPATH=test:scripts
python3 -B test/check_lw_endpoint.py - "$d/control" "$OUT/updates.csv"
python3 -B test/check_lw_exposure.py --held "$Y/config.toml" "$OUT/held.csv" "$d/control"
python3 -B test/check_lw_partition.py --work "$d/control" "$OUT/work.csv"
for name in updates held work; do cmp "$d/$name.csv" "$OUT/$name.csv"; done
"${j[@]}" test/check_stream_window.jl "${inputs[@]}" "$series" "$d/control" "$OUT/checked" partition 182
diff -r "$d/audit" "$OUT/checked"
```

To regenerate the trial, run the following in a separate process
and repeat the checks with the new output directory.

```bash
"${j[@]}" scripts/cloud_lw_partition.jl "${inputs[@]}" "$prior" "$OUT/control181" 181
cmp "$d/control/steps.csv" "$OUT/control181/steps.csv"
```
