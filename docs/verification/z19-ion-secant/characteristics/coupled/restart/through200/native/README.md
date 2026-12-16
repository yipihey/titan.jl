# Native material predictor and compact angular correction

[One replay](trial/steps.csv) starts from the unmodified
[Run 66 checkpoint at 199](../checkpoint-199/sha256). The reference
solver is `7dafa1ed`. The trial uses `436ed0f4` for the material
predictor, the compact right preconditioner and the ordinary
fully coupled Newton solve. It uses the existing experimental
[restricted correction](../../through130/lw/solver/README.md)
and characteristic IR transport. The process-local driver still
installs these into the reference cloud stage. This is a separate
experiment. No trial data enter the continuing reference calculation.

## What changed

The predictor solves the material equations on a copy, retaining
the radiation terms at fixed LW energy and flux. A restricted LW
solve then updates the group, including derivatives of the angular
sweep. The full Newton solve uses that response only as an aid to
the first linear solve. Every proposed compact direction must also
meet its requested linear tolerance under the original Jacobian.
The [earlier trial](../refinement/README.md) tests the incoming
candidate before making a joint update. Here the ordinary joint
solver takes its update. A fresh LW solve with zero corrections
allowed tests the result before returning to the H₂ line iteration.

All [21 joint solves](trial/verification.csv) passed after one full
Newton iteration each. The largest reported full update was
3.11 × 10⁻⁸ against 10⁻⁶. The material predictor used 163 GMRES
iterations and the joint solver used 81. No retry was needed.
The largest [scaled thin-face discrepancy](audit/band.csv) was
7.01 × 10⁻¹⁶ over 55 interior faces. This check does not address
the early flux violations in the reference history.

| Work at fixed duration | Run 66 | Earlier trial | Compact trial |
|---|---:|---:|---:|
| Newton iterations | 80 | 68 | 68 |
| GMRES iterations | 2,307 | 834 | 244 |
| Characteristic IR calls | 2,812 | 2,004 | 1,435 |
| H₂ transfers | 22 | 23 | 23 |
| Step timer (s) | 209.25 | 567.43 | 541.84 |
| Compilation inside timer (s) | 0 | 396.29 | 407.57 |
| Peak process RSS (GB) | 6.58 | 6.56 | 6.79 |

See the [reference](../leg/cost.csv), [earlier](../refinement/split1/cost.csv)
and [compact](trial/cost.csv) timers. The compact trial removes
89.4% of the GMRES iterations at this step. Its cold elapsed time
is longer than the warmed reference. The counters do not establish
a wall-time speedup. Peak RSS includes compilation and all diagnostics.
This trial does not isolate the runtime solver memory.

## Accuracy and reproducibility

Both words of the clock and the step duration match. The largest
[temperature difference](compare.csv) was 4.53 × 10⁻¹⁰ K or less,
the largest absolute H₂ fraction difference was 2.11 × 10⁻¹⁵,
and the largest LW energy difference was 1.22 × 10⁻⁸ of the
reference peak or less. The [integrated H₂ escape](audit/matched.csv)
changed by −2.64 × 10⁻¹⁴ in relative terms. The absolute adjusted
energy defect divided by step escape was [7.74 × 10⁻⁸ versus
7.76 × 10⁻⁸](audit/checked.csv). The angular histories have different
digests. The trial retained one extra piece and performed one more
line transfer instead of reusing it.

Use the [parent setup](../README.md#reproduction) with `LW` pointing
to a separate project at `436ed0f4` with the same Manifest.toml.
Use the original project in `j` to reconstruct the archived states.
The trial checker validates the five changed solver digests against
the LW checkout, and the remaining solver files against the original.

```bash
v="$r/through200"
d="$v/native"
a="$OUT/series"
export PYTHONPATH=test:scripts
"${j[@]}" scripts/pack_ir_coupled.jl unpack "$v/cloud.h5" "$a"
cp "$v/history/restart.csv" "$a/"
cp -R "$v"/checkpoint-{199,200} "$a/"
python3 -B test/check_lw_native.py "$Y/config.toml" "$v" "$d/trial" "$OUT/compare.csv"
cmp "$d/compare.csv" "$OUT/compare.csv"
"${j[@]}" test/check_lw_native.jl "${inputs[@]}" "$a" "$LW" "$d/trial" "$OUT/audit" 200
diff -r "$d/audit" "$OUT/audit"
```

To recompute the step, use one Julia and one BLAS thread. Replay
the result with the same checks using `$OUT/trial` as the input.

```bash
julia --project="$LW" --startup-file=no --compiled-modules=existing -t1 -O2 \
    scripts/cloud_lw_native.jl "${inputs[@]}" "$v" "$OUT/trial" 200
cmp "$d/trial/steps.csv" "$OUT/trial/steps.csv"
```
