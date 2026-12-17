# Reducing LW weight at peak exposure and high solver cost

[Work](work.csv) · [Changes in profiles](profiles.csv) · [LW differences](exposure.csv) · [Replay archive](cases.tar.xz)

Select the peak [shielded exposure](../README.md) at step 32 and
the most GMRES iterations among steps without rejections on each of
intervals 1–150 and 151–375. Apply the [same LW weight change](../../README.md)
as in the dense cloud probes, holding all acceptance tests fixed.

| Step | Newton in both | Transfers in both | GMRES control | GMRES reduced | Control seconds | Reduced seconds |
|---:|---:|---:|---:|---:|---:|---:|
| 32 | 8 | 4 | 17 | 20 | 8.60 | 8.59 |
| 36 | 9 | 4 | 33 | 33 | 8.12 | 8.06 |
| 374 | 33 | 16 | 251 | 251 | 48.00 | 45.13 |

All controls reproduce the recorded checkpoints exactly. All 203
LW weights decrease on each assembly. Every modified solve reaches
the same clock without rejection. The largest absolute differences
are below 1.18 × 10⁻¹⁰ K in temperature and 5.56 × 10⁻¹⁶ in fraction
of hydrogen bound in H₂. Multiplying the maximum change in shielded
endpoint rate by the step duration gives at most 1.15 × 10⁻¹⁸.

Across these and the two earlier probes, Newton work stays at 116
updates and GMRES work rises from 599 to 602 iterations. Timings are
single samples under concurrent load with up to 0.40 s of compilation
even after warmup. They cannot establish a systematic time saving.
The tests retain the angular preconditioner and transport.

## Reproduce

Use the [parent solver and environment](../../README.md).

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/lw-predictor/control/collapse/history/linear
work=$(mktemp -d)
(cd "$p" && shasum -a 256 -c inputs.sha256)
tar -xJf "$p/cases.tar.xz" -C "$work"
python3 -B test/check_lw_linear.py "$work/r96" "$work/trial" "$work/result" --history "$p/../endpoints.jsonl.gz"
for f in work profiles exposure; do cmp "$p/$f.csv" "$work/result/$f.csv"; done
```

To repeat with the original solver, set X and LIT as in the parent.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
julia --startup-file=no -t1 --compiled-modules=existing --project="$X" \
    test/lw_linear.jl "$LIT" "$work/r96" "$work/new" 32 36 374
python3 -B test/check_lw_linear.py "$work/r96" "$work/new" "$work/check"
for f in profiles exposure; do cmp "$p/$f.csv" "$work/check/$f.csv"; done
```
