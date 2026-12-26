# Saturated line centres

The [trial patch](trial.patch) checks individual bins in the variable
depth path. For Float64 and t ≥ ceil(54 ln 2) = 38, exp(−t) is smaller
than half the spacing above −1, so expm1(−t) rounds to −1. The direct
transmission must still be evaluated until the [opaque limit](../README.md).
At t ≥ 746 reuse the existing zero transmission and both mean weights.

Two alternating warm pairs matched all nine [field hashes](fields.csv),
archived populations, iteration statistics and allocation counts.
The [means](timings.csv) are in seconds for complete transfers from LTE.

| Run and step | Original | Trial |
|---|---:|---:|
| 106 / 166 | 0.926 | 0.947 |
| 106 / 705 | 1.845 | 1.814 |
| 108 / 600 | 12.688 | 12.475 |

The change was slower in the early case and the apparent dense savings
were small compared with timing variation. Keep the simpler original
kernel. The patch is for reproduction only. Exclude step 1009 of Run
107 from performance studies because it yielded a CPU slot.

Use an isolated checkout at 14086aab and the original Manifest. Set
the table and run paths as in the parent study. Start with a fresh OUT.

```sh
export OPENBLAS_NUM_THREADS=1
mkdir -p "$OUT/base"
git archive HEAD src/kinetics | tar -xf - -C "$OUT/base"
git apply --unidiff-zero "$path_to_trial_patch"
julia --project=. --startup-file=no --compiled-modules=existing -t1 scripts/compare_h2_sweeps.jl "$OUT/base" "$LIT" "$OUT/pairs" 2 "$F" 166 "$F" 705 "$Q" 600
```
