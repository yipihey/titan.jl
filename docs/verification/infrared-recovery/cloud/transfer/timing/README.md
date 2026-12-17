# Timed replay of complete Run 98 steps

[Original](base/cost.csv) · [Development](fast/cost.csv) · [Warmed totals](totals.csv)

Replaying the original Run 98 interval with whole-ray frequency
selection reduced measured step time by 7.33%. Neither replay altered
the managed run or its saved state. No LW weights, line widths,
radiation groups or acceptance tolerances changed.

| Elapsed seconds | Original c65077b5 | Development a586c556 |
|---|---:|---:|
| 649 including warmup, excluded | 106.26 | 103.72 |
| 650 | 32.83 | 30.58 |
| 651 | 24.70 | 22.59 |
| 652 | 29.45 | 27.42 |
| Warmed total | 86.98 | 80.60 |

Both Julia processes load checkpoint 648 with a cold line cache.
Each calls `isequal` against every saved state at steps 649–652.
This includes the two-word clock, angular history, H₂ populations and
controller. Warmup makes one extra transfer in place of a cache reuse.
The three timed steps advanced 2,850.0413 s, with 48 Newton updates,
203 GMRES iterations, 15 transfers, three reuses, no rejections and no
recorded compilation time in each replay. Measured peak resident memory
including compilation was 3.18 and 3.31 GB. Cumulative allocation
over the three timed steps differed by 4,240 bytes out of 1.68 GB.

This was one sequential pair in the order shown on a shared Apple
laptop. The development revision also includes an optional local
population guess, disabled in this replay. The [paired operator
comparison](../README.md) isolates the whole-ray change. Test the
overall timing on longer, independent windows before extrapolating.

## Reproduction

From the verification checkout use Bash, Python 3.11 and HDF5
tools. Verify the pinned inputs, compare solver decisions and
regenerate the timing summary.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/infrared-recovery/cloud/transfer/timing
w=$(mktemp -d)
(cd "$p/../../retry" && shasum -a 256 -c inputs.sha256)
tar -xJf "$p/../../retry/cases.tar.xz" -C "$w" r98
python3 -B test/check_hot_transfer.py --timing "$p" "$w/r98" "$w/totals.csv"
cmp "$w/totals.csv" "$p/totals.csv"
python3 -B -m unittest test_hot_transfer
```

To repeat the numerical experiment use clean, instantiated and
precompiled checkouts J and G at the two revisions recorded above
with Julia 1.12.6 and the verified Run 98 tables at LIT. Continue in
the same shell. The replay checks all four states inside the step
loop before accepting each timing row. The CSV audit alone cannot
verify physical fields. Timings and peak resident memory will vary.

```bash
export JULIA_NUM_THREADS=1 JULIA_CPU_THREADS=1 JULIA_NUM_GC_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
for name in base fast; do
    project="$J"
    if [[ "$name" == fast ]]; then project="$G"; fi
    rev=$(git -C "$project" rev-parse HEAD)
    test "$rev" = "$(cat "$p/$name/solver.txt")"
    git -C "$project" diff HEAD --exit-code -- src scripts
    julia --project="$project" --startup-file=no --compiled-modules=existing -t1 \
        scripts/profile_cloud_steps.jl "$LIT" "$w/r98" "$w/r98/pin/prefix.sha256" \
        "$w/$name" 649 652 3.15576e14 --timing
    echo "$rev" > "$w/$name/solver.txt"
done
python3 -B test/check_hot_transfer.py --timing "$w" "$w/r98" "$w/repeated.csv"
```
