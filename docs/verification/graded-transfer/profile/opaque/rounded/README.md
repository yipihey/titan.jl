# Per-bin rounding of the exponential difference

For positive optical depth t ≥ 38, exp(−t) is less than 2⁻⁵⁴.
Thus expm1(−t) rounds to −1 in Float64 while transmission itself
can still be appreciable in floating point. The [trial](weights.patch)
uses q = 1/t, keeps exp(−t) up to 746 and retains both path means.
This adds branching to the general weight calculation even where
the existing whole-profile tests cannot select an opaque line.

Three alternating [pairs](timings.csv) followed warmup at each
checkpoint. Medians are seconds per full transfer including the
diagnostic pass. The iteration statistics and [nine fields](fields.csv)
matched bit for bit for every pair and both warmups. Allocations
were identical within each pair.

| Run / step | Original | Trial | Change in median time |
|---|---:|---:|---:|
| 106 / 166 | 0.958 | 0.996 | +4.0% |
| 107 / 995 | 4.726 | 4.620 | −2.2% |
| 108 / 640 | 12.956 | 12.875 | −0.6% |

The early case slowed in all three pairs. The small improvement
at 640 is within the spread of the timings. Keep the existing
solver. These samples cannot establish a trajectory speedup.
Run 107 yielded its CPU slot during step 1048.

## Reproduction

Use a fresh disposable copy of f0190c1b with the original Manifest
and Julia 1.12.6. BASE points at a separate unmodified f0190c1b
checkout. Use one Julia thread and one BLAS thread. Apply the patch
from this directory in the disposable copy only.

```sh
git apply "$patch"
julia --project=. --startup-file=no --compiled-modules=existing -t1 test/test_h2_transfer.jl
julia --project=. --startup-file=no --compiled-modules=existing -t1 scripts/compare_h2_sweeps.jl "$BASE" "$LIT" "$out" 3 "$F" 166 "$J" 995 "$Q" 640
```
