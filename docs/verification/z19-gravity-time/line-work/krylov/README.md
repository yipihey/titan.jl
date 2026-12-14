# Does the GMRES limit explain step 266?

The replay reproduced both complete checkpoints, first 265 from a
cold workspace and then 266 with the preceding step's transfer cache.
The [stage audit](stages.csv) reconciles each [linear call](265/linear.csv)
against the [material solves](265/solves.csv), [refreshes](265/transfer.csv),
[acceptance tests](265/closure.csv) and Run 60 ledger.

| Step | Stage | Newton | GMRES calls | Iterations | Calls at 40 | At 40 and on target | Missed target |
|---:|---|---:|---:|---:|---:|---:|---:|
| 265 | TR | 47 | 47 | 1,696 | 20 | 20 | 0 |
| 265 | Endpoint | 50 | 53 | 1,864 | 16 | 15 | 1 |
| 266 | TR | 53 | 53 | 1,889 | 11 | 11 | 0 |
| 266 | Endpoint | 56 | 59 | 2,113 | 17 | 15 | 2 |

At step 266 the first gas solve in each stage accounted for 27 Newton
and 799 GMRES iterations combined. The other 32 solves needed 82 Newton
and 3,203 GMRES iterations. Three additional linear solves arose when
the set of constrained variables changed in the first endpoint solve.
No call reused a band and none used the fallback linear system.

The two misses occurred in material solves 50 and 56. The final reported
relative residuals were 1.137 × 10⁻⁵ and 1.005 × 10⁻⁵ against 10⁻⁵.
GMRES returns a finite correction at the limit. The outer solver still
tests the nonlinear update. These numbers use the internal weighted
residual estimate. They do not bound the physical solution error.

The first TR stage has zero misses and still takes 17 gas solves.
Increasing the cap could affect two corrections at the endpoint.
Repeated gas solves account for 80% of the linear iterations and
are the more promising target. A better preconditioner could also
reduce the work per correction. No tolerances or limits changed.

## Reproduction

Use the [Run 60 environment and inputs](../README.md). The archived
trace includes wall times affected by compilation and short pauses
for validation. Only the work counts and residuals are compared.

```bash
set -eo pipefail
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=docs/verification/z19-gravity-time/line-work
pin="$p/prefix.sha256"
python3 -B scripts/cloud_retry_cost.py "$Z" "$pin" "$p/krylov" 265 --linear | cmp - "$p/krylov/stages.csv"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$G" \
  scripts/cloud_retry_trace.jl "$TABLES" "$Z" "$pin" "$OUT/trace" 2.840184e14 265
python3 -B scripts/cloud_retry_cost.py "$Z" "$pin" "$OUT/trace" 265 --linear > "$OUT/stages.csv"
cmp "$OUT/trace/265/linear.csv" "$p/krylov/265/linear.csv"
cut -d, -f1-15,18- "$OUT/stages.csv" | cmp - <(cut -d, -f1-15,18- "$p/krylov/stages.csv")
```
