# Separating the correction test from residual weighting

At b1a9127 only the maximum correction uses the applied flux scale.
The residual, line search and GMRES weights are those of the
[mask trial](../../README.md). All 196 smoke checks passed, including
the explicit flux updates, the path without supplied scales and the
unchanged residual weights. The full production gates have not been
run on this experimental branch.

The [five results](summary.csv) had matching input digests, clocks,
Newton and GMRES counts and identical HDF5 state arrays relative to
1b85847. After grouping by proposal all 21 [starts](start.csv) and
[finishes](finish.csv), 197 iteration records, 198 residual records
and 224 records each of linear solves and products were identical.
The flux correction was underestimated on the constructed probes,
but it never changed the recorded maximum or the accepted solution
here. The differences in the [joint experiment](../README.md)
require the change in residual weighting in these five cases.

Use the original a120310 run, the same line tables, a fresh OUT and
the mask experiment as MASK. Run Julia 1.12.6 with one thread including
BLAS. The [hashes](trials.sha256) identify the trial files.

```sh
julia -O2 --compiled-modules=existing --project=. --startup-file=no \
  scripts/trace_cloud.jl "$TABLES" "$OUT" "$ORIGINAL" 200 148 166 195 115 --compare
for i in 200 148 166 195 115; do
  h5diff -q "$MASK/trial-$i.h5" "$OUT/trial-$i.h5" /state || exit 1
done
python3 - "$MASK" "$OUT" <<'PY'
import csv, pathlib, sys
for kind in ("start", "finish", "iteration", "residual", "product", "linear"):
    def rows(path):
        with (pathlib.Path(path) / (kind + ".csv")).open() as f:
            return sorted(csv.DictReader(f), key=lambda row: int(row["step"]))
    assert rows(sys.argv[1]) == rows(sys.argv[2])
PY
```
