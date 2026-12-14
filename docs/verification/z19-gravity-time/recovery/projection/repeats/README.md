# Repeating the material solve after a converged H₂ update

In a separate offline experiment, apply the native 1e−6 H₂ thermal
tolerance also to the held gas residual, using the same stage duration
and local mass times sound speed squared. If the gas test fails, keep
the refreshed field for another material solve within the existing
25-iteration limit. This tests the stopping rule without changing the
physical model. No live solver uses the extra test.

The control step 173 still uses the original solver. Checkpoint datasets
through trial step 176 matched the [projection alone](../README.md).
The [failed solves](material.csv) cover the first two rejected attempts
at projected step 177. The [accepted prefix](sequence.csv) reaches the
subsequent successful retry. The [complete window](window/README.md)
includes this prefix and the later attempts.

| Proposal | Endpoint stage (s) | First gas defect | Last gas defect | Gas energy residual (erg) |
|---|---:|---:|---:|---:|
| Full | 6.90144e7 | 1.82457761e−5 | 1.82457741e−5 | −1.47524e39 |
| Half | 3.45072e7 | 4.48342123e−6 | 4.48342108e−6 | −3.62316e38 |

Both midpoints passed. At each endpoint the radiation field first
passed on iteration 2. From then through iteration 25 the gas test
always failed and the sum of the gas residuals stayed unchanged to
the printed precision. On [all 48 occasions](attempts.csv) the
[projected search](search.csv) tried 12 dampings without reducing
the nonlinear merit. The best trial was at least 13.99 times the
starting merit on the full proposal and 3.18 times on the half
proposal. Extra field refreshes alone are ineffective in this case.

The [quarter-step](accepted.csv) passed with peak gas defect 6.37e−14.
With retries this took [263.24 seconds](cost.csv), 4,509 GMRES
iterations and 63 H₂ transfers to advance 1.87 years. Projection
alone advanced four times as far in 31.55 seconds on this proposal
but left an imbalance of −1.48e39 erg. The end times differ.

## Reproduce

Follow the [parent setup](../README.md) with a fresh output area.
Keep all rejected attempts. The extracts end at solve 73, before the
next retry. The window comparator accepts only a complete trajectory.

```bash
q="$OUT/with-gas"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$G" \
  scripts/cloud_projection_trial.jl "$TABLES" "$Z" "$pin" "$q" --gas-window 173 193
for k in 173 174 175 176
do
  h5diff -q "$q/trial-$k.h5" "$OUT/trial/trial-$k.h5"
done
for f in material search
do
  awk -F, 'NR==1 || ($1==177 && $2<=73)' "$q/$f.csv" | cmp - "$p/repeats/$f.csv"
done
awk -F, 'NR==1 || $1<=177' "$q/sequence.csv" | cmp - "$p/repeats/sequence.csv"
awk -F, 'NR==1 || ($1==177 && $2>73)' "$q/material.csv" | cmp - "$p/repeats/accepted.csv"
python3 -B test/check_projection_window.py
```
