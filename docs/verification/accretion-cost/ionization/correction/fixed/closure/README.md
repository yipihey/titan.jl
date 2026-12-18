# Does tighter H₂ closure remove the infrared discrepancy?

**No measurable improvement in the timestep estimate.** The line
energy mismatch shrinks with one more solve in each first stage.
The mean IR flux changes by only 1.87 × 10⁻¹¹ of its peak. The
[time refinement](../README.md) changed it by 8.42 × 10⁻⁵. The
intervals differ, but the much smaller response to the extra H₂
iterations gives little support for tightening the default here.

[Work and energy](results.csv) · [Endpoint differences](profiles.csv) ·
[IR flux](flux.csv) · [Stage records and states](depth.tar.xz) ·
[Checksums](inputs.sha256)

## Controlled restart

Start at trial step 1254 of the quartered schedule and replay the
last four intervals of 540.33861 s. Trial step numbers refer to
this refinement only. Check both clock words at every endpoint.
The control restarts with an empty line cache and must reproduce
each full checkpoint exactly. For the other two paths, change only
`h2_coupling_tol`. The factor in the data is the divisor applied
to the original tolerance. All three calculations use the same
line table, velocity quadrature and level population solve.

| Tolerance | Stage solves | Transfers | GMRES | Absolute line mismatch / escape | Absolute energy imbalance / escape |
|---|---:|---:|---:|---:|---:|
| 10⁻⁶ | 12 | 17 | 127 | 2.28 × 10⁻⁷ | 1.49 × 10⁻⁵ |
| 10⁻⁷ | 16 | 21 | 147 | 3.56 × 10⁻¹³ | 1.69 × 10⁻⁵ |
| 10⁻⁸ | 16 | 21 | 147 | 3.56 × 10⁻¹³ | 1.69 × 10⁻⁵ |

The line check tests the sum of absolute shell power changes relative
to the sum of absolute new powers. It also checks the largest local
energy defect relative to shell mass times sound speed squared.
At 10⁻⁶ each first stage closes after one solve. The first such stage
has a relative discrepancy of 8.62 × 10⁻⁷ and a local thermal ratio of
1.69 × 10⁻⁹ in shell 22. Both satisfy the requested threshold. The
second stage always needs two solves. At 10⁻⁷ each first stage also
needs a second solve, and all accepted relative discrepancies are
below 1.48 × 10⁻¹². The analysis independently integrates the accepted
stage powers to check the energies used by the gas and escaping in lines.
Both absolute columns sum magnitudes over steps before normalization.

The two tighter cases give identical endpoint profiles and IR flux
summaries. The peak time estimate is 0.149301624 for all three.
The maximum changes relative to the original are 2.05 × 10⁻⁶ K
and 1.23 × 10⁻⁹ in the fraction of H in molecules, both in shell 22.
The largest mean and final comoving IR flux changes are at face 23.
Face 33 dominated the earlier subdivision comparison. The small
changes here leave the cause of the face 33 discrepancy open. The
test covers the four short steps only and cannot establish adequacy
of the same tolerance throughout the stellar evolution.

## How to repeat the comparison

Use the [parent environment](../README.md#reproduction).
The parent contains the anchor and four original checkpoints.
The short restarts contain their own states, stage powers, fluxes
and solver records.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/accretion-cost/ionization/correction/fixed/closure
w=$(mktemp -d)
for p in "$d" "$d/.." "$d/../.."; do (cd "$p" && shasum -a 256 -c inputs.sha256); done
tar -xJf "$d/../../trial.tar.xz" -C "$w"
tar -xJf "$d/../extras.tar.xz" -C "$w"
tar -xJf "$d/depth.tar.xz" -C "$w"
python3 -B test/check_accreting_line_depth.py "$w/parts-4" "$w/depth" "$w/report"
for f in results profiles flux; do cmp "$w/report/$f.csv" "$d/$f.csv"; done
```

For a fresh calculation set A to the atomic solver at
`3f74452f5b3b64490e2eb09995f4763f9692da43` and LIT to the v1
tables. The first step in a fresh process includes compilation.

```bash
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
julia --project="$A" --startup-file=no --compiled-modules=existing -t1 \
    test/check_accreting_line_depth.jl "$LIT" "$w/span" "$w/parts-4" "$w/new" 1254 1258
python3 -B test/check_accreting_line_depth.py "$w/parts-4" "$w/new" "$w/check"
for f in profiles flux; do cmp "$w/check/$f.csv" "$d/$f.csv"; done
for n in 1 10 100; do
    cmp "$w/depth/$n/balance.csv" "$w/new/$n/balance.csv"
    for k in {1255..1258}; do
        h5diff -q "$w/depth/$n/trial-$k.h5" "$w/new/$n/trial-$k.h5"
    done
done
```
