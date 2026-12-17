# The 74.84 s retry in Run 93

[Stage work](stages.csv) · [Totals](work.csv) · [Estimator peaks](peaks.csv) · [Shell changes](profiles.csv) · [Angular consistency](angles.csv) · [Physical scales](scales.csv) · [Raw records](hot.tar.xz)

The updated gas and radiation solver accepted a proposal that failed
on the live trajectory. This result holds when restoring the same
HD formation rate used by the live calculation. The transport
comparison still shows appreciable flux uncertainty at a radius of
3.75 × 10¹² cm.

## Same physical interval

At checkpoint 581 the central temperature is 35,102 K. The uniform
pressureless free-fall time from the central gas density is 10,979 s,
a reference scale only. The actual proposal is 74.83808988190566 s.
All comparisons start from the unchanged 581 data and reach both
clock words at 583. All retain six radiation groups, the line
calculation, chemistry, convection and the original tolerances.

* **recorded** uses the continuous trajectory at `5cca66b4`. Step 582
  had one nonlinear rejection. Of 130 GMRES iterations, 48 are in
  the accepted stages. Step 583 used 49, all in the accepted stages.
  This gives 97 in the four saved stages and 82 outside them.
* **original** uses the updated solver with the original HD reaction
  54 switch at 2000 K restored inside a separate Julia process.
  The source check requires that only the switch differs in this
  function. The numerical changes from the recorded calculation
  include compensated continuum exchange and the extension of the
  gas correction to separate energy equations.
* **constant** uses the updated solver and the [revised HD join](../../../../z19-wide/three-body/hd-cycle/join/intersection/README.md).
  **current** is a traced repeat of constant-1 with identical
  endpoint data and step records.
* **shape** changes only the reconstruction of the previous IR
  intensity inside each ray segment relative to constant. Each
  offline case starts with an empty line cache. The suffix counts
  requested subintervals. No trial needed a retry.

| Case | Accepted Newton | GMRES incl. retries | Transfers | Max time estimate | Absolute imbalance / escaped H₂ energy |
|---|---:|---:|---:|---:|---:|
| recorded | 32 | 179 | 10 | 0.0522 | 6.43 × 10⁻⁴ |
| original-2 | 16 | 55 | 11 | 0.0522 | 3.10 × 10⁻⁴ |
| original-1 | 9 | 26 | 6 | 0.0996 | 1.48 × 10⁻⁴ |
| constant-1 | 9 | 23 | 6 | 0.2287 | 7.25 × 10⁻⁵ |
| shape-1 | 9 | 28 | 6 | 0.4810 | 9.97 × 10⁻⁵ |

With the original HD rate and two equal steps, maximum changes
from the recorded trajectory were 7.58 × 10⁻¹¹ K in temperature
and 7.00 × 10⁻¹⁵ in H₂ fraction or less. With one step they were
2.30 × 10⁻⁵ K and 6.60 × 10⁻⁹. The latter trial changed IR flux
by 1.49% of the reference peak. The original-1 time estimate is
set by IR energy in shell 32.

On switching the rate in this saved state, the largest time error
term shifts to HD in shell 38. Its fraction of D nuclei in HD moves
from 0.959020 through 0.954881 at the TR stage to 0.956950.
The initial HD term is almost unchanged as the attempted duration
is halved twice. This adjustment is specific to changing the rate
on an existing solution. The original-rate control isolates it.
These experiments cannot replace a continuous cloud calculation.

## Infrared time refinement

| Change | Constant energy | Reconstructed energy | Constant flux | Reconstructed flux |
|---|---:|---:|---:|---:|
| 1 to 2 steps | 0.00551% | 0.00291% | 1.489% | 1.825% |
| 2 to 4 steps | 0.00241% | 0.00129% | 0.595% | 0.109% |

Each maximum absolute difference is divided by the coarser profile
peak. At four steps the difference **between** the two flux profiles
is 4.245% of the constant peak. At the outer face of shell 31, flux
changes from 5.052 to 4.792 × 10⁸ erg cm⁻² s⁻¹. Adjacent light crossing
times are 28.46 and 36.85 s. The 18.71 s substeps resolve these
intervals more finely, while the two treatments infer different
initial profiles from the same stored averages. The maximum temperature
difference is 4.40 × 10⁻⁵ K. The independent angular integral agrees
with scalar energy within 5.09 × 10⁻¹⁰ relative to scalar energy.
That comparison tests the energy moment alone.

The largest time-integrated absolute radiation residual in one shell
reaches 42.56 times stored radiation energy in constant-1. This
[stiff exchange diagnostic](../../../../lw-predictor/protostar/exchange/README.md)
is sensitive to cancellation. The global energy imbalance does not
decrease monotonically either. At four steps the sum of absolute
imbalances divided by escaped H₂ energy reaches about 0.00113 for
both methods. Retain the original accuracy checks and treat the
reconstruction as experimental. Establish sustained progress and
spatial convergence before interpreting this flux physically.

## Reproduce

Use the verification checkout with Python 3.11+ and HDF5 tools.
Check the archived data with

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/cloud-envelope/transport/reconstruct/hot
work=$(mktemp -d)
(cd "$p" && shasum -a 256 -c hot.sha256)
tar -xJf "$p/hot.tar.xz" -C "$work"
root="$work/r93"
python3 -B test/check_hot_ir_retry.py "$root" "$work/hot" "$work/check"
for f in angles peaks profiles scales stages work; do cmp "$p/$f.csv" "$work/check/$f.csv"; done
```

Use Julia 1.12.6 and set IP to the instantiated, precompiled solver at
`38fccc25dcdc53e7c8a3b9dd99b9bcdfe6c7d646` with the original Run 93 revision
in its local Git history. Set LIT to the original H₂ and CIA table root.
Regenerate in the same shell with

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
cmd=(julia --startup-file=no -t1 --compiled-modules=existing --project="$IP")
dir=$(mktemp -d)
"${cmd[@]}" test/hot_ir_retry.jl "$LIT" "$root" "$dir/hot" 581
for mode in original current; do
    "${cmd[@]}" test/hot_hd_control.jl "$LIT" "$root" "$dir/$mode" 581 "$mode"
done
python3 -B test/check_hot_ir_retry.py "$root" "$dir/hot" "$dir/check"
for f in angles peaks profiles scales stages; do cmp "$p/$f.csv" "$dir/check/$f.csv"; done
```

The work table includes variable timings and allocations. The single
step controls include compilation. A process-local rate replacement
also triggered substantial compilation. Wall times on the live runs
can include pauses to respect the four-core limit.
