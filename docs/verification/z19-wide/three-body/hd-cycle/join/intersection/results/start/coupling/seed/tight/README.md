# Tightening H₂ closure during time refinement

The [multi-step experiment](series/README.md) extends both calculations
to the time of Run 96 step 316 and checks accumulated energy error.

[Cost](refinement.csv) · [Shell changes](profiles.csv) · [Trials](tight.tar.xz)

The [previous predictor test](../README.md) had a signed error at
quarter steps. Repeat all six paths over Run 96 step 312 with the
line coupling tolerance divided by ten. This is the same sensitivity
factor used in the single-step study. The test changes both shell
thermal and integrated power tolerances together. It preserves the gas
solver settings and the timestep controller. Both methods reproduce
their independent full-step reference at this tolerance. Both
continue exactly from the midpoint checkpoint in a fresh workspace.

| Steps | Method | Transfers | Newton | GMRES | Sum of absolute energy imbalances / escaped H₂ energy |
|---:|---|---:|---:|---:|---:|
| 1 | Control | 15 | 32 | 134 | 7.99 × 10⁻⁹ |
| 1 | Prediction | 13 | 27 | 112 | 8.09 × 10⁻⁹ |
| 2 | Control | 27 | 48 | 180 | 7.61 × 10⁻¹⁰ |
| 2 | Prediction | 23 | 44 | 166 | 2.32 × 10⁻¹⁰ |
| 4 | Control | 46 | 76 | 279 | 3.05 × 10⁻⁹ |
| 4 | Prediction | 37 | 67 | 247 | 2.70 × 10⁻⁹ |

## Why the error changed

At the first quarter-step endpoint the predicted field needs a
fresh solve. That second solve has a relative power mismatch of
7.04 × 10⁻⁷. In the earlier test this passed. Here it triggers
a secant update and a final fresh solve. Those four solves reduce
the mismatch to 6.23 × 10⁻¹⁰. All four endpoints follow this pattern.

At four steps the accumulated escaped minus held line energy changes
from −3.65 × 10³⁷ erg to +3.83 × 10³⁵ erg. The summed absolute total
imbalance falls by a factor of 79. The peak temperature difference
between methods drops from 3.77 × 10⁻⁴ K to 5.09 × 10⁻⁷ K. The
corresponding hydrogen fraction differences are 4.25 × 10⁻⁹ and
1.62 × 10⁻¹¹. The remaining temperature difference from two to
four steps with prediction is 0.00609 K. Time discretization
dominates the prediction error in this interval.

For the tighter four-step pair, solver time was 108.7 s for the
control and 89.7 s with prediction. Cumulative allocations were
1.95 GB and 1.75 GB. These single samples include about 0.19 s of
compilation each on a shared host. The control still takes fewer
iterations at the production tolerance than at the tighter setting.
The changing sign and nonmonotone energy errors argue for checking
longer sequences before adopting a tolerance or a prediction method.
No simulation uses this experiment for continuation.

## Reproduce

Use the [parent environment and solver](../README.md). Both the
timing measurements and the original solver outputs remain archived.
In the verification checkout run

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/z19-wide/three-body/hd-cycle/join/intersection/results/start/coupling/seed/tight
work=$(mktemp -d)
(cd "$p/../.." && shasum -a 256 -c archive.sha256)
(cd "$p/.." && shasum -a 256 -c seed.sha256)
(cd "$p" && shasum -a 256 -c tight.sha256)
tar -xJf "$p/../../stages.tar.xz" -C "$work"
root="$work/stages133/r96"
mkdir "$work/base"
tar -xJf "$p/../seed.tar.xz" -C "$work/base"
tar -xJf "$p/tight.tar.xz" -C "$work"
python3 -B -m unittest test_cloud_states
python3 -B test/check_line_seed_window.py "$root" 312 "$work" "$work/check" "$work/base"
for f in refinement profiles; do cmp "$p/$f.csv" "$work/check/$f.csv"; done
```

To regenerate in the same shell, set X and LIT as in the parent
report and run

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
cmd=(julia --startup-file=no -t1 --compiled-modules=existing --project="$X")
dir=$(mktemp -d)
for mode in native mid; do
    "${cmd[@]}" test/line_seed_window.jl "$LIT" "$root" "$dir/$mode" 312 "$mode" 10
done
python3 -B test/check_line_seed_window.py "$root" 312 "$dir" "$dir/check" "$work/base"
cmp "$p/profiles.csv" "$dir/check/profiles.csv"
```
