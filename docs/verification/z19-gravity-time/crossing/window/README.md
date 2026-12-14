# Continuous time refinement from Run 60 step 49

At the same age of 3.810466 Myr, the refined calculation is **7.59% less
dense at the centre** and **4.07 K warmer** at the first measured
temperature point. Refining [only the final step](../step69/README.md)
into eight parts raised that temperature by 0.32 K. The longer test
captures changes accumulated over the previous intervals. It still
leaves a large discrepancy with the [red profile](../README.md).

Both diagnostic paths begin at 0.823627 Myr from exactly the same
[Run 60](../../README.md) step 49. Neither feeds back into the live run.
The [samples](samples.csv) compare every original time through step 69
including both words of each clock. A blank `reference_step` marks an
intermediate accepted state. Bins 1 reproduces every original checkpoint
in all datasets and attributes. Bins 2 requires the solver to reach the
midpoint and endpoint of each original interval, carrying its own state
and adaptive step history continuously between them.

| At the original step 69 clock | Control | Midpoint and endpoint |
|---|---:|---:|
| Centre density (10⁻¹⁸ g/cm³) | 2.18822 | 2.02213 |
| Centre temperature (K) | 101.924 | 106.190 |
| Temperature at 0.01016 M☉ (K) | 104.329 | 108.401 |
| H₂ mass fraction at 0.01016 M☉ | 0.001111653 | 0.001111645 |
| Velocity at 0.01000 M☉ (m/s) | −8.026 | −7.997 |
| H₂ energy escaped since step 49 (erg) | 2.426305e47 | 2.425985e47 |
| Sum of absolute step imbalances (erg) | 2.6940e39 | 3.7786e38 |
| Sum of absolute continuum residuals (erg) | 4.8423e38 | 5.0719e38 |

The red density of 1.85160693e−18 g/cm³ first lies between steps
68 and 69 of the original (3.7285–3.8105 Myr) and between steps
312 and 313 of the refinement (3.7870–3.7971 Myr). The latter pair
gives 107.82 and 108.06 K at the innermost measured temperature
coordinate, versus 252.92 K for the red profile. These are brackets
without interpolation in time. The nominal ABN02 red epoch is 9 Myr.
The overlapping brackets cannot establish a shift in the crossing time.

## Cooling

The [HD comparison](../../hd/README.md) evaluates both rates on the
same gas states. Integrated over the cloud and this time window, the
fitted rate gives 1.86664e46 erg on the refined path, compared with
1.31281e46 erg for ten optically thin rotational levels in the reference
bath. The ratio is 1.42186, compared with 1.42112 on the control.
Using only the original clocks on the refined path raises the two
estimates by 0.121% and 0.149% respectively. Sparse temporal sampling
of that path accounts for little of the difference.

`hd_fit_erg` and `hd_thin_erg` accumulate trapezoids over accepted
states, including step 49 as the starting sample. The `sampled_`
columns repeat the integral on the original clocks. They diagnose
rates offline. The independent populations do not affect the trajectory.
The H₂ column `escaped_erg` instead accumulates the solver's line
energy from its integration stages. The two molecules have distinct
budgets. No correction to the fitted HD law follows from this test.

## Computational cost and limits

| Quantity | Control | Midpoint and endpoint |
|---|---:|---:|
| Prescribed times | 20 | 40 |
| Accepted steps | 20 | 267 |
| Rejected trials | 0 | 0 |
| GMRES iterations | 515 | 4,805 |
| Min–max step (yr) | 81,981–249,562 | 333–62,505 |
| Timed solver calls (s) | 439.6 | 1,228.5 |
| Compilation within calls (s) | 331.1 | 0.0 |

The first short remainder can limit the next proposal. At target 3
the solver took 1.973e12 s followed by 1.087e11 s. The next proposal
was only 1.305e11 s and reaching target 4 took eight steps. The
`split` column also records 47 occasions when the time cap was
bisected to reach a two-part clock accurately. There is no fixed
ratio of step sizes here and no convergence order can be inferred.
The reduction in total imbalance did not extend to all continuum
residuals. Peak process RSS was 6.89 GB including compilation, shared
across successive trials in one Julia process.

See the [control](sequence-1.csv) and [refined steps](sequence-2.csv),
their [control](radiation-1.csv) and [refined continuum](radiation-2.csv)
records and the [first](cost-1.csv) and [second](cost-2.csv) timing logs.

## Reproduce

Use the verification scripts at `5d6a9577`, Julia 1.12.6 and the solver
at `f9eb08e31ea454edcf9b5a154db5689fe619a5a4` in SOLVER. Use the
original Run 60 directory Z and TABLES from the run guide, CAT and
WHEEL from the HD check, and a fresh OUT. Run in Bash with h5diff.
The original invocation also requested a separate four-target trial
after these two. Timings and HDF5 object timestamps can differ.

```bash
set -eo pipefail
d=docs/verification/z19-gravity-time
p="$d/crossing/window"
mkdir "$OUT"
pin="$OUT/prefix.sha256"
cat "$d"/{startup,continuation,crossing}/prefix.sha256 > "$pin"
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_CPU_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/cloud_retry_window.jl "$TABLES" "$Z" "$pin" "$OUT/series" 49 69 1 2 --native-series
python3 -B test/check_cloud_window.py "$Z" "$pin" "$OUT/series" 49
python3 -B scripts/compare_cloud_window.py "$Z" "$pin" "$OUT/series" 49 69 1 2 \
  --hd "$CAT" "$WHEEL" | cmp - "$p/samples.csv"
```
