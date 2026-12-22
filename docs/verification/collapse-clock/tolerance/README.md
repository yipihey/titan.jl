# Stopping tolerances during dissociation

At Run 106 step 488, does the [quarter-step budget residual](../README.md)
come from the gas solve or from updating the H₂ line field? Start at
checkpoint 487, replay the same four quarter steps, and vary each
stopping tolerance by one decade. The decade is a sensitivity test,
not a new production setting. Keep the Krylov tolerance, population
tolerance, time integration, initial state and physical models fixed.
The trial driver checks that only the requested configuration fields
change and rejects departures from the original clock schedule.

The control must reproduce the complete saved four-bin state before
the first trial. See the [input hashes](inputs.csv), [stage budgets](stages.csv),
[endpoint differences](endpoints.csv) and [summary](summary.csv). Each
stage record describes one accepted substep including its TR and BDF
evaluations. No trial supplies a restart to production.

## Results

| Newton | H₂ coupling | Newton iterations | GMRES iterations | Central H₂ residual | Absolute energy residual |
|---:|---:|---:|---:|---:|---:|
| 1e−6 | 1e−6 | 32 | 444 | −1.56e−7 | 1.57e−7 |
| 1e−7 | 1e−6 | 42 | 576 | +1.44e−10 | 1.26e−7 |
| 1e−6 | 1e−7 | 32 | 444 | −1.56e−7 | 1.57e−7 |
| 1e−7 | 1e−7 | 42 | 576 | +1.44e−10 | 1.26e−7 |

Every trial used 21 H₂ transfers. At each Newton setting changing the
coupling tolerance left the reported shell fields and energy budgets
unchanged. The integrated difference between escaping and held H₂
energy was 2.00e−9 of escaped energy in all cases. This is only 1.27%
of the signed control imbalance. It cannot explain most of that imbalance.

Tighter Newton convergence reduced the magnitude of the central tracer
residual by a factor of 1077. Across all shells the largest absolute
change in molecular fraction was 3.09e−10 or less. That is over three
orders of magnitude below the [last timestep refinement difference](../488/resolution.csv).
The signed energy error fell by 52%, partly because the second substep
changed sign. The sum of magnitudes fell by 20%. GMRES iterations rose
30% and the last three substeps took about 10% longer in this single
comparison. These data support checking tracer budgets separately from
the global energy balance. They do not justify a blanket tolerance
change. The remaining energy residual needs a term-by-term audit.

## Definitions

* `max_rho` and `max_T` are the maximum relative changes from the control
  over all shells. `max_xH2` is the maximum absolute change in the
  fraction of hydrogen nuclei in molecules.
* `closure_x` subtracts chemistry, mixing and advection including mass
  dilution from the central fraction increment, using the same
  quadrature as the [refinement study](../budget.csv).
* `imbalance` is the signed sum of energy residuals divided by total
  escaping H₂ energy. `absolute` sums their magnitudes before dividing.
  `line_delta` is the signed difference between escaping energy and
  the line energy removed in the gas equations on the same scale.
  `other` is what remains when that difference is subtracted.
  The diagnostic leaves the solver's physical ledger unchanged.
* Iteration and transfer counts cover all four bins. Wall times in
  `warm_last3_s` cover only bins 2–4 in each trial to exclude startup
  compilation. These are single process observations on a shared laptop.
  Allocated bytes measure cumulative allocations rather than peak memory.

## Reproduce

Use the same Julia project at 471c4992 and runtime as the [time study](../README.md).
REF is the verified step 488 output directory containing bins-4.h5.
OUT must be a new directory. Run from the audit checkout.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
julia --project="$SOURCE" --startup-file=no --compiled-modules=existing \
  scripts/graded_tolerance.jl "$TABLES" "$F" "$REF" "$OUT"
python3 scripts/graded_tolerance.py "$OUT" "$REF" > "$OUT/summary.csv"
python3 test/test_graded_tolerance.py
```
