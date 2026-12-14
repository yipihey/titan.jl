# Run 57 energy check in the TR-BDF2 solver

The experimental solver at `b9157335` on `science-midpoint-power`
replays archived checkpoint 259. All files here are diagnostic
outputs. The managed history and viewer still contain the original
solution. This test changes step selection. It does not change any
chemical, transport or convection equation.

## Rejection and continuation

A weighted solve can converge although a radiation equation has a large
dimensional residual. The solver uses the [frozen row test](../../README.md)
at the first stage, after H₂ closure and angular admissibility. It
includes the continuum groups above the angular IR group. It sums only
positive residuals still present at zero endpoint energy with transport,
opacity, emission and work fixed. The quadrature-weighted defect is
compared to the local stage mass times sound speed squared. The
relative error request in this input is 0.005.

* The [first proposal](checks.csv) of 3714.1661 s has a peak excess of
  1.06613e41 erg in shell 14, dominated by group 5 (24.5874 to 54.4178 eV).
  That is 0.140043 of the local scale. Halving brings this measure to
  8.72e−17. The [controller](steps.csv) records one accuracy rejection
  and zero Newton failures. It holds the next proposal at the accepted
  duration for one step.
* A fresh solve capped directly at half the proposal produces an identical
  state including both clock components, H₂ populations and angular
  history. Only the error rejection count and next proposal differ.
* A separate minimum-step test sets only the lower bound to the initial
  proposal. It exits with `radiation_floor` and the input state intact
  except for the error rejection count. The limiter column is meaningful
  only on success. Its initial value on failure does not indicate a
  backward Euler step.
* A checkpoint written after the retry loads exactly. With new solver
  and line workspaces, all six subsequent accepted states and midpoint
  records match the uninterrupted replay exactly. The final clock is
  the two-part time of archived step 263. The replay uses seven accepted
  steps to cover 18,531.08655865237 seconds.

## What changed at the same physical time

Only the rows labelled `window` in [budgets.csv](budgets.csv) contribute
to the new trajectory. Reference rows come from the [earlier comparison](../summary.csv).
The summed absolute continuum measure counts magnitudes before stage,
group, shell or timestep cancellation. The signed total energy imbalance
includes other terms and can cancel.

| History | Steps | Absolute continuum residual (erg) | Signed total imbalance (erg) | Central T (K) |
|---|---:|---:|---:|---:|
| Archived at 900a318f | 4 | 1.400e41 | −3.190e38 | 46610.24 |
| Direct parent a405154d | 5 | 1.407e41 | −5.507e37 | 46619.85 |
| Earlier offline retry at 900a318f | 7 | 1.214e40 | −2.311e38 | 46624.12 |
| Solver retry at b9157335 | 7 | 1.175e40 | −2.311e38 | 46624.12 |
| Quarter steps at 900a318f | 16 | 1.079e40 | −1.611e37 | 46642.22 |

The [direct parent](parent/sequence.csv) uses the same physical
equations and numerical updates up to the new check. Its last
interval splits in two to land on both words of the target clock.
Both paths start from exactly the same state, with free proposals up
to the same final cap. The solver retry reduces the [absolute
continuum residual](parent/radiation.csv) by a factor of 11.97. Summing
the absolute *whole-system* imbalances gives 3.140e38 erg for the
parent and 3.145e38 erg for the retry. Less cancellation on the retry
increases the signed imbalance in magnitude. Its step 265 alone
contributes −2.225e38 erg. The new check cannot be credited with an
overall conservation improvement. The corresponding solve times less
reported compilation were [110 s](parent/cost.csv) and [155 s](cost.csv).
These individual timings include the work to land on the target.

The archived and new solver revisions also differ in chemical rounding
and turbulent exchange evaluation. The [offline retry](../README.md)
isolates the rejection on the old revision. Both retries give nearly
the same central temperature but differ in the signed continuum error.
The remaining difference from the quarter-step temperature is about
18 K. Escaping H₂ energy on the new path is 3.56319081468e40 erg.
This short test cannot establish convergence of the collapse.

Two additional `late` probes start independently from checkpoints 311
and 327. The midpoint test passes every proposal there. The embedded
error controller still shortens the latter step. Gross continuum errors
in the accepted steps are 5.73e39 and 1.15e40 erg. The largest shell
ratios exceed 9000 relative to the tiny endpoint radiation reservoir.
The frozen row test misses other residuals, including removable errors,
negative rows and BDF-stage errors. A vanishing positive excess does
not establish radiation accuracy.

## Reproduce

Use the [Run 57 environment](../../../README.md), Julia 1.12.6, a clean
solver checkout at `b9157335` and the verification checkout containing
this report. Export absolute paths for `SOLVER`, its `PARENT` at
`a405154d`, `RUN`, `TABLES` and a new `OUT` directory. The optional
Eulerian comparison requires h5diff. From the verification checkout run

```sh
bash docs/verification/z19-density/surface/later/trace/window/midpoint/reproduce.sh
```

The script checks input hashes, writes both diagnostic checkpoints in
the new directory and compares scientific CSV files for both revisions exactly.
Append `gates` for the managed example and regression tests.
[Timing and allocations](cost.csv) are observational. One single-thread
process used a peak 6.38 GB including compilation. The first solve took
376 s with 340 s reported compilation. The next six main trajectory
solves took 118 s total and allocated 1.60 GB cumulatively. This includes
the coupled solves and excludes the separate restart probes, diagnostic
budgets and checkpoint writes.

## Regression checks

The solver suite passed 12,571 checks. All 74 focused transient IR
checks, 63 workflow checks and the smoke suite passed. The managed 12-shell Eulerian
example reached 5,000,000 s in two steps with no rejections.
The parent run had an extra intermediate snapshot. HDF5 comparisons
of both common checkpoints passed, as did byte comparisons of the
shared profiles and equality of diagnostics at those steps, both
conservation rows and solver rows apart from elapsed time.

Production passed 395 of 399 checks. The same D1 checks fail in
the parent at lines 442, 472, 526 and 532. The cloud has
[limiter-sensitive derivatives](../../../../../../production-slopes/branches/README.md).
The ionization front has two cancellation flags where the test expects
four to five. With convection off the best thermal derivative error is
6.51e−9 against 2e−9. These failures remain open. No test threshold
changed.
