# Using the guarded retry in Titan

Solver `085e20cc` on `science-stage-recovery` is based on
`7dafa1ed`. It implements one idea from `5c940226`. A failed
BDF endpoint may already have retried the linear direction with
a fresh matrix. If sharing the trapezoidal matrix had no effect,
discard the failed step without repeating the entire endpoint.
The solver still enforces both H₂ tests, infrared positivity and
the original time error control.

## Why the stage remembers more than a reuse count

The previous stage can influence the choice of gas and radiation
energy equations, the initial estimate for species leaving a floor,
or an accepted update. Any of these retains recovery. Compare the
fresh energy equation choice before freezing the saved one. Reuse
within the same solve is separate. The record is cleared before a
new BDF endpoint and persists across subsequent H₂ refreshes. It
belongs to the temporary workspace and adds no checkpoint field.

## Checkpoint replay

The [test](../../../../../../../test/check_recovery_solver.jl)
starts the unmodified new stepper at the pinned Run 63 checkpoint
593 with an empty workspace. The [output](replay.txt) gives
cumulative work as GMRES iterations, H₂ transfers and cache hits.
Both ordinary steps reproduce the full accepted states, including
the controller, exactly. Compare against the [control stages](../../stages.csv)
with the same cold start.

| Step | GMRES before → after | H₂ transfers | Accepted Newton iterations |
|---|---:|---:|---:|
| 594 | 98 → 98 | 6 → 6 | 12 → 12 |
| 595 | 298 → 223 | 14 → 11 | 12 → 12 |

At 595 the invalid infrared mean still forces a factor of two
reduction. The drop in work is 25.2% of the linear iterations on
that step. These two steps give no estimate of run-wide speedup.

In a second test a private copy of the stepper exercises recovery
at 594 after the shared update and a further line refresh. Both
unconditional and guarded retries cost 145 GMRES iterations,
nine transfers and 18 Newton iterations. The final test compares
the recovered states exactly to each other. The two `exact = false`
entries compare them to the ordinary step which needed no recovery.
The injection changes the numerical path. No injected state is saved
or fed into subsequent evolution. This test does not cover every
possible failure, in particular a species waking from its floor.

## Regression checks

All [12,620 solver checks](solver.txt) passed. This includes a
forced energy row change with immediate matrix reassembly and a
stale workspace flag carried into a new step. Package compilation
took 879 seconds before the solver tests ran.
Smoke passed, as did all 63 workflow checks including exact restart
on the logarithmic and sinh grids. The [12-zone Eulerian check](eulerian.csv)
reached 5 × 10⁶ s in two steps without retries. The last relative
energy imbalance was 3.08 × 10⁻¹³. It uses analytic H₂ cooling.
The step timer fell from 56.7 to 0.129 s, with 9.29 MB allocated
on the second step. The process reported a 2.96 GB peak resident
size. A separate Julia package compiler reached 19,400,896 KiB
at one sampling point and generated a roughly 481 MiB library.
The first step timer excludes the wait for that build. Neither
this memory use nor a single warm step estimates the cost of a
full H₂ run.

The original production suite passed 395 of 399 checks. Its
first 83 log lines, including the failure count, agree with
[the earlier numerical diagnostics](../../../../ray-support/gates/production.txt)
after removing elapsed times. The same four D1 assertions failed
on lines 442, 472, 526 and 532 of `test_production_gates.jl`.
These include the cloud radiation derivatives, a count of rows
sensitive to cancellation, and the convection-off temperature
derivative at the ionization front. Both restart cases, the
complementarity solve, drag and order checks passed.

The [supplemental suite](../../../../README.md#derivative-checks-on-the-run-63-solver)
at `cdef0fca` passed all 518 checks. Its numerical output matches
the [Run 63 test](../../../../tangents.txt). The supplementary
tests follow the selected branches at switches and examine the
sensitivity to finite difference spacing. Keep the original
discrepancies visible. None of these tests validates the physical
accuracy of the infrared transport.

## Reproduction

Use the [verified prefix through 595](../../README.md#reproduction)
and the Run 63 tables. Set R to a clean checkout of `085e20cc`
with Julia 1.12.6 and the same manifest and LTE cache as Run 63.
Run from this verification checkout. Use a fresh output directory.
Keep one Julia thread and one numerical library thread per process.
The SHA-256 digests of the manifest and the LTE cache are
`00d00cb87ef634a7a500005b76792f62019a8056eb6aaf99eff20e27114d8878`
and `b25d3c814c754dc10f6d5f736054430297b57798f220797d14dfe81053fe7a42`.

```bash
set -eo pipefail
export JULIA_CPU_THREADS=1 JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
export JULIA_NUM_GC_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
cmp "$Y/Manifest.toml" "$R/Manifest.toml"
shasum -a 256 "$R/Manifest.toml" "$R"/data/*.h5
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$R" \
    test/check_recovery_solver.jl "$TABLES" "$Y" "$d/prefix.sha256"
(
    cd "$R"
    bin/titan list-problems
    for tier in smoke workflow solver
    do
        bin/titan test "$tier"
    done
    bin/titan run eulerian --out "$OUT/eulerian" --nz 12 --steps 2
    bin/titan status "$OUT/eulerian"
    bin/titan test production >"$OUT/production.log" 2>&1  # four open D1 assertions
)
```

Use the [supplemental command](../../../../README.md#derivative-checks-on-the-run-63-solver)
with S set to R, saving stdout and stderr to `$OUT/tangents.log`.
Check the two outputs separately from the failing production command.

```bash
ion=docs/verification/z19-ion-secant
diagnostics() {
    sed -nE '1,83{s/\([0-9.]+ s\)$//;p;}' "$1"
}
diagnostics "$OUT/production.log" | cmp - <(diagnostics "$ion/ray-support/gates/production.txt")
normalized_log() {
    sed -E '/^Testing solver /d;s/  \([0-9.]+ s\)$//;s/  [0-9]+m[0-9.]+s$//' "$1"
}
normalized_log "$OUT/tangents.log" | cmp - <(normalized_log "$ion/tangents.txt")
```
