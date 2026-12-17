# Separate gas correction in the solver

[Precompiled replay](image/build245.tar.xz) · [Group integrals](image/check/budgets.csv) · [Cold replay](installation245.tar.xz) · [Cold differences](cold/differences.csv) · [Cold budgets](cold/budgets.csv)

The implementation at `5e6046298d7b60e85b9d2466c9f4f2c6ae90726e`
shares the existing dimensional test between the held-field gas
check and the diagonal correction. It reads each separate temperature
row directly and avoids the trial selection array. It leaves the
original combined-row correction in place. It runs only with
`correct_thermal_groups = true`. The solver defaults, gas tolerance
of 10⁻⁶ in these inputs, LW preconditioner and temporal weights are
unchanged. No existing simulation has been continued under a new solver.

## Why matching build conditions matters

Both tests integrate from Run 93 step 244 to the same time with the
[original four schedules](../README.md). The cold Julia process
started with `--compiled-modules=existing` before a package image
had been generated for this revision. An independent process ran
after the build with `--compiled-modules=strict` and checked the
availability of a precompiled Titan package. Both used one Julia
thread, one BLAS thread and the same input files and tables.

The cold replay failed exact equality against the experimental
correction. The first full step matched the older instrumented
candidate checkpoint exactly. Compared with the direct uninstrumented
reference, it differed at 17 energy entries, 37 flux entries and 60
low words of IR energy, with identical gas fields. Recompilation in
the earlier trace is one possible explanation for the pattern.
These observations do not isolate the floating point operation.

| Requested intervals | Experiment GMRES | Cold GMRES | Image GMRES | Cold peak temperature difference, K |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 44 | 44 | 44 | 0 |
| 2 | 61 | 68 | 61 | 0 |
| 4 | 187 | 192 | 187 | 6.19 × 10⁻¹¹ |
| 8 | 394 | 370 | 394 | 8.37 × 10⁻¹¹ |

The precompiled replay reproduces all 25 experimental checkpoints
exactly under h5diff, including the controller. The surface,
conservation, group, line and face diagnostics match, as do all
step records apart from timing, allocation and peak memory. All four
grids complete without retries. At two requested intervals this
solver takes 44.7 s versus 264.5 s with the previous selection.
The paired offline experiment took 47.3 s. Use the
[paired comparison](../README.md) to assess timing variability
and the negligible improvement for eight intervals.

The integrated cold process took 957 s with peak resident memory
6.46 GB. The precompiled process took 600 s and 3.21 GB. These
measurements include startup and all four grids. The separate
package compiler reached at least 18 GB of resident memory in
process samples. Its build time and memory are excluded from the
precompiled process totals. The first time step alone accounts for
346 s and 99 s respectively including on-demand compilation.

Temperature bounds cover every accepted clock. The cold comparison
requires the same step durations, clocks and retry counts. It reports
field differences, including the low part of the IR group, separately
from the strict test. This comparison of launches is distinct from
checking exact restart within a build.

## How much of the residual is LW?

For each accepted step and each of the 101 shells record the power
residuals of the six radiation energy equations at the two TR-BDF2
stages before reusing the solver workspace. Multiply by the same
time quadrature as the total energy ledger. First take absolute values
separately for each stage. Sum over stages, shells and steps. Divide
each group's absolute integral by the sum across groups. The CSV also
reports signed integrals. The independent Python calculation checks
the signed and absolute totals and the gross error in the reported
peak shell against Julia at every step.

| Intervals | IR | Group 2 | LW | Group 4 | Groups 5 and 6 | Absolute integral / escaped H₂ line energy |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 65.69% | 19.86% | 0.053% | 14.10% | 0.30% | 0.48% |
| 2 | 15.82% | 37.30% | 0.284% | 45.92% | 0.67% | 1.44% |
| 4 | 5.98% | 35.52% | 0.243% | 57.16% | 1.10% | 5.19% |
| 8 | 4.48% | 34.12% | 0.215% | 60.02% | 1.16% | 5.88% |

LW here is the third continuum group from 11.2 to 13.58993546844375 eV.
The last column uses escaped molecular line energy as a common energy
scale. These residuals measure equation closure. They cannot be read
as errors in the escaping line luminosity, as a photodissociation
rate, or as a fraction of runtime. A large group exchange can cancel
in the total energy. The [fixed-field gas analysis](../../../README.md)
addresses which checks actually failed.

The absolute integral increases with subdivision and reaches
5.88% of the escaping H₂ line energy on the finest grid. Group 4
accounts for 60.02% of the absolute integral there. The signed
integral of LW even changes sign between four and eight intervals.
These checks support retaining the existing LW accuracy and
investigating how the continuum exchange errors accumulate.
They do not demonstrate convergence of the radiation field.

For the [weak-field intervals](../../../../../../../stages/history/window/exposure/README.md),
consider a less accurate intermediate LW update only when LW alone
would force another solve. Bound the resulting changes in dissociation,
gas energy and momentum in every shell, including incoming radiation.
Keep the final coupled solve at full accuracy. The original step 245
trace has no such LW-only failures. This proposal remains untested
for moving fronts. A small H₂ abundance change alone is insufficient
to judge heating in a stiff exchange.

## Reproduction

On the integrated solver checkout the focused correction test passed
24 checks. The smoke, workflow, solver and production tiers all passed,
including 12,691 checks in the solver tier. A separate 12-shell
Eulerian run took two TR-BDF2 steps through 5 × 10⁶ s without a retry.
These results test the code paths. They do not validate stellar evolution.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
(cd "$Y"
 julia --startup-file=no -t1 --compiled-modules=existing --project=. -e 'include("test/test_thermal_closure.jl")'
 bin/titan list-problems
 for tier in smoke workflow solver production; do bin/titan test "$tier"; done
 bin/titan run eulerian --out "$work/check-eulerian" --nz 12 --steps 2
 bin/titan status "$work/check-eulerian")
```

For the archived comparisons follow the [parent setup](../README.md) through construction of
`s="$work/rebuilt245"` and its audit. Keep the same verification
checkout and environment. Use a fresh directory for the commands
below. Here `Y` denotes the integrated solver revision given above.
The versioned replays provide the observer inputs and outputs. Timings
of ongoing parent simulations can include pauses for other tests.
The performance comparisons here use the dedicated replay processes.

```bash
d="$d/installation"
for dir in "$d" "$d/image"; do
    (cd "$dir" && shasum -a 256 -c archive.sha256)
done
tar -xkf "$d/installation245.tar.xz" -C "$work"
tar -xkf "$d/image/build245.tar.xz" -C "$work"
python3 -B test/check_exchange_install.py "$s" "$work/installation245/installed" \
    "$work/cold-test" 1 2 4 8 --compare
diff -r "$d/cold" "$work/cold-test"
h5diff -q "$work/candidate245/ck/ck_000000245.h5" "$work/installation245/installed/bins-1/step-245.h5"
python3 -B test/check_exchange_install.py "$s" "$work/build245/cached" \
    "$work/image-test" 1 2 4 8 --powers
diff -r "$d/image/check" "$work/image-test"
python3 -B -m unittest test_hot_retries test_thermal_retry test_native_surface_window
```

To run the integrated solver, first build its package image in the
same Julia installation. The cold process was launched before the
stage power export was added to the observer. Its archive contains
the ordinary Julia budgets. The later replay additionally saves the
raw powers after each accepted step.

```bash
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
julia --startup-file=no -t1 --project="$Y" -e 'using Titan'
julia --startup-file=no -t1 --compiled-modules=strict --project="$Y" -e '
    using Titan
    @assert Base.isprecompiled(Base.PkgId(Titan))
    include("test/native_surface_window.jl")
    refine_window(ARGS...,244,245,45,[1,2,4,8];control=false,radiation_budget=true)
' "$LIT" "$s/input" "$work/new-image"
python3 -B test/check_exchange_install.py "$s" "$work/new-image" \
    "$work/new-audit" 1 2 4 8 --powers
diff -r "$d/image/check" "$work/new-audit"
```
