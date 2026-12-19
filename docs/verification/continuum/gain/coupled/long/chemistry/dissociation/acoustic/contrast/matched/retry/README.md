# Why the collapse slows in the lower-diffusion trial

This is the α_t = 0.01 calculation on **601792e**, independently
evolved from z = 19 with the original parcel derivative. See the
[exact-time comparison](../README.md). The [history](../../alpha273/solver.csv)
includes the target at 261 and the continuation from 262.

## Work per accepted step

Steps 263–273 advanced 354.09 years in 827.08 solver seconds, with
8,542 GMRES iterations. The three steps with Newton retries used
485.77 seconds and 5,047 iterations for 64.96 physical years. There
were four rejected proposals for Newton failure and no rejections by
the local error estimator. These times exclude the first call in the
resumed process. The error estimate only describes the accepted proposal.

| Step | Duration (s) | Newton rejections | Accepted Newton iterations | All GMRES iterations | Solver time (s) |
|---|---:|---:|---:|---:|---:|
| 265 | 6.6143e8 | 2 | 22 | 2,258 | 218.96 |
| 266 | 6.6143e8 | 0 | 19 | 334 | 34.72 |
| 270 | 8.6793e8 | 1 | 21 | 1,416 | 133.57 |
| 272 | 5.2076e8 | 1 | 26 | 1,373 | 133.24 |

## Independent radiation check

The [group audit](summary.csv) and [chemistry comparison](lw.csv)
cover steps 250–273, across the requested output and restart. At 262
the algebraic group 3 flux discrepancy at node 45 reached 0.284 times
the peak energy density in the 11.2–13.58993546844375 eV band. The
local relative defect was 0.330. Here node numbers follow the Julia
array including the origin, so node 45 bounds shell 44. The
[flux check](../../../../../../lw/README.md) only applies to
interior equations with full weight on the algebraic closure.
The next step's maximum divided by the group peak was 0.000131.
At steps 265 and 266 these maxima were 0.000196 and 0.00000450.

The largest absolute Lyman–Werner share of the sum of absolute
molecular source rates in these snapshots was below 5.93e−7.
The largest product of the unshielded forward rate bound and duration
was 3.73e−8 or less. Small chemical contributions do not validate
the radiation field, especially for later stellar UV feedback.
The timing of a discrepancy alone does not implicate a restart.

## Restart at the requested output time

The [controlled replay](restart.csv) restores 260 and applies the
original time cap to reach 261. It checks the entire accepted state
against the published output before and after building its explorer
frame. The solver then takes step 262 twice, once retaining the
nonlinear and spectral transfer workspaces, once from the checkpoint
with newly allocated workspaces. Each controller selects its own
duration without a target cap. Both states match the published
checkpoint exactly, including the step controller, H₂ populations,
group energies and fluxes. Both return identical stage results.

For step 262 both paths used 18 Newton and 351 GMRES iterations
and reported 1.3423772137722958e44 erg escaping in H₂ lines.
Retaining the workspace saved one of six spectral transfers. Starting
fresh computed all six. Comparing to the archived solver and energy
histories also verifies the approach from 260. The test excludes
a restart-induced change to the observed flux discrepancy at 262.
It cannot establish accuracy of the weak radiation group or isolate
the effect of the shortened step to reach the output time.

## Where the work goes

The diagnostic solver bd1c006 [replayed](trace/summary.csv) both
steps from their immediately preceding checkpoints and reproduced each
accepted state exactly. The solver used 111 nonlinear iterations
in total on step 265. Only 22 belonged to the accepted duration.
The two larger proposals consumed **1,811 of 2,258 GMRES iterations**
(80.2%). At the accepted duration the cost was 447 against 334 in
the next step. The repeated Cauchy corrections below account for 890
iterations (39.4% of the whole step). They explain part of the slowdown.

| Proposal (s) | Solves | Newton iterations | GMRES iterations | Result |
|---:|---|---:|---:|---|
| 2.64572e9 | 1–3 | 52 | 914 | Second stage reached the iteration limit |
| 1.32286e9 | 4–5 | 37 | 897 | First stage reached the iteration limit |
| 6.61430e8 | 6–9 | 22 | 447 | Both stages converged |

For solve 3 the [largest scaled residual](trace/residual.csv) in
iterations 4–25 was the turbulence equation at node 67. It held at
7.535e−7, while the [merit](trace/iteration.csv) fell from
9.083664917319e−7 to 9.083664917046e−7. Each weighted Cauchy
correction had magnitude below 6.1e−19. The configured tolerance is
1e−6. A rescue step also needs a final scaled residual no larger
than 5e−7 when the solver evaluates convergence.

In solve 5, all 25 iterations used Cauchy corrections. The peak
shifted slightly on iteration 1. From iteration 2 onward the
gas energy row at block 53 had an unchanged scaled peak of 3.385e−7.
The merit fell from 2.04010827e−6 to 2.04009907e−6 over this part.
It remained above 2e−6, the condition for even testing the final
residual on the rescue path. This is a distinct failure mode.
The [earlier trial](../../../../../../lw/trace/README.md) at 5368dd9
requires the peak to exceed 1e−6. Neither plateau meets that condition.

On the accepted proposal both stages succeeded after an additional
one-iteration solve with a Cauchy correction. At 266 these two solves
also converged. Counting small corrections alone cannot identify
failed stages. Of the [linear solves](trace/linear.csv), only two
missed their requested residual target, one each in solves 4 and 6.
The latter contributed to an accepted proposal. Linear convergence
alone cannot certify nonlinear convergence or flux accuracy.

### Reading the work tables

[Trial](work.csv) and [pilot](pilot-work.csv) use one row per
Newton solve, including recomputation of the line source. The
audit verifies the two checkpoint hashes, exact state flag, original
clock and iteration counts. It matches stage durations by multiplying
the accepted duration by the original TR or BDF2 factor. It checks
the total GMRES work for every Newton iteration and the full step.
Only exact coupled TR-BDF2 replays with complete observer output
are eligible.

The following counts overlap. Each measures GMRES iterations.

- `extra` counts linear solves after the first in a nonlinear
  iteration. The trace alone cannot identify the active-set change
  or preconditioner choice behind each additional solve.
- `cauchy` counts work in iterations using the Cauchy fallback.
  `repeat` counts a subset starting at the second consecutive
  fallback with identical peak row, raw value, weight and scale.
  No decision to reject or accept follows from this diagnostic.
- `damped` counts iterations with an accepted non-Cauchy update
  reduced below a full step. `missed_rtol` counts work only in
  linear solves missing their own target.
- `frequent_peak_eq` identifies the equation type associated with
  the most work using the last residual evaluation before the
  update in each Newton iteration. `last_peak` uses the final such
  observation of the solve. Neither measures the post-update residual.

## Reproduction

Set RUN to the original managed α_t = 0.01 trial and PILOT to the α_t = 1
run. Use instantiated solver checkouts SOLVER at 601792e and TRACE at
bd1c006, the original line tables as TABLES, Python 3.12 and Julia 1.12.6.
Use a fresh OUT and this directory as HERE. Execute from the analysis
checkout with single-threaded numerical libraries. Timings in the raw
replay include compilation, diagnostic output and deliberate pauses.
Use the original solver history for step cost.

```sh
set -e
mkdir "$OUT"
export JULIA_NUM_THREADS=1 JULIA_CPU_THREADS=1 OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
python3 -B scripts/cloud_prefix.py --at-least "$RUN" 273 "$HERE/../../alpha273"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/check_cloud_restart.jl "$TABLES" "$RUN" "$HERE/../../alpha273/prefix.sha256" 261 "$OUT/replay"
python3 -B test/check_cloud_restart.py "$HERE/../../alpha273" "$OUT/replay/restart.csv" 261
cmp "$HERE/restart.csv" "$OUT/replay/restart.csv"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" \
  scripts/thin_flux.jl "$RUN" "$OUT/thin" "$RUN"/ck/ck_000000{250..273}.h5
python3 -B scripts/lw_budget.py "$RUN" "$OUT/thin/summary.csv" > "$OUT/lw.csv"
cmp "$HERE/lw.csv" "$OUT/lw.csv"
cmp "$HERE/summary.csv" "$OUT/thin/summary.csv"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$TRACE" \
  "$TRACE/scripts/trace_cloud.jl" "$TABLES" "$OUT/trace" "$RUN" 265 266
python3 -B scripts/trace_work.py "$RUN" "$OUT/trace" > "$OUT/work.csv"
python3 -B scripts/trace_work.py "$PILOT" "$HERE/../../../../../../lw/trace" > "$OUT/pilot-work.csv"
cmp "$HERE/work.csv" "$OUT/work.csv"
cmp "$HERE/pilot-work.csv" "$OUT/pilot-work.csv"
```
