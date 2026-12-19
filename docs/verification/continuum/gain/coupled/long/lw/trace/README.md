# Stalled iterations in the spectral calculation

Revision bd1c006 adds diagnostic observers to the spectral solver
601792e. All four [independent replays](summary.csv) reproduced their
accepted states, including the controller, exactly. The 245 smoke
checks passed. No tolerance or physical equation changed. The trace
records [stage starts](start.csv), [largest scaled residuals](residual.csv),
[nonlinear iterations](iteration.csv), [Krylov counts](linear.csv) and
[first preconditioned products](product.csv). Solve indices start at one
within each attempted full step, and include retries. Times include
instrumentation. Step 215 includes compilation and brief scheduling
pauses. Use the original solver history for costs.

| Step | Solve | Dominant row during Cauchy corrections | Scaled peak | Consecutive corrections | GMRES in those iterations | GMRES over step |
|---:|---:|---|---:|---:|---:|---:|
| 215 | 2 | Turbulence 80 | 7.046e−10 | 1 | 20 | 54 |
| 240 | 1 | Flux group 3, face 62 | 1.531e−5 | 22 | 704 | 971 |
| 206 | 1 | Turbulence 81 | 1.573e−6 | 23 | 322 | 419 |
| 232 | 2 | Turbulence 76 | 6.743e−6 | 22 | 308 | 868 |
| 232 | 3 | Turbulence 76 | 6.743e−6 | 22 | 308 | 868 |

At 215 the single tiny correction was followed by acceptance. In each
other listed solve the same dominant equation remained unresolved
through the iteration limit. All these weighted step sizes were below
the Float64 spacing at one. Small corrections alone cannot imply
failure. The leading residual can stay fixed while the full merit
decreases. For instance at 240 the merit fell from 1.5307728496152526e−5
to 1.5307728491343507e−5 during the last 22 corrections. The original
threshold in 0538fe3 compares successive reductions with a rounding
estimate for the entire norm. The present observation concerns the
largest unsatisfied equation.

At 232 the second stage was attempted with cross-stage reuse allowed
and then with it disabled. Both used 324 GMRES iterations. All 25
recorded nonlinear iteration results and all 49 linear solve records
agree after dropping their identifiers. The first residual reports
attempt 2 and attempt 1 respectively. This one repeat cannot justify
removing the general retry path. A saved radiation thermal mask or a
successful use of the previous stage's matrix can change the result.

## Later slowdown

[Step 247](subsequent.csv) took 618.27 s for 6,946 GMRES iterations,
three rejected Newton attempts and 213.23 yr of physical time. It used
TR-BDF2. The final error estimate was 0.00999. The live status reported
18,414,503,632 bytes allocated over the step and 6,128,615,424 bytes
process peak RSS. The next two steps took 30.48 and 19.13 seconds.
The cause at 247 must be checked independently. The four replays above
do not establish it. [Checkpoint digests](subsequent.sha256) extend
the pilot record for these three steps.

## Reproduction

Use a clean bd1c006 checkout, the [pilot inputs](../../README.md) and a
new output directory. Keep Julia and numerical libraries single-threaded.

```sh
julia -O2 --compiled-modules=existing --startup-file=no -t1 --project=. \
  scripts/trace_cloud.jl "$TABLES" "$OUT" "$RUN" 215 240 206 232
```

Two separate solver experiments start from this same diagnostic revision.
8a6e399 removes the replacement left-energy derivative in the approximate
matrix for inward fluxes. 5368dd9 instead tests a rejection after two
successive Cauchy corrections no larger than the spacing at one, with
the same peak row, raw residual, scale and weight across fresh assemblies.
It also requires that the raw peak value remain unchanged through each
trial and the residual exceed the solver tolerance. Existing convergence
tests run first. This is a retry heuristic, which could reject a stage
that would recover later. Use the same command with a fresh output and
append `--compare` to preserve trial checkpoints. For 5368dd9 include
247 before that option. Compare clocks before comparing solutions.
Neither experiment is part of the pilot.

The [first inward preconditioner comparison](band/README.md) reached
the same clock at 215 but revealed strong sensitivity in group 3.
