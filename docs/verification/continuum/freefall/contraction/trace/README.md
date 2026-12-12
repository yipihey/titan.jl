# Replaying three cloud steps

The [run](../README.md) used a120310. Diagnostic revision 4a69ef4 adds
a scalar observer for Newton and GMRES. It [reproduced](summary.csv)
the entire state after steps 112, 115 and 116 exactly, each from its own
predecessor with fresh workspaces. Checkpoint hashes remained unchanged.
The first timing includes compilation. The byte counts are cumulative
allocations including instrumentation and writing the trace. They do
not estimate resident memory.

## Where the work went

At step 115, 21 Newton iterations for the final accepted attempt
conceal 111 iterations on three rejected attempts. GMRES took 869
iterations in total. Its internal residual estimate met the requested
tolerance on all 180 linear solves. This estimate does not independently
certify the full nonlinear residual.

| Solve | Stage | Newton | GMRES | Result |
|---:|---|---:|---:|---|
| 1 | Trapezoid | 25 | 128 | Iteration limit |
| 2 | Trapezoid at half the proposed interval | 25 | 118 | Iteration limit |
| 3 | Trapezoid at one quarter | 11 | 50 | Converged |
| 4 | BDF2 | 25 | 229 | Iteration limit |
| 5 | Backward Euler retry | 25 | 175 | Iteration limit |
| 6 | Trapezoid at one eighth | 10 | 55 | Converged |
| 7 | BDF2 | 11 | 114 | Converged |

In solve 4 the turbulence equation at interface 81 had the same
scaled residual, 5.973117562167785e−6, at each of iterations 5–25.
These 21 Cauchy steps used 210 GMRES iterations. The weighted residual
norm dropped by less than one part in 10¹² across them. A single small
Cauchy correction is insufficient evidence of failure. Solve 6 ended
successfully with one such correction and a maximum scaled residual
of 1.64e−8. Keep the convergence tests ahead of any stagnation check.

For all 47 linear solves in solve 4, the largest weighted component of
the first preconditioned product error was the group 2 radiation flux
at interface 82. That measures how the band approximation acts on the
initial Krylov vector. It does not identify the cause of stagnation.

## Reproduction

Keep the [original environment](../../README.md) and the checksummed
checkpoints at steps 111–116. Run from the diagnostic revision, with T
the verified H₂ tables directory and D the run parent.

```sh
julia --compiled-modules=existing -O2 -t1 --startup-file=no --project=. scripts/trace_cloud.jl "$T" "$D/cloud-trace" "$D/z19-freefall-100" 112 115 116
```

Join [starts](start.csv) and [outcomes](finish.csv) by step and solve.
The stage clock is the implicit coefficient in seconds. The BDF2 clock
differs from the time between saved endpoints. [Iterations](iteration.csv)
contain line search and fallback flags. [Residuals](residual.csv) identify
the worst weighted equation. Match [linear solves](linear.csv) to
[products](product.csv) by step and product. Active-set changes may lead
to multiple linear solves in one nonlinear iteration.

## Splitting the large step

Start every comparison at the identical step 111 checkpoint. Replay
step 112 once with the original proposal, then with the integrator's
normal time cap set to each successive subdivision of the same interval.
Keep the stored controller state, limiter, retry logic and original
tolerances. Each subdivision took one accepted TR-BDF2 step. All
[endpoints](resolution.csv) have the same grid and time in seconds.
The [step history](substeps.csv) retains individual controller values.

| Steps | Central density (g cm⁻³) | Central temperature (K) | Escaped H₂ energy (erg) |
|---:|---:|---:|---:|
| 1 | 4.234191e−18 | 123.9626 | 1.336108e46 |
| 2 | 4.277914e−18 | 124.1792 | 1.335346e46 |
| 4 | 4.293457e−18 | 124.3170 | 1.335166e46 |
| 8 | 4.297591e−18 | 124.3704 | 1.335122e46 |

Relative to one step the eight-step result changes central density by
+1.4973%, temperature by +0.3290%, central H₂ fraction by −0.1041%
and escaped H₂ energy by −0.07376%. The last halving changes central
density by +0.09629% and temperature by +0.04297%. The largest
corresponding changes across the grid are 0.1138% and 0.04587%.
These are successive differences, not bounds on error. This local
comparison inherits all errors before step 111. It cannot establish a
general timestep limit or certify a trajectory starting at z = 19.

To reproduce both measurements together, replace trace_cloud.jl above
with trace_refine.jl and choose a new output directory. The first listed
step determines the interval to subdivide.

The [step 166 directional replay](flux/README.md) separates the flux derivative from errors in masked equations.
