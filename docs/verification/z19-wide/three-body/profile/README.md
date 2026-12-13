# Why step 103 cost three times as much as 104

The [timed replay](cost.csv) from step 101 reproduced every accepted
state through 104 exactly, including the controller. Discard the
first step for timing because it contains compilation. Steps 103
and 104 cover the same duration, 4.13483438293e9 s each.

| Step | Wall (s) | Linear iterations | H₂ transfers | Cumulative allocations (GB) |
|---|---:|---:|---:|---:|
| 103 | 136.24 | 2,416 | 7 | 6.03 |
| 104 | 44.86 | 801 | 5 | 1.87 |

Relative to the Julia profiler's inclusive count on profile_step!,
the Jv routine accounts for 6,393/9,550 and 1,975/3,209 samples.
H₂ ALI accounts for 831 and 584 respectively. The convection response
accounts for 2,573 and 785. These samples can overlap. The highest
process RSS was 6.84 GB including compilation. The state, Newton
workspace and line workspace occupied 0.247, 20.76 and 2.07 MB by
summarysize. These object counts exclude compiler storage and
other caches.

A separate [linear trace](linear.csv) and [Newton trace](iterations.csv)
locate a costly retry. In solve 6, the midpoint correction at the
original proposed step, all 50 linear systems met their requested
targets. Each of the 25 iterations solved once and again with an
augmented mask. Together these took 900 GMRES iterations. The
[accepted fallback directions](cauchy.csv) reduced the merit from
4.01668e−6 to 3.97954e−6, less than 1%. The peak weighted residual
was in the gas energy equation, first at the centre and then in
shells 23–24. Elsewhere in step 103, 18 of the 115 linear solves
missed the requested target. The GMRES success flag records a
finite result, so the trace checks the target separately. The timestep
was retried. Focus on why the line search repeatedly selects this
direction before changing transfer fidelity or linear tolerances.
The trace alone does not establish a cause or a safe early exit.

Use one Julia thread and the original solver and input hashes
from the [parent record](../../README.md). Use fresh output
directories. Timing and sampling counts vary between invocations.

```sh
julia --startup-file=no --compiled-modules=existing -t1 -O2 --project="$SOLVER" \
  scripts/profile_cloud_steps.jl "$TABLES" "$RUN" "$check/later/prefix.sha256" "$check/profile" 102 104 2.840184e14
julia --startup-file=no --compiled-modules=existing -t1 -O2 --project="$SOLVER" \
  scripts/cloud_newton_trace.jl --published-pair "$TABLES" "$RUN" "$check/later/prefix.sha256" "$check/trace" 102 2.840184e14
```
