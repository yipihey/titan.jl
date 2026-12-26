# Late momentum failures and Cauchy stagnation

Review **e5f52645** independently against upstream **8439758d**.
This change shortens failed Newton solves. It retains the existing
convergence limits and leaves timestep selection and physics unchanged.
It can cause earlier retries in other states where a later Newton
iteration would have recovered. Verify longer intervals before adoption.

## Evidence

The [history](../cost.csv) identifies a costly interval near step 5045.
Start from the external 300-shell checkpoint 5040, which has zero H₂
levels despite the legacy ALI flag. This is a numerical experiment.
It cannot validate H₂ line transfer or a continuous z = 19 lineage.

The first failure on step 5043 peaks in the H₂ equation at shell 156.
All twelve failed stage solves on step 5045 peak in momentum at face
124, between shells 123 and 124. Eight rejected proposals include
backward Euler fallback attempts. The last stored linearization identifies
the largest weighted row. A dominant row alone cannot identify the
physical cause of a nonlinear failure.

The saved Newton tolerance is 1e−6. A steepest-descent rescue requires
a final residual at most 5e−7. The previous two-update stagnation check
only operated above 1e−5, the looser cap for ordinary Newton steps.
Eight failed solves at 5045 reached 25 iterations each in this interval.
The change preserves the existing criterion of two consecutive scaled
Cauchy corrections below 1e−9. It uses the rescue cap and tests the
updated state for convergence before rejecting. The small correction
threshold is inherited. Its optimal value across regimes remains open.

| Work at step 5045 | Upstream | Standalone patch |
|---|---:|---:|
| Accepted interval (s) | 195455.81046647124 | 195455.81046647124 |
| Newton iterations in accepted attempt | 6 | 6 |
| Newton iterations across all stages | 237 | 82 |
| Cauchy fallbacks | 179 | 24 |
| GMRES iterations | 3714 | 1162 |
| Band assemblies | 232 | 77 |
| Summed stage seconds | 2617.03 | 609.74 |

Across steps 5042–5046, [summed stage time](work.csv) fell from
3155.62 to 1143.82 seconds and GMRES iterations from 5097 to 2545.
This includes failed stages and excludes the first step for compilation.
Each replay used one thread with concurrent work on the laptop. The
timings measure stage calls and vary with system load. The original
history used a different execution environment. The speedup is specific
to this selected interval and dominated by step 5045.

The [control](upstream.txt) and [patch](patched.txt) match the published
step sizes, both clock components, accepted iteration counts, error
estimates and retry counts exactly for steps 5041–5046. Central temperature
and density, the stage sequence and all recorded converged-stage
diagnostics except timing agree between replays. These checks do not
establish full state equality or accuracy under refinement.

The [integrated audit branch](integrated.txt) changes other solver
behavior as well. It takes an additional rejection at 5044 when a
second stage hits 25 iterations with zero Cauchy fallbacks. Later states
are at different times. Exclude this run from the speed comparison.

## Reproduction

Use Julia 1.12.6 and the original RUN and PERF from the
[parent study](../README.md). The first two lines of each trace record
the checkpoint digests. In the audit checkout, use fresh BASE and PATCH
paths with the same instantiated dependency versions.

```sh
git worktree add --detach "$BASE" 8439758d
git worktree add --detach "$PATCH" 8439758d
git diff e5f52645^ e5f52645 | git -C "$PATCH" apply
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
for p in "$BASE" "$PATCH"; do
  julia --project="$p" --startup-file=no -e 'using Pkg; Pkg.instantiate(;allow_autoprecomp=false)'
done
julia --project="$PATCH" --startup-file=no --compiled-modules=existing -t1 -O1 test/test_cauchy_stagnation.jl
for p in "$BASE" "$PATCH"; do
  julia --project="$p" --startup-file=no --compiled-modules=existing -t1 -O1 \
    test/audit_surface_retries.jl "$RUN" 5040 6 > "$p.log"
done
python3 -B scripts/audit_surface_retries.py "$PERF" "$BASE.log" "$PATCH.log" work.csv
```

The checked-in traces retain lines starting with Source, Stage and Step.
For the integrated comparison run the same replay with the audit project
at e5f52645. The comparison script should reject this third trace.
