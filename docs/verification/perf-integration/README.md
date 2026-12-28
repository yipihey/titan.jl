# Upstream performance audit through 6a6ff9a5

[The audit through 7a3b90d2](dc770cd2/README.md) covers compilation, execution, tests and late restart behavior.

The titan-v2-perf checkout followed v2-unified-pisn, merged into main.
The comparison uses science-upstream-audit c8191dd5 and integrated d193fb8e.
These are experimental branches of a fixed 209-zone Run 110 checkpoint.
The ongoing lineage retains its own solver f441d875. Earlier changes between
that solver and c8191dd5 affect H₂ in shell 65. At the same proposed first
step its endpoint fraction was 0.01402938 versus 0.01412574. The integration
comparison below isolates the later changes.

## Cost and agreement

Two Julia threads, one BLAS thread, Julia 1.12.6, existing package caches,
sequential runs. Both advanced 2462.8640844123693 s with 111 Newton iterations,
40 H₂ transfers and zero rejected attempts. The final step was capped at the
target. The physical endpoint offset is zero in units of the initial central
free-fall time. These data cover just one short interval.

| Steps 956–964 | oldlong | newlong |
|---|---:|---:|
| Physical seconds | 2292.407 | 2292.407 |
| Solver wall seconds | 477.589 | 465.916 |
| Physical seconds per solver second | 4.800 | 4.920 |
| Allocated GB (cumulative) | 20.205 | 17.462 |
| GC seconds | 1.436 | 0.934 |
| GMRES iterations | 481 | 472 |
| Whole-process peak RSS in GB | 4.493 | 3.889 |

The first step (955) includes compilation and initialization. Including it gives
565.445 versus 522.946 solver seconds. The warm 2.4% wall reduction is small
enough to need repeats across regimes. Caches matter. An exploratory run
during precompilation peaked at 25.9 GB. Precompile before measuring.
A separate four-step comparison exaggerated the gain when one baseline
step incurred extra allocations. Avoid projecting a speedup to stellar ages.

[Equal-time differences](endpoint.csv) compare oldlong to newlong at step 964.
Largest absolute changes were 1.10e-10 K in temperature, 5.45e-9 cm/s in
velocity and 4.47e-14 in H₂ populations. The relative sup error in radiation
flux was 1.03e-12. Low parts are floating-point compensation terms and their
relative changes alone do not measure physical error. [Thread comparison](threads.csv)
covers final1 and final2 through 136594465395250 s, step 958, one and two
threads. All 51 reported fields were identical. These are local consistency
checks, with no claim of convergence through later evolution.

## Decisions

* Retain small pivoted LU, masked column solves, lazy metal storage, derivative
  compression, cached atomic rates, warm block scaling and parallel assembly.
  Divide directly for subnormal pivots to prevent reciprocal overflow.
* Keep positive trace metals. Avoid the upstream abundance ramp that changed
  the EOS. Keep exact Schur column selection. Approximate selection classified
  20 columns as passive instead of 19. Preserve trace production and fixed
  Arnoldi weights. The earlier combination failed 12 trace wake assertions.
* Keep the default VEF chemistry stage, ledger and inverse guess consistent.
  Nonlinear simplex interpolation caused a He++ error estimate of 16.56 even
  at the 1e-6 s floor in the stratified burning test. Restoring linear VEF
  interpolation allowed backward Euler fallback. Keep nonlinear interpolation
  confined to experimental M1. Retain the established GMRES and line search
  controls, one stagnation counter and existing fast-flow surface guards.
* Exclude the Padé LW approximation. Even the candidate with full LW
  quadrature plus reorganized opacity evaluation failed the exact H₂
  population replay on loading step 954. Restore the earlier opacity path
  without relaxing the check. The precise arithmetic source remains open.
* Use direct division by kT in the atomic cache. Reciprocal multiplication
  failed the Run 104 shell 21 near-balance reference by 6.05e-6 against a
  rounding bound of 1.53e-10. The original precision test passes again.
* The merged tree contains upstream front closures and optional M1, plus
  opt-in chemistry tolerance scaling (default one). The ABN02 comparison
  uses VEF and unchanged inputs. Late front evolution still needs validation.

## Reproduction

Use separate clean worktrees at the revisions above and the matching Julia
environment. PIN is the archived Run 110 step 954 experiment directory.
Its ck/ck_000000954.h5 SHA-256 is
`edfb7ece2c30638130f2a356eb925b23d09164e4c258b23a6164ded98c9d35d7`.
LIT contains the verified H2lines and H2coll tables. These external inputs
and checkpoints are local. Set OUT to a fresh absolute path for each run.
Run the integrated version first, then the baseline.

```sh
export JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
julia --startup-file=no --project=. -e 'using Titan'
bin/titan branch "$PIN" --out "$OUT" --existing-cache --h2-tables "$LIT" \
  --every 1 --snap 1 --steps 15 --until 136594465397000 --wall 3600
python3 -B scripts/compare_cloud_states.py "$OLD/ck/ck_000000964.h5" \
  "$NEW/ck/ck_000000964.h5" > endpoint.csv
```

CSV files named after the runs are solver.csv copies. For final1 and final2
set JULIA_NUM_THREADS to 1 and 2 respectively and use --steps 5 --until
136594465395250. Compare step 958 using the same Python script.

Single-thread verification on d193fb8e passed smoke, workflow, solver
(12798 assertions), production (522), a fresh two-step Eulerian run and
status, and 31 Explorer server tests. Additional direct Julia tests covered
small LU and trace carbon, Rosseland tails, cloud eddy opacity, surface
weights, M1, front closure, columns, atomic and response derivatives,
Explorer frames and Cauchy stagnation.

[Opaque H₂ core audit](opaque/README.md) tests upstream angular sampling and a single-workspace alternative in four coupled steps.
