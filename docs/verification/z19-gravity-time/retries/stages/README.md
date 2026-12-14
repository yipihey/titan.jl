# Why steps 140 and 151 retried

The [instrumented replay](replay.log) reproduces all fields of Run 60
steps 139, 140, 150 and 151 exactly, including the controller. Two
independent pairs start from steps 138 and 149. The first step in
each pair rebuilds the line cache. This costs one additional transfer
in place of a reuse. Every count including reuses matches in the second
step. These offline measurements leave the live calculation unchanged.

## Cost of discarded attempts

| Step | Attempts | GMRES on discarded attempts | GMRES on accepted attempt | H₂ transfers discarded / accepted | Material / transfer time (s) |
|---|---:|---:|---:|---:|---:|
| 140 | 3 | 2,571 | 740 | 8 / 6 | 127.69 / 19.11 |
| 151 | 2 | 1,732 | 1,278 | 3 / 6 | 109.55 / 12.22 |

The [stage table](stages.csv) accumulates material Newton solves
and calls to `_transfer!` separately. Times include instrumentation,
exclude the other driver work and vary with host load. Compilation
affects the first step. Use the original [140](../solver.csv) and
[151](../../formation/solver.csv) timing records for production cost.
The original Newton counts cover accepted attempts only. GMRES and
transfer counts include all attempts.

All three discarded attempts completed their midpoint solves.
**Each failed in an endpoint material solve.** The first attempt
at 140 failed after updating the H₂ field once at the endpoint.
The other two failures preceded the first endpoint refresh.
None exhausted the outer line iteration budget. H₂ remains coupled
to the material equations, so these timings cannot isolate the total
cost of molecular physics.

## Which equations oppose the trial corrections?

GMRES holds some unknowns fixed near constraints and omits the
corresponding rows from its weighted objective. The nonlinear line
search measures the full residual. The [failure table](failures.csv)
splits that trial norm along the same mask. Combining the two pieces
by quadrature reproduces the measured norm to within 2.74e−15
relative across the failed solves. The table counts trials relative
to the Armijo threshold. Other convergence tests still apply.

- At step 140, attempt 1, solve 8, all 50 linear solves reached their
  requested targets. All 300 damped trials would be below the threshold
  on unmasked rows alone. The masked contribution alone exceeds the
  threshold in 275. The largest component of the departure from ideal
  Newton contraction, `R(trial) − (1−α) R(start)` in frozen weights,
  belongs to the masked shell 15 Lyman–Werner energy row in all 300.
  All 25 iterations took a Cauchy fallback. The peak weighted residual
  in shell 3 changed from 8.225997e−6 to 8.225942e−6.
- At step 140, attempt 2, solve 11, no Cauchy trial achieved strict
  descent. The norm was 1.0049447271534854e−6 before and after all
  twelve Cauchy trials. The computed sufficient decrease was below
  the floating-point spacing of the squared objective.
- At step 151, attempt 1, solve 7, all 49 linear solves reached their
  targets. The largest residual before the trial was first gas energy,
  then group 2, then infrared energy at shell 59 for 23 iterations.
  The largest departure during the trial was in group 3 in 274 of
  275 trials, including shell 18 in 264. Only 77 trials were below
  the threshold on unmasked rows alone. This failure involves other
  equations too.

The layout in the log gives energy index `5 + 2g − 1`, hence row
10 is group 3. See the archived solver's `src/Constants.jl` and
`src/hydro/Residuals.jl`. These weighted departures do not measure
physical heating or identify a defect in the H₂ lines. Some successful
material solves also used corrections whose linear residual estimates
missed their targets. The GMRES success flag by itself establishes
only a finite result. A [previous full-row experiment](../../../z19-wide/three-body/profile/README.md)
increased cost and energy imbalance at fixed durations. No tolerance,
equation or acceptance rule changed here.
The [scratch projection](projection/README.md) evaluates a second
direction only where the original Newton search reached a fallback.

## Reproduce

Set Z, SOLVER and TABLES as in [Run 60](../../README.md). Use a fresh
OUT in Bash. The original run of this diagnostic used the same hashes
through 151 and a shorter manifest ending at that step. Use the longer
manifest below to verify against the [archived pairs](139/solves.csv)
and [second replay](150/solves.csv). Repeated timings can differ.

```bash
set -eo pipefail
d=docs/verification/z19-gravity-time
p="$d/retries/stages"
mkdir "$OUT"
pin="$OUT/prefix.sha256"
trace="$OUT/trace"
cat "$d"/{startup,continuation,crossing,origin,three-body,retries,formation}/prefix.sha256 > "$pin"
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_CPU_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/cloud_retry_trace.jl "$TABLES" "$Z" "$pin" "$trace" 2.840184e14 139 150
for k in 139 150
do
  python3 -B test/check_cloud_retry_cost.py "$Z" "$pin" "$trace" "$k"
done
python3 -B scripts/cloud_retry_cost.py "$Z" "$pin" "$trace" 139 150 > "$OUT/stages.csv"
python3 -B scripts/cloud_retry_cost.py "$Z" "$pin" "$trace" 139 150 --failures | cmp - "$p/failures.csv"
cut -d, -f1-15 "$OUT/stages.csv" | cmp - <(cut -d, -f1-15 "$p/stages.csv")
```
