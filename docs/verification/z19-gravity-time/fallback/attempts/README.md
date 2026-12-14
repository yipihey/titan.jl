# Work through the first backward Euler fallback

An independent [replay](replay.log) matched the complete step 174
and 175 checkpoints including the controller. The [stage attribution](stages.csv)
matches the archived solver counts and H₂ closure measurements.
The first predictor needed an extra line transfer in place of a reuse
with a fresh cache. The first call includes compilation. Use the
[original wall times](../solver.csv) when measuring the cost.

## Two halvings and three discarded midpoint solves

The controller tried 327,263,716.62, 163,631,858.31 and 81,815,929.15 s.
Each [midpoint solve](174/solves.csv) used 25 Newton iterations and
23 Cauchy corrections before failing. At the last duration it then
accepted a backward Euler step, without another halving. The recorded
two Newton rejections count the halvings. GMRES took 2,637 iterations
in the discarded attempts and 374 on the accepted step.

All 147 [linear solves](174/linear.csv) on the discarded attempts
reached the requested tolerances. Each attempt had 278 finite
[line search trials](174/trials.csv). In 276 of those trials per
attempt the largest departure from ideal Newton contraction was
the constrained shell 8 energy row of the Lyman–Werner band (row 10).
In each attempt the masked contribution alone exceeded the target
276 times. The unmasked contribution alone met the threshold 232
times. See the [failure table](failures.csv) and [definitions](../../retries/stages/README.md).

At the current iterate the [peak weighted residual](174/iterations.csv)
was usually the *flux* in this same group, row 11. The first two
attempts peaked at node 37 for 23 iterations each. The third peaked
at node 41 for 24 iterations. Both indices follow the replayed layout,
with group 3 energy and flux at 5 + 2 × 3 − 1 and 5 + 2 × 3 respectively.
These weights control numerical convergence. They measure neither
gas heating nor continuum energy loss.

## The following step

At step 175 the first [line refresh](174/closure.csv) changed the
held loss by 1.1911e−4 of the absolute refreshed shell losses in
the L1 norm. The maximum change in units of local mass times sound
speed squared was 1.57476e−5. The second material solve used one
[Cauchy step](174/cauchy.csv), with a weighted residual of 1.21876e−7.
The repeated transfer then passed at 1.53e−13 and 7.06e−12. The
[remaining gas residual](../README.md) is comparable in size to
the first refresh. This shows why convergence of the transfer alone
cannot establish energy balance.

## Reproduce

Use the [same environment](../README.md), a fresh OUT and Bash.
For the original timing observations the trace script was at
`8c1bafc2`. Times vary between runs.

```bash
set -eo pipefail
mkdir "$OUT"
d=docs/verification/z19-gravity-time
p="$d/fallback/attempts"
pin="$OUT/prefix.sha256"
cat "$d"/{startup,continuation,crossing,origin,three-body,retries,formation,line-depth,fallback}/prefix.sha256 > "$pin"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/cloud_retry_trace.jl "$TABLES" "$Z" "$pin" "$OUT/trace" 2.840184e14 174
python3 -B scripts/cloud_retry_cost.py "$Z" "$pin" "$OUT/trace" 174
python3 -B scripts/cloud_retry_cost.py "$Z" "$pin" "$OUT/trace" 174 --failures | cmp - "$p/failures.csv"
python3 -B test/check_cloud_retry_cost.py "$Z" "$pin" "$p" 174
```
