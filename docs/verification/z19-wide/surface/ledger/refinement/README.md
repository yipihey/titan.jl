# Gravity work under timestep refinement

For a smooth trajectory with velocity v in state space, a−b =
−Δt v + O(Δt²) and s−b = −(1−γ)Δt v + O(Δt²). The leading coefficient
of Q(v) in the [temporal term](../README.md#independent-tests) is
B − (1+B)(1−γ)² = 0. The remaining local error is O(Δt³), giving a
second-order error over a fixed elapsed time. The argument assumes
a smooth solution. It does not require the temporal error to have a
fixed sign.

The [replays](gravity.csv) start separately at archived states 228
and 239. For each experiment reproduce the original endpoint exactly,
then return to the same initial state and request 2, 4 and 8 equal
physical intervals. Keep the adaptive controller active and match
both parts of the archived clock. The observer evaluates the archived
equations at accepted states and never alters the state or timestep.
No refined endpoint enters another experiment.

The [summary](summary.csv) sums terms in erg on each matched interval.
Temporal_abs sums absolute values before comparing adjacent levels.
Order_abs is the base-two logarithm of their ratio, a convergence
order when the actual timestep halves. Times are in seconds, central
density in g/cm³, temperature in K and face velocities in cm/s with
positive outward. The [229](229/resolution.csv) and
[240](240/resolution.csv) reports compare the full radial profiles
with the immediately coarser level. The first level compares to
the archived state.

## Results

All 30 steps were accepted without retries. The two reference
endpoints matched the archive exactly. Both refined trajectories
reached the reference clocks.

| Step | Subdivisions | Temporal gravity term (erg) | Order | Imbalance (erg) | Central T (K) |
|---:|---:|---:|---:|---:|---:|
| 229 | 1 | +1.0754e39 | — | +6.234e38 | 6952.87 |
| 229 | 2 | +2.6107e38 | 2.042 | −3.039e38 | 6944.61 |
| 229 | 4 | +6.4237e37 | 2.023 | −7.346e38 | 6942.55 |
| 229 | 8 | +1.5927e37 | 2.012 | −8.865e38 | 6942.04 |
| 240 | 1 | −4.8085e36 | — | −1.442e38 | 9770.76 |
| 240 | 2 | −1.1889e36 | 2.016 | −1.504e38 | 9768.23 |
| 240 | 4 | −2.9569e35 | 2.007 | −1.494e38 | 9767.55 |
| 240 | 8 | −7.3804e34 | 2.002 | −1.867e38 | 9767.38 |

The temporal gravity term converges as predicted. The full gravity
discrepancy also includes errors in mass history and arithmetic.
At 240 with eight subdivisions the full discrepancy is −5.59e34 erg,
so these additional contributions are already appreciable on that
scale. Maximum relative temperature differences from four to eight
subdivisions were 7.43e−5 at 229 and 4.07e−5 at 240.

The total energy imbalance does not converge with refinement here.
At 229 with eight subdivisions the angular storage comparison adds
9.031e38 erg, leaving +1.655e37 erg. At 240 the resulting +3.483e35
erg exceeds the magnitude of the remaining gravity term. The original
rounding problem is still present. These are local convergence tests
on a fixed spatial grid. They cannot bound the accumulated trajectory
error or establish a stellar milestone.

The [229](229/substeps.csv) and [240](240/substeps.csv) timings
include the nonlinear solve and exclude the extra diagnostic pass.
The first call took 341 s including Julia compilation. For the other
29 calls the median was 13.89 s and the median cumulative allocation
was 245 MB. Allocation counts do not measure resident memory. Timing
and allocation columns depend on the environment and are excluded
from byte comparisons.

## Repeat

Use the [original solver and pinned data](../README.md#repeat)
and one Julia thread, with single-threaded numerical libraries.
Use optimization level 2 for the nonlinear solves.

```sh
r="$l/refinement"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/cloud_gravity_refinement.jl "$TABLES" "$RUN" "$p/prefix.sha256" \
  "$tmp/time" 229 240
for f in gravity.csv 229/resolution.csv 240/resolution.csv
do
  cmp "$tmp/time/$f" "$r/$f"
done
python3 -B test/check_gravity_refinement.py "$tmp/time" "$l" | cmp - "$r/summary.csv"
```
