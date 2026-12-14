# When a comparison clock creates a timestep cliff

These experiments start from the [verified native restart](../release/README.md)
at the time of Run 60 step 335. The reference trajectory supplies
only the subsequent times. Every accepted trial state retains its
own composition, gas, radiation and controller history. The goal
indices in the logs count required output times. Step indices count
all accepted steps. The two trajectories can have different step
indices at the same time.

## Pilot through the time of 339

The [single interval schedule](pilot/single.csv) requests every
archived time. On the way to 338 the proposed 11,499.579658 s
leaves only 0.089223 s. That last step resets the next proposal
to 0.107068 s. Rebuilding it consumes much of the next interval.
Near 339, the difference between two compensated clocks cannot
be taken in a single Float64 step. The exact landing algorithm
halves the remainder several times before landing exactly. The
interval after 338 takes 42 accepted steps.

The [half interval schedule](pilot/half.csv) also requests the
midpoint of every archived interval. At the identical final clock
after 52,339.062811 s, [total work](pilot/work.csv) changes as follows.

| Requested intervals per archived step | Steps | Newton in accepted attempts | GMRES | Line transfers | Rejections | Absolute energy imbalance / H₂ escape |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 46 | 310 | 959 | 185 | 0 | 12.03 ppm |
| 2 | 8 | 107 | 420 | 41 | 0 | 2.76 ppm |

The [central temperatures](pilot/intervals.csv) differ by 1.92 K
at 339. See the [profile differences](pilot/profiles.csv) at all
four shared clocks. The unintended short steps break the nominal
refinement ratio. This experiment establishes a scheduling cost.
It does not give a convergence order or explain a drop in a free
calculation with no intermediate targets.

The single interval pilot was intentionally stopped after landing
on 339. The comparison uses the complete prefix to that point from
both jobs. No subsequent trial step is needed for these results.

## Optional balanced scheduling

In offline comparisons only, `--balanced` divides the remaining
duration equally if one proposed step would leave a shorter final
step. For two steps of fixed total duration this maximizes the
shorter step. Both halves must fit the minimum and the current
proposal and together must produce exactly the requested pair of
clock values. The controller may still reduce or reject either step.
Every cap is recomputed from the current state. The managed solver
and default schedule are unchanged.

## Reproduction

Continue with the [restart environment](../release/README.md).
Use S at `7dafa1ed` and a fresh output directory per trial.

```bash
solver=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S")
"${solver[@]}" test/test_cloud_refinement_cap.jl
for parts in 1 2
do
  "${solver[@]}" scripts/cloud_ion_window.jl "$TABLES" "$Z" "$pin" "$OUT/pilot-$parts" \
    "$n" "$OUT/all-318" 335 339 "$parts"
done
python3 -B test/check_ion_window.py "$Z" "$d" "$n" 335 339 "$OUT/pilot" "$OUT/pilot-1" "$OUT/pilot-2"
for key in work intervals profiles
do
  cmp "$OUT/pilot/$key.csv" "$p/schedule/pilot/$key.csv"
done
```
