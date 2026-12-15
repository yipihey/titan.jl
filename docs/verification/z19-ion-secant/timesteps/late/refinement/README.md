# How sensitive is the moving chemical transition to the accepted timestep?

Start each experiment independently at the preceding Run 63 checkpoint.
The [three rejected attempts](../README.md) sample reinforcement of
the H₂ log term, cancellation of that term and a change to H⁺.
For each control the first request fails the time error test once.
The accepted step reproduces the entire checkpoint under `h5diff`.
Then split **only the accepted duration** in two and four, matching both
words of the final clock. These are offline tests on the same fixed
100-shell grid. No trial feeds back into the simulation.

## Shell 22

The differences are signed, finer minus preceding level. Position is
relative to the candidate shock at the original accepted endpoint.
At 464 and 468 the shell starts at the shock radius. At 477 it spans
the candidate surface and shock. These are fixed spatial samples,
not the history of a fluid element.

| Step | Species | Δx, 2−1 | Δx, 4−2 | ΔT, 2−1 (K) | ΔT, 4−2 (K) | Shifted log distance, 4 vs 1 |
|---|---|---:|---:|---:|---:|---:|
| [464](464/shock.csv) | H₂ | +1.421e−4 | +2.614e−5 | −0.357 | −0.068 | 0.112 |
| [468](468/shock.csv) | H₂ | +5.703e−5 | +1.548e−5 | −0.429 | −0.117 | 0.125 |
| [477](477/shock.csv) | H⁺ | +1.758e−5 | +6.497e−6 | +4.280 | +1.575 | 0.090 |

The last column is ln[(x₄ + c)/(x₁ + c)] / ε, with c = 0.05 and
ε = 0.005 from the winning row. This measures endpoint separation.
The controller instead measures curvature within a step.
At 477 [x₁ = 0.00356535 and x₄ = 0.00358943](477/quarter-original.csv).
The shift makes a 0.675% relative difference in H⁺ look small on this
scale. At [464](464/quarter-original.csv) the largest absolute ΔT
across the profile is 1.422 K in shell 21, adjacent to the chemical
winner. At [468](468/quarter-original.csv) and 477 the largest
differences are in shell 22. The smaller successive changes support
local temporal convergence in these variables. They cannot establish
shock width, spatial convergence or the accuracy of the full track.

## Work and energy

Including retries, GMRES counts for one, two and four subdivisions are
[166, 136, 195](464/cost.csv), [148, 134, 264](468/cost.csv) and
[175, 155, 238](477/cost.csv). No split step retried. The three
two-part replays used 425 iterations versus 489 for the controls.
They use a duration known only after the retry. This selection cannot
predict the cost of routinely taking smaller steps. The first control
also includes compilation.

All 42 accepted stages needed two gas solves each. The largest relative
and thermal line changes were 1.755 × 10⁻⁸ and 2.566 × 10⁻⁹ or less
against the unchanged 10⁻⁶ limit. A separate check sums absolute
radiation equation defects before cancellation over shells, groups
and stages. Relative to the escaped **H₂ line energy** the sums were
[26.53, 14.90, 37.25](464/budget.csv),
[22.76, 21.09, 23.13](468/budget.csv) and
[31.18, 24.53, 45.98](477/budget.csv). The global ledger imbalance
stayed below 1.8 × 10³⁵ erg in magnitude, with line escape above
10⁴¹ erg. Neither ratio measures local temperature error. The
[conditioning problem](../../../conditioning/README.md) remains
open. Keep the chemistry thresholds unchanged.

## Reproduction

Use the [parent setup](../README.md) through the generation of the
519-step prefix and the same single-threaded solver environment.
Use a fresh output directory. Compare work counts separately from
machine-dependent wall time and allocated bytes. The transition check
requires both stage records and substep checkpoints.

```bash
set -eo pipefail
p=docs/verification/z19-ion-secant/timesteps/late/refinement
d="$OUT/through519"
o="$OUT/ion-shock-split"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S" -e '
include("scripts/refine_cloud_step.jl")
include("scripts/verified_cloud.jl")
using LinearAlgebra
@assert Threads.nthreads()==BLAS.get_num_threads()==1
lit,root,pin,out=ARGS
steps=[464,468,477]
inputs=sort!(unique(vcat(steps.-1,steps)))
verify_cloud_inputs(root,pin,inputs)
tables=replay_tables(lit,root)
mkdir(out)
for k in steps
    refine_cloud_step(tables,root,joinpath(out,string(k)),k,[1,2,4];save_substeps=true,stage_records=true,radiation=true)
end
verify_cloud_inputs(root,pin,inputs)
' "$TABLES" "$Y" "$d/prefix.sha256" "$o"
for k in 464 468 477
do
  t="$o/$k"
  python3 -B test/check_shock_refinement.py "$Y" "$d" "$p/.." "$t" --transition | cmp - "$p/$k/shock.csv"
  python3 -B scripts/refinement_cost.py "$Y" "$t" > "$t/cost.csv"
  cut -d, -f1-8,11 "$t/cost.csv" | cmp - <(cut -d, -f1-8,11 "$p/$k/cost.csv")
  python3 -B test/check_refined_radiation.py "$t" "$d" | cmp - "$p/$k/budget.csv"
  python3 -B scripts/compare_cloud_states.py "$t/bins-4.h5" "$t/bins-1.h5" | cmp - "$p/$k/quarter-original.csv"
  cmp "$t/resolution.csv" "$p/$k/resolution.csv"
  cmp "$t/line-closure.csv" "$p/$k/line-closure.csv"
done
```
