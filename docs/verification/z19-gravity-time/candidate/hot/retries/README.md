# Which term caused the shock retries?

The [cost record](cost.csv) covers 95 accepted Run 60 steps from the
end of 421 through 516. The eleven rejected attempts were recorded as
error retries. There were no Newton rejections. The [estimator
trace](errors.csv) targets the three retries near the surface change
at 455 and the next two accepted steps after 459. The other eight retries have no such trace.
A fresh process reproduces the entire accepted checkpoint for each
traced step, including both parts of the clock.

Each row gives the largest weighted error in one family on one attempt.
Indices start at one. For u and w they refer to faces, including the
origin. The [independent check](../../../../../../test/check_cloud_error.py)
recomputes each error from its three sampled values, checks the maxima
and retry factors, and matches accepted values against the start, TR
stage and endpoint files. Discarded trial states are sampled during
the replay. They are never used as initial data.

## H₂ in shell 19

In [all eight attempts](winners.csv), the largest error was the H₂
abundance in the same shell. At the five accepted endpoints its inner
face matches the reported candidate surface at 2.425 solar radii and
its outer face matches the accretion shock at 3.140 solar radii.
Between the start of step 455 and the end of 461, the H₂ abundance
fell from 0.1281 to 0.01079. The grid is Eulerian. Both transport and
reactions can contribute to this change.

| Step | Rejected Δt (s) | H₂ estimate | Largest outside chemistry | Accepted Δt (s) | Accepted H₂ estimate |
|---:|---:|---:|---:|---:|---:|
| 455 | 41,213 | 1.219 | 0.392 | 28,849 | 0.514 |
| 458 | 31,274 | 2.298 | 0.781 | 16,506 | 0.472 |
| 459 | 19,807 | 1.253 | 0.301 | 13,865 | 0.579 |

The threshold is 1.2. Temperature in the same shell gave the
largest nonchemical term in all three rejections. Only the peak
species is recorded, so another chemical term could also be large.
The estimator uses the difference of the two successive slopes of
log(x + 0.05) in fractional step time, scaled by (1 − γ)/(3 × 0.005)
at unit shell weight. Here γ = 2 − √2. Doubling the offset on the
same samples reduces the H₂ estimates to 0.819, 1.690 and 0.846.
That sensitivity alone cannot justify changing the offset or predict
acceptance along a different trajectory.

The [physical limits in 5c940226](limits.csv) never activated in any
of the 159 steps from 358 to 516. They could not have prevented
these retries on the observed history. See the [earlier controller
comparison](../../controller/README.md) for the two binding cases.

## Refining the accepted interval at 458

Start all three replays at the archived state after 457 and stop at
the same two-part clock after 458. The original proposal and retry
are replayed for the control. The other calculations subdivide only
the accepted 16,505.75 s interval. Neither tests the state at the
end of the rejected longer proposal. No error limit changed.

| Substeps | T₁₉ (K) | xH₂ in shell 19 | Change from coarser xH₂ | Max absolute change in xH₂ over grid | GMRES |
|---:|---:|---:|---:|---:|---:|
| 1 | 6503.4933 | 0.033265202 | | | 170 |
| 2 | 6503.6655 | 0.033258965 | −6.237 × 10⁻⁶ | 1.090 × 10⁻⁵ | 120 |
| 4 | 6503.7177 | 0.033257077 | −1.888 × 10⁻⁶ | 3.024 × 10⁻⁶ | 222 |

The [shell differences](458/shock.csv) fall by factors of 3.30 in
temperature and 3.30 in abundance. The [whole-grid maxima](458/resolution.csv)
also decrease. The [work count](458/cost.csv) includes the original
failed attempt. The two half steps cost fewer linear iterations than
the control in this interval. These samples cannot establish the
optimal timestep, spatial accuracy or convergence of the full solution.

The hot core remains a separate concern. The [integrated absolute
continuum residual](458/checked.csv) divided by escaping H₂ energy
is 4.03, 3.95 and 4.10. This ratio compares two energy scales and
cannot be interpreted as a relative H₂ flux error. The signed residual
changes sign twice. The [central shell ledger](458/transport.csv)
shows a net H₂ change near −3.96 × 10⁻⁵ but an integrated chemical
contribution of −92.5, +215 and +97.4. The [earlier chemistry
audit](../../refinement/README.md) describes the sensitivity of the
rate cancellation. Do not infer converged rates from close endpoint
abundances. Keep the estimator unchanged while examining how the
solver represents the small differences between large source terms.

## Replay and check

Use the [Run 60 environment](../../README.md), a fresh output folder
and the original solver. These are independent offline experiments.

```bash
set -eo pipefail
p=docs/verification/z19-gravity-time/candidate/hot/retries
d="$OUT/through516"
python3 -B scripts/cloud_prefix.py "$Z" 516 "$d" --extend
tail -95 "$d/prefix.sha256" | cmp - "$p/prefix.sha256"
python3 -B scripts/cloud_cost.py "$d" 421 516 | cmp - "$p/cost.csv"
python3 -B scripts/cloud_step_limits.py "$Z" "$d" 358 516 | cmp - "$p/limits.csv"
for f in diagnostics solver radiation_midpoints
do
  awk -F, 'NR==1 || $1+0>421' "$d/$f.csv" | cmp - "$p/$f.csv"
done
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$G")
t="$OUT/trace"
"${j[@]}" scripts/cloud_error_trace.jl "$TABLES" "$Z" "$d/prefix.sha256" "$t" 455 458 459 460 516
python3 -B test/check_cloud_error.py "$Z" "$d" "$t" > "$t/winners.csv"
cmp "$t/errors.csv" "$p/errors.csv"
cmp "$t/winners.csv" "$p/winners.csv"
f="$OUT/refinement/458"
"${j[@]}" -e '
include("scripts/refine_cloud_step.jl")
include("scripts/verified_cloud.jl")
let (lit,root,pin,out)=ARGS
    verify_cloud_inputs(root,pin,457,458)
    mkdir(out)
    refine_cloud_step(replay_tables(lit,root),root,joinpath(out,"458"),458,[1,2,4];
                      radiation=true,convection=true,save_substeps=true)
    verify_cloud_inputs(root,pin,457,458)
end' "$TABLES" "$Z" "$d/prefix.sha256" "$OUT/refinement"
python3 -B test/check_refined_radiation.py "$f" "$d" | cmp - "$p/458/checked.csv"
python3 -B test/check_cloud_convection.py "$f" --run "$Z" | cmp - "$p/458/transport.csv"
python3 -B test/check_shock_refinement.py "$Z" "$d" "$t" "$f" | cmp - "$p/458/shock.csv"
python3 -B scripts/refinement_cost.py "$Z" "$f" > "$f/cost.csv"
for name in resolution radiation
do
  cmp "$f/$name.csv" "$p/458/$name.csv"
done
```

Wall time and allocation counts in the substep and cost records
depend on the host. The full step includes compilation.
