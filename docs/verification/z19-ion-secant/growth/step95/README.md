# A smaller proposal after Run 63 step 94

At 94, [stage counts](h2_stages.csv) are 15 and 13. The existing
controller kept the same duration despite a local error of 0.3702.
The maximum stage count and the outgoing factor imply a Cauchy
correction under the original rule. The [growth screen](bounds.csv)
gives a factor of 0.90 under `5c940226` for every assignment consistent
with these data. No [thermal or density limit](limits.csv) binds.

## One proposal

Both [trials](steps.csv) use fresh workspaces from checkpoint 94.
The control reproduces the complete original state at 95 including
its retry and controller history. The changed proposal passes on
the first attempt, advancing 1.8 times the original accepted duration
with 512 instead of 1,858 linear iterations. These endpoints have
different physical times. The error estimates are 0.397 and 0.111
respectively.

## Cost at equal time

A third replay applies the smaller initial proposal again and
advances with the original controller to the exact two-part clock
of 98. Both paths span 38,045,890,042.08924 s. The [independent
check](../../../../../test/check_growth_window.py) verifies every
trial clock and stored proposal, retry increments, the first step
against the one-proposal result, and both energy ledgers.

| Path | Steps | Newton retries | Accepted Newton | All GMRES | Transfers | Absolute imbalance / H₂ escape | Time in advances |
|---|---:|---:|---:|---:|---:|---:|---:|
| [Original](solver.csv) | 4 | 3 | 125 | 6,661 | 28 | 20.30 ppm | 325.6 s |
| [Smaller first proposal](sequence.csv) | 6 | 1 | 164 | 4,897 | 35 | 22.30 ppm | 230.8 s |

The [cost measurements](trial-cost.csv) have no reported compilation
during the six steps. Timings exclude initialization and output.
They are single measurements on a shared host. The trial starts
with one extra cold transfer. The [work comparison](work.csv)
includes discarded attempts. The largest [profile differences](profiles.csv)
are 0.0895 K in shell 53, 0.00774% in density and 7.98 × 10⁻⁶ in
H₂ fraction or less. Escaped H₂ energy increased by 75.6 ppm.

A single reduction can help near a costly Newton failure. However,
the target clock shortened the second trial proposal from
1.957 × 10¹⁰ s to 9.240 × 10⁹ s to leave an exactly representable
remainder. It also affected the third and final advances. The 26.5%
reduction in GMRES work and 29.1% lower elapsed time include this
scheduling effect. They cannot be attributed to the growth rule
alone. The larger step did not reduce the total number of accepted
Newton iterations.

## Implications

At 91, just before another Newton retry, the same rule would leave
the proposal unchanged. From 99 through 103 it would reduce every
outgoing proposal. Only the last was followed by a retry. The
[earlier tests](../../../z19-gravity-time/candidate/controller/README.md)
also found that repeatedly holding or shrinking growth can increase
total work or timestep reversals. Keep the production controller
unchanged and distinguish nonlinear work, transfer count and time
error in future experiments.

## Reproduction

Use the [Run 63 setup](../../README.md). Run two identical
acceptance policies from the same checkpoint. Only the next
duration can be shorter in the trial. Run from the verification
checkout using the clean solver S.

```bash
d="$OUT/ion-through108"
t="$OUT/taper95"
python3 -B scripts/cloud_prefix.py "$Y" 108 "$d" --extend
python3 -B scripts/cloud_step_limits.py "$Y" "$d" 89 108 > "$d/limits.csv"
python3 -B test/check_step_growth.py "$d" --bounds > "$d/bounds.csv"
python3 -B scripts/cloud_cost.py "$d" 88 98 108 > "$d/cost.csv"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S" -e '
include("scripts/cloud_density_cap.jl")
let (lit,root,pin,out)=ARGS
    compare_density_cap(lit,root,pin,out,[94];factors=Dict(94=>0.9))
    growth_window(lit,root,pin,joinpath(out,"94"),94,98,0.9)
end' "$TABLES" "$Y" "$d/prefix.sha256" "$t"
python3 -B test/check_growth_window.py --recorded "$Y" "$d" "$t" 94 "$OUT/checked95"
```

The actual trials used the original pinned prefix through 98. The
longer prefix reproduces the same checks and adds the later screen.
