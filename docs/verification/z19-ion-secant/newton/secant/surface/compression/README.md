# Isolating the compression limit in 5c940226

Over the [first survey](../../collapse/limits.csv) and the
[surface survey](../limits.csv), the extra bound on the next
proposal is stricter only at step 276. The limit is 0.35 divided by
the magnitude of the last change in log density, with a lower
factor of 0.25. It requires converging face velocities and the
commit's temperature, density and column cuts. The tested solver
keeps all of its other limits and original acceptance criteria.

## Replaying the first affected step

Both [attempts](steps.csv) start from the same checkpoint at 276
with fresh workspaces. The original reproduces the entire managed
state at 277, including controller and clock. The new limit comes
from shell 1.

| Step 277 | Proposed s | Accepted s | Accepted error | Error retries | GMRES | H₂ transfers |
|---|---:|---:|---:|---:|---:|---:|
| Original | 42,355 | 29,648 | 0.518 | 1 | 112 | 12 |
| Compression limit | 40,446 | 40,446 | 1.130 | 0 | 67 | 6 |

The accepted estimate of 1.130 is above the nominal target of
one and within the existing acceptance limit of 1.2. The changed
proposal advances farther, making these two endpoints unsuitable
for comparing accuracy.

## At exactly the same physical time

A [continuous trial](sequence.csv) changes only the first proposal
and lands at both words of the original step 280 clock. The four
accepted steps cover 119,688.336 s. The original had one discarded
attempt. The trial had none, with [all GMRES work](work.csv)
falling from 299 to 271 iterations. Transfers fell from 26 to 21
despite one additional cold transfer on the trial. The accepted
estimates for the first two steps are 1.130 and 1.159. The last
duration is shortened to hit the reference time. The sum of
absolute energy imbalances divided by escaped H₂ energy rises
from 3.56 × 10⁻⁷ to 4.06 × 10⁻⁷.

The [endpoint comparison](profiles.csv) finds differences up to
3.479 K, 0.119% in density and 1.105 × 10⁻⁴ in H₂ fraction. The
largest changes in bulk and convective speed are 352.4 and
7.511 cm/s or less. The latter is 1.274% of the peak reference
convective speed. Group 6 radiation energy differs by 2.60% of
its peak, only 1.11 × 10⁻²⁵ erg/cm³ in absolute units. These
measure sensitivity to the changed time grid. They do not establish
accuracy. A single useful intervention cannot justify a global
threshold or the full bundle of solver changes. The [older Run 60
pair](../../../../../z19-gravity-time/candidate/controller/README.md)
also includes a case that still required a retry.

The [half- and quarter-step comparisons](refinement/README.md)
show that the cap improves temperature and bulk velocity agreement
but worsens density and convective speed agreement.

## What drove the rejections?

The [original estimator trace](errors.csv) replays all accepted
states and the two discarded attempts over 275–283. It identifies
the largest term of each family, using the original scale and
weight. Values above 1.2 cause an error retry.

| Original attempt | Peak H₂ | Shell | Density | Temperature | Convection speed |
|---|---:|---:|---:|---:|---:|
| 277 discarded | 1.2750 | 6 | 1.1475 | 0.5858 | 0.0030 |
| 277 accepted | 0.5168 | 6 | 0.5176 | 0.2415 | 0.0016 |
| 282 discarded | 2.2471 | 12 | 0.5812 | 0.3564 | 0.0155 |
| 282 accepted | 0.5434 | 12 | 0.1525 | 0.1316 | 0.0045 |

Both discarded proposals failed on molecular abundance. At 277,
the density bound helped indirectly. At 282, even a doubled
abundance offset in the [fixed-state sensitivity](winners.csv)
would leave the indicator at 1.735. The limiting shells and
components change rapidly. The existing convection limit at 281
was stricter than the proposed compression limit. A predictor
based exclusively on central density has no reason to anticipate
this migrating chemical constraint. All tests retain the original
abundance offset and error criteria.

## Reproduction

Use the [Run 63 environment](../../README.md), a new OUT and the
[verified prefix at 283](../README.md). This uses the original
solver to evolve the bounded first proposal. The Python audit obtains
the compression criterion independently from the previous two states.

```bash
p=docs/verification/z19-ion-secant/newton/secant/surface/compression
d="$OUT/through283"
o="$OUT/density276"
python3 -B test/test_cloud_step_limits.py
"${j[@]}" -e '
include("scripts/cloud_density_cap.jl")
let (lit,root,pin,out) = ARGS
    compare_density_cap(lit,root,pin,out,[276])
    _,cfg,_ = Experiment.restore(root;exact_runtime=true)
    current=archived_cloud_state(root,cfg,276)
    cap,zone=density_cap(archived_cloud_state(root,cfg,275),current)
    zone==1 && current.dt*(cap/current.dt)==cap || error("Inexact compression cap")
    growth_window(lit,root,pin,joinpath(out,"276"),276,280,cap/current.dt)
end' "$TABLES" "$Y" "$d/prefix.sha256" "$o"
python3 -B test/check_growth_window.py --density "$Y" "$d" "$o" 276 "$o/check"
cmp "$o/steps.csv" "$p/steps.csv"
cmp "$o/276/sequence.csv" "$p/sequence.csv"
cmp "$o/check/profiles.csv" "$p/profiles.csv"
cmp "$o/check/work.csv" "$p/work.csv"
e="$OUT/error283"
"${j[@]}" scripts/cloud_error_trace.jl "$TABLES" "$Y" "$d/prefix.sha256" "$e" {275..283}
cmp "$e/errors.csv" "$p/errors.csv"
python3 -B test/check_cloud_error.py "$Y" "$d" "$e" | cmp - "$p/winners.csv"
```
