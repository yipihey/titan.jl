# Which parts of 5c940226 apply to the coupled cloud?

The comparison uses commit `5c940226` on `v2-prod-perf` and Run 60 at
`f9eb08e3`. Their common ancestor is `b2dc1a55`. The former calls
Newton directly in TR-BDF2. In the latter each stage can solve the gas
equations many times as the H₂ field is refreshed. No part of this
comparison changes the managed solver or the checkpoints.
The [later screen](late/README.md) covers the remaining 307
accepted steps through Run 60's stop at 664.

## Controller

The [one-step comparison](growth.csv) reproduces four actual outgoing
factors from their accepted error estimates, previous errors and
[traced](../../line-work/krylov/README.md) [solve counts](../../retries/stages/README.md).
The proposed factor applies the other branch's high-work rule to the
same stage counts and states. Only the *following* proposal is affected.

| Accepted step | Max Newton in a stage | Max in one gas solve | Original next Δt / Δt | Proposed | Newton rejections on following original step |
|---:|---:|---:|---:|---:|---:|
| 139 | 19 | 16 | 1.20 | 0.90 | 2 |
| 150 | 18 | 12 | 1.35 | 0.85 | 1 |
| 265 | 50 | 13 | 1.00 | 0.85 | 0 |
| 266 | 56 | 14 | 0.75 | 0.85 | 0 |

At 139 there was one Cauchy correction. At 150 a small local time
error allowed 35% growth despite a difficult solve. Restraining growth
after such a step helped in two selected intervals below. At 266 the other rule
allows a 13.3% longer next proposal because it raises the minimum cap
from 0.75 to 0.85. A stage sum conflates two sources of work. Record
the maximum Newton count in *one* gas solve and the number of transfer
iterations separately. Compare both at fixed physical times, including
all discarded attempts. Reducing the average step size alone can reduce
the rejected fraction while increasing total work.

### Paired trials and cost at equal physical time

The [one-step trials](proposals.csv) change the upper bound on just
the first proposal after 139 and 150. The factor is calculated using
the original stage counts. Each control reproduces the entire next
accepted state with a fresh workspace. Each smaller proposal passes
on the first attempt. At 140 it advances three times the original
accepted duration, at 151 about 1.26 times.

The [continuous trials](windows/work.csv) independently repeat those
first proposals. After that the original controller runs until the
two-part clock of the fourth following archived step. The last step
is capped at the comparison time. Both controls use the original
managed history. Work includes discarded attempts. The cold trials
compute an initial line transfer that the live run reused.

| Interval | Steps | Newton rejections | GMRES | Transfers | Maximum ΔT (K) | Maximum absolute ΔxH₂ |
|---|---:|---:|---:|---:|---:|---:|
| [139 to 143](windows/139.csv) | 4 → 2 | 2 → 0 | 6,547 → 1,689 | 29 → 11 | 0.0111 | 1.31 × 10⁻⁶ |
| [150 to 154](windows/150.csv) | 4 → 2 | 2 → 0 | 7,653 → 2,631 | 28 → 11 | 0.00152 | 1.84 × 10⁻⁶ |

These are work counts. Wall time includes compilation in the first
trial. Maximum relative density differences are 1.014 × 10⁻⁵ or
less. H₂ escape increased by 14.6 and 17.5 parts per million.
The sum of absolute step energy imbalances divided by total H₂
escape increased from 7.52 to 20.1 parts per million in the first
interval and from 0.0395 to 0.125 in the second. The original
trajectory has its own discretization error. Taking larger
accepted steps can trade accuracy for lower work.

### How often would this change a step?

The [screen](exposure.csv) selects 150 unretried TR-BDF2 steps with
positive local error below 0.15, growth chosen by the controller,
no extra line calls and a following step through 357. Excluding extra
calls avoids counting failed endpoint solves in the stage maximum.
At least 31 Newton iterations across two stages imply at least 16
in one. In that case the proposed growth factor cannot exceed 15/16
even if the Cauchy flag is unknown. Of 66 steps that must get smaller
proposals by this test, 20 had Newton rejections on the next original
step and 46 did not. Other steps may also change. The screen cannot
predict retries along the changed trajectory.

The two windows were chosen for known failures. Both benefit from
avoiding a large increase after a costly low-error step. They provide
no evidence for raising the cap at 266 or for shrinking all steps
with many H₂ refreshes.

### Repeating the growth rule

Both [trials](series/work.csv) reproduced step 136 exactly from 135.
After this warmup the solver advanced to the original two-part clock
at 143, a duration of 7,164,629,972.659474 s. Each step used its own
stage counts and error. On a step with no retries, error between zero
and 0.15 and at least 16 Newton iterations in one stage, limit the
*next* growth factor. The [hold trial](series/hold-decisions.csv) caps
it at one. The [shrink trial](series/shrink-decisions.csv) uses 0.90
after a Cauchy step, otherwise 15 divided by the larger stage count
bounded to [0.85, 0.95]. This isolates one part of 5c940226. All
other limits, physics and acceptance tests remain active.

| Path | Steps | Newton retries | GMRES | H₂ transfers | Largest drop | Reversals | Total log variation |
|---|---:|---:|---:|---:|---:|---:|---:|
| Original | 7 | 2 | 9,556 | 44 | 70% | 2 | 2.233 |
| [Hold](series/hold-sequence.csv) | 18 | 3 | 20,296 | 99 | 50% | 2 | 1.751 |
| [Shrink](series/shrink-sequence.csv) | 10 | 1 | 9,017 | 54 | 55% | 4 | 1.824 |

The last three columns start with the accepted Δt at 136 and end
before the first proposal shortened to hit the target. Reversals count
direction changes across nonzero increments. Variation sums absolute
log ratios of successive durations. Work includes the landing and all
retries. Shrink needed one short landing step. Hold failed once on
the capped proposal and took two steps to land. Even excluding both
of these, hold used 17,708 GMRES iterations. The hold trial exceeded
the original budget of twice the reference step count. A [cold
restart](series/restart.csv) from trial step 149 reproduced 150
exactly, then continued. Its work includes one extra transfer to
initialize the field. Timings include compilation on restart.

Maximum [profile differences](series/profiles.csv) from the original
were 0.0213 K and 2.93 × 10⁻⁶ in H₂ abundance or less. The summed
absolute energy imbalance divided by H₂ escape fell from 19.68 parts
per million to 3.41 with hold and 8.77 with shrink. The reference
also has time discretization error. Neither measurement establishes
absolute accuracy. Shrink reduced GMRES work by 5.6% while increasing
transfers by 22.7% and doubling reversals. Keep the original controller.
To address the peak at 266, prioritize reducing [repeated gas
solves](../../line-work/README.md) and keep the line closure tests.

### Physical limits

The [shell survey](limits.csv) uses every original checkpoint through
357. It reproduces the original temperature cap and independently
computes the wider temperature window, lower density and column cuts,
and new compression rule in 5c940226. Factors apply to the current
accepted timestep. A blank indicates an inactive cap. The final
`capped` column retains the original controller and applies only the
additional physical limits to TR-BDF2 steps.

* Neither temperature cap triggers. At step 266 even the hottest cell
  is only 1,240 K, below the common 2,800 K threshold.
* The density rule triggers on ten steps, always in shell 1. The
  existing controller is stricter on eight. Only the proposals after
  330 and 335 decrease, by 4.29% and 6.79%. Both following original
  steps had an error rejection. This alone cannot show whether the
  smaller proposals would have passed.
* This rule measures the absolute log density change at a fixed radius
  when the velocity decreases outwards. A smooth spherical inflow can
  satisfy it. It does not locate a shock, test the divergence of the
  spherical velocity, or guarantee a bound on the next density change.
  The constants are taken from the comparison commit for this experiment.

## Replaying both binding density caps

The [paired replays](density.csv) start from fresh workspaces using
the original solver. Both controls reproduce the entire saved state
including retries, controller history and the two-part clock. Each
trial changes only the upper bound on the next timestep. The independent
Julia calculation selected the same proposals as the Python survey.
The original error acceptance limit of 1.2 is unchanged.

| Step | Proposal (s) | Accepted (s) | Error estimate | Error retries | Newton in accepted attempt | All GMRES | Transfers |
|---|---:|---:|---:|---:|---:|---:|---:|
| 331 original | 43,414 | 30,390 | 0.521 | 1 | 16 | 132 | 12 |
| 331 capped | 41,550 | 41,550 | 1.099 | 0 | 17 | 77 | 6 |
| 336 original | 25,160 | 12,673 | 0.519 | 1 | 14 | 122 | 12 |
| 336 capped | 23,452 | 12,848 | 0.534 | 1 | 14 | 125 | 12 |

At 331 the smaller proposal advances 36.7% further with 41.7% fewer
linear iterations. Its error estimate exceeds the nominal target of
one. At 336 the paired runs both reject once. Transfer counts include
the initial cold field. The trial endpoints occur at different times,
so these comparisons measure controller behavior only. They cannot
establish equal accuracy or wall time at a shared endpoint. Keep the
rule experimental. The observed constraints first affect the central
collapse well after the peak in H₂ iteration count.

## Other changes

* **Cross-stage reuse.** Retrying an endpoint with reuse disabled is
  useful only when a reused correction affected its trajectory. Preserve
  this idea with a flag accumulated across all gas solves in that stage.
  A later refresh resets a per-Newton flag. Also verify that a cold
  retry sees the same line cache and predictors before removing it.
  Reuse was already ineligible at 266 because the first stage exceeded
  ten iterations. The [trace](../../line-work/krylov/stages.csv)
  confirms zero reused calls.
* **Active set.** Test the stricter residual cap of 0.05 times the
  requested tolerance separately. It prevents the allowed residual on
  a constrained variable from growing with another row's large error.
  The new Wien-tail rule also suppresses large *positive* corrections.
  A small current radiation weight cannot show that an emerging source
  is negligible. Check signed group budgets and release from the floor
  before adopting this rule or the relaxed Jacobian reuse rule.
* **Fallback.** The change postpones backward Euler from two to four
  prior Newton rejections and removes three subsequent forced BE steps.
  [Step 174](../../fallback/attempts/README.md) already took three
  failed TR attempts. Compare the total work and physical error through
  178 before delaying fallback. Keep radiation rejections distinct.
* **Convection.** The centered gradient replaces an older sum of
  squared one-sided gradients. Run 60 already uses the conservative
  shared flux from `c4436d2f` with stage evaluation from `6a16ebfa`.
  With positive geometry, coefficients and speeds the diffusion
  contribution to the central speed Jacobian diagonal is nonnegative
  at fixed background. The two neighboring speeds multiply the
  respective positive diffusion coefficients. A centered square alone
  would not preserve that flux identity. All speeds w are zero at 266.
* **Nuclear mixing.** The trial isotope solve uses upwind advection in
  its block tridiagonal approximation, then evaluates the full nonlinear
  residual with limited advection. Retain the full recheck if this is
  tested. Share the continuity kernel and reuse scratch storage instead
  of copying the nuclear equations and allocating matrices at each
  rescue. The cloud's hottest accepted shell through 357 is 43,595 K,
  below the 100,000 K network threshold. Mixing can still operate.
  First require a trace showing that isotope rows alone prevent descent.

## Radiation retries

At steps 347 and 353 a [midpoint test](radiation_midpoints.csv)
rejected proposals with positive continuum excesses of 335 and 0.190
times the local shell mass times sound speed squared. The limit is
0.005. Both retries passed after halving. The incoming step proposals
were 12,000.90 and 4,026.15 s. The new compression rule would not have
changed them. These two retries account for all [rejections](cost.csv)
across steps 342–357. The [gross integrated continuum residual](radiation_budget.csv)
divided by [absolute H₂ escape](lines.csv) was 0.0340 at 347 and
0.400 at 357. This diagnostic adds magnitudes before cancellation.
The midpoint test measures only the excess remaining at zero radiation
energy with other terms frozen. Passing it does not guarantee accuracy
of the full radiation equations. The energy ratio compares scales.
It cannot estimate the relative error in the H₂ luminosity.

## Reproduce

Use the [candidate environment](../README.md) and a new output directory.
The shell comparison checks every input file digest including the initial
checkpoint. The growth check reads the archived material solves.

```bash
set -eo pipefail
p=docs/verification/z19-gravity-time/candidate/controller
d="$OUT/through357"
python3 -B scripts/cloud_prefix.py "$Z" 357 "$d" --extend
tail -16 "$d/prefix.sha256" | cmp - "$p/prefix.sha256"
python3 -B scripts/cloud_step_limits.py "$Z" "$d" 1 357 > "$d/limits.csv"
cmp "$d/limits.csv" "$p/limits.csv"
python3 -B test/check_step_growth.py "$d" | cmp - "$p/growth.csv"
python3 -B test/check_step_growth.py "$d" --exposure | cmp - "$p/exposure.csv"
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$G")
"${j[@]}" scripts/cloud_density_cap.jl "$TABLES" "$Z" "$d/prefix.sha256" "$OUT/proposals" 139=0.90 150=0.85
cmp "$OUT/proposals/steps.csv" "$p/proposals.csv"
mkdir "$OUT/windows"
"${j[@]}" -e '
include("scripts/cloud_density_cap.jl")
let (lit,root,pin,out)=ARGS
    for (k,stop,factor) in ((139,143,0.9),(150,154,0.85))
        growth_window(lit,root,pin,joinpath(out,string(k)),k,stop,factor)
    end
end' "$TABLES" "$Z" "$d/prefix.sha256" "$OUT/windows"
python3 -B test/check_growth_window.py "$Z" "$d" "$OUT/windows" "$OUT/proposals/steps.csv" "$OUT/checked"
for k in 139 150
do
  cmp "$OUT/windows/$k/sequence.csv" "$p/windows/$k-sequence.csv"
  cmp "$OUT/checked/$k.csv" "$p/windows/$k.csv"
done
cmp "$OUT/checked/work.csv" "$p/windows/work.csv"
d="$OUT/through357"
series() {
  "${j[@]}" scripts/cloud_growth_series.jl "$TABLES" "$Z" "$d/prefix.sha256" "$1" 136 143 "${@:2}"
}
series "$OUT/shrink" shrink
series "$OUT/pause" hold --pause
series "$OUT/hold" hold "$OUT/pause"
h5diff -q "$OUT/pause/trial-150.h5" "$OUT/hold/trial-150.h5"
python3 -B test/check_growth_window.py --series "$Z" "$d" "$OUT/hold" "$OUT/shrink" "$OUT/series"
for f in work profiles
do
  cmp "$OUT/series/$f.csv" "$p/series/$f.csv"
done
for arm in hold shrink
do
  for f in decisions sequence radiation
  do
    cmp "$OUT/$arm/$f.csv" "$p/series/$arm-$f.csv"
  done
done
python3 -B test/test_cloud_step_limits.py
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$G" \
  scripts/cloud_density_cap.jl "$TABLES" "$Z" "$d/prefix.sha256" "$OUT/cap" 330 335
cmp "$OUT/cap/steps.csv" "$p/density.csv"
python3 -B scripts/cloud_line_budget.py "$d" > "$d/lines.csv"
python3 -B scripts/cloud_cost.py "$d" 341 357 | cmp - "$p/cost.csv"
python3 -B scripts/cloud_line_work.py "$d" 342 357 "$d/work"
cmp "$d/work/work.csv" "$p/work.csv"
for f in diagnostics solver conservation h2_stages lines radiation_budget radiation_midpoints
do
  awk -F, 'NR==1 || $1+0>341' "$d/$f.csv" | cmp - "$p/$f.csv"
done
```
