# Timestep control across three ABN02 calculations

## Which changes are useful?

Separate a slow accepted step from a failed nonlinear solve and a
rejected time interval. They can produce similar plots. At each
decision compare the time advanced, all attempted work, and the
solution at a common physical clock.

| Symptom | Evidence | Recommendation |
|---|---|---|
| Many Newton iterations per accepted step | [Run 60 at 266](../../z19-gravity-time/line-work/README.md) needed 34 gas solves, averaging 3.21 iterations each. The [verified H₂ prediction](../newton/secant/README.md) reduced transfers from 36 to 22 and Newton iterations from 109 to 80 at the same duration. | Report the outer solve count. Use the verified line predictor where repeated refreshes dominate. The new growth rule would actually allow a larger factor at 266, 0.85 versus 0.75. |
| Duplicate endpoint solve | [Run 63 at 595](../newton/infrared/recovery/solver/README.md) reproduced the full accepted state with 223 instead of 298 linear iterations. | Keep the guarded recovery in solver `085e20cc`. Repeat only if sharing the previous matrix could have affected the endpoint, tracking that across line refreshes. |
| Repeated time-error rejection | In [Run 66 at 74–79](../characteristics/coupled/fluence/retries/README.md), the original, proposed growth ceiling and hold after rejection took 6, 4 and 2 retries. | Test the one-step hold over longer intervals. Keep the ordinary accuracy test and the ability to reduce the duration. The final clock cap affects this short comparison. |
| Failed Newton search | In [Run 66 at 86 and 92](../characteristics/coupled/restart/through96/README.md), the 99 linear calls in failed solves met their targets. A [weak-band constraint](../characteristics/coupled/restart/through96/wien/README.md) changed the spatial distribution of Lyman–Werner energy. | Retain the nonlinear checks. Measure the response of constrained equations in the search and compare with time refinement before changing a radiation bound. |

The runs use different solver revisions and transport treatments.
These are local comparisons within each run. No controller or
experimental restart has been spliced into the evolving trajectory.
The [projection study](../characteristics/coupled/restart/through96/projection/README.md)
now finds that both stalled proposals reach the time-error check
with a revised search direction. Both then need shorter durations.
The revised solver is still experimental.
At [Run 66 step 114](../characteristics/coupled/restart/through120/README.md)
the same constrained equation dominates the failed first stage.
The endpoint retry guard cannot address this earlier failure.
The [matched interval at 114–115](../characteristics/coupled/restart/through120/energy/README.md)
shows that one projected search can avoid the retry and advance to
the same clock. Four subdivisions reveal a larger difference in
density and H₂ escape despite a smaller global energy imbalance.
The same audit checks the weak-group proposal from `5c940226`
against the actual thin flux equation at 86 and 92.

## Decision on 5c940226

The [matched Run 66 replay after step 126](../characteristics/coupled/restart/through130/growth/README.md)
now tests the proposed ceilings on a Newton rejection. Both policies
retried. Over the same physical time, linear work increased from
4,664 to 6,387 iterations and H₂ transfers doubled. The full window
including 126 had a smaller energy imbalance but a different LW
profile. In the failing solve all 50 linear calls met their targets.
The largest discrepancy in all 300 trial updates was the constrained
LW energy equation in shell 6. The [coupled correction test](../characteristics/coupled/restart/through130/lw/solver/README.md)
at 67 removes the thin flux violations at that step. The
[matched replay of 127](../characteristics/coupled/restart/through130/lw/solver/moments/README.md)
takes the full proposal with 2,057 GMRES iterations, 36 additional
restricted updates and six H₂ transfers. At 93 the same method
proposes a negative central LW energy. A change to the angular
source permits a positive solution at fixed material but still
fails the coupled test when every full solve applies an update.
The [incoming solution test](../characteristics/coupled/restart/through130/lw/solver/moments/incoming/README.md)
passes that trial at 93. It also reduces linear work to 1,500 at
127 using the original source. Keep these experiments separate
from the timestep controller.

In [Run 66 through 130](../characteristics/coupled/restart/through130/README.md)
all 12 recoveries after a Newton retry were followed by successful
steps at the unchanged duration. The proposed 10% reduction after
recovery would shorten all 12 on those states. This branch cannot
avoid a rejection that already occurred.

The [combined comparison through 759](turns/README.md) finds
223 turns in 641 eligible controller proposals. The suggested
growth factors give 270–281 turns on those same states.

The [later screen through 759](../newton/infrared/cliff/README.md)
and [stage replay at 595](../newton/infrared/README.md) separate
two distinct issues. Tracking actual use of the previous Newton
matrix can avoid an unnecessary repeat. The proposed growth limits
do not anticipate the sudden timestep reduction at 741. Angular
admissibility is checked after material convergence. Of 123
[late decisions](../newton/infrared/cliff/retries/README.md) that
could be screened, 19 preceded retries. Both growth rules would
give identical proposals for all 19. The [guarded endpoint
retry](../newton/infrared/recovery/solver/README.md) has now
been implemented and replayed in a separate checkout.

The [full proposal from the distributed infrared trial](../newton/infrared/faces/matching/through741/proposal/README.md)
crosses the last archived clock without a retry. The outer infrared
field remains sensitive to how the angular history is stored.
Shorter steps alone can increase the error on a fixed grid even for
a prescribed light wave with a known solution.

The [combined set through 519](late/README.md) compares each
proposed limit to the following attempt and its actual retry
record. There are 40 error rejections and no Newton rejections
in the 288-step sample.

The [extended comparison through 356](screen/README.md) includes
the first 29 accepted steps after restart. Of 105 evaluable
decisions, the proposed Newton limits would definitely shorten
six. None of those six preceded a retry.

In the [later 43 steps](../newton/secant/molecular/README.md#later-steps-357399),
neither physical cap would change any outgoing proposal. Three
of four retries would also see identical Newton growth limits.
Keep the solver unchanged while testing individual mechanisms.
The most useful numerical idea in this interval is predicting rapid
compression before an expensive retry. The new physical limits
would shorten **one** proposal over steps 231–327 at the original
states. The other changes act on different problems.

* [231–254](../newton/secant/collapse/limits.csv) and
  [255–283](../newton/secant/surface/limits.csv) include the only
  binding reduction, from the central compression after step 276.
  Neither the extended temperature range nor the density criterion
  shortens the proposals at [284–312](../newton/secant/surface/convection/limits.csv)
  or [313–327](limits.csv). Re-evaluating at the original states
  cannot predict the later steps of a modified solver.
* [Two matched intervals](#replay-evidence) distinguish a
  density-controlled rejection from one controlled by H₂.
  The [growth study](../growth/README.md) and [earlier replay](../../z19-gravity-time/candidate/controller/README.md)
  show why reducing timesteps from total Newton counts can increase work.
* Preserve the existing shared conservative convection flux. The proposed
  centered gradient in `5c940226` addresses a different spatial operator.
  Retain the requirement to check the full coupled residual after any
  local isotope correction. Nuclear polishing and changes to fallback
  or active bounds need targeted tests when those equations limit a
  step. No Newton retry occurred in this interval. The [component
  review](../../z19-gravity-time/candidate/controller/README.md#other-changes)
  gives the remaining concerns.

## Replay evidence

| Single intervention | Matched clock | Error retries | GMRES | H₂ transfers | Maximum pointwise density difference |
|---|---|---:|---:|---:|---:|
| [Free-fall time proposal](../newton/secant/collapse/README.md) | 243 to 254 | 3 → 0 | 3028 → 2452 | 129 → 104 | 0.279% |
| [Compression rule from 5c940226](../newton/secant/surface/compression/README.md) | 276 to 280 | 1 → 0 | 299 → 271 | 26 → 21 | 0.119% |

The first trial removed six reversals in the freely chosen steps.
The second altered only the proposal for 277. In both trials
the summed absolute energy imbalance relative to escaped line
energy increased. During [accelerating collapse](../newton/secant/collapse/refinement/README.md)
the density proposal improves agreement with the quarter-step
reference in all four tested gas fields. The remaining density
discrepancy is 2.46%. In the [quarter-step check near the shock](../newton/secant/surface/compression/refinement/README.md)
the cap improves temperature and bulk velocity agreement but worsens
density and convective speed agreement. None of these trials enters Run 63.

## Where the work went

Over [97 steps](cost.csv), 17 steps had one error rejection each.
There were 19,222 GMRES iterations, of which the [accepted H₂
stages](h2_stages.csv) account for 17,428. Their 526 gas solves
took 1,697 Newton iterations. The [peak accepted count](work.csv)
was 47 iterations at step 233, across 12 gas solves, with no retry.
This distinction matters when controlling step growth. A separate
[two-direction line predictor](../newton/secant/predictor/README.md)
reduces the number of gas solves in two shorter tests.

The controlling signal changes. The largest error term was
central log density at 244, then H₂ in shells 6 and 12 at 277
and 282. Only the proposal after 281 was convection limited
in the [38-step convection replay](../newton/secant/surface/convection/README.md).
At 299 the radiation midpoint positivity diagnostic led to bisection.
The accepted indicator alone cannot identify a rejected attempt.

## Later retries track the shell between the surface and shock

From 277 through 327 there were eight error retries. One was the
separate [radiation check](../newton/secant/surface/convection/README.md)
at 299. The other seven were led by H₂ abundance. The [first
two](../newton/secant/surface/compression/README.md) occurred in
shells 6 and 12. In all five [subsequent replays](winners.csv)
the leading component was H₂ in the same shell on both attempts.
Its inner and outer radii coincide with the diagnostic surface
and shock radii at the accepted endpoint.

| Step | Shell | Rejected H₂ indicator | Largest nonchemical term | Accepted H₂ indicator | Accepted shell T (K) |
|---|---:|---:|---:|---:|---:|
| 294 | 14 | 1.511 | 0.559 | 0.583 | 13,184 |
| 295 | 14 | 1.311 | 0.369 | 0.610 | 12,459 |
| 313 | 14 | 3.228 | 0.551 | 0.469 | 10,061 |
| 323 | 15 | 2.409 | 0.704 | 0.450 | 7,963 |
| 324 | 15 | 1.267 | 0.231 | 0.572 | 8,428 |

The shell moves from 0.666–0.863 R☉ to 0.863–1.117 R☉.
Both increases and decreases in abundance cause retries. The
position is measured only on the accepted state. These diagnostics
cannot demonstrate that the shock is spatially resolved. A
[molecular timestep trial](../newton/secant/molecular/README.md)
avoids four retries at the same final times. It needs a longer
comparison and a spatially finer grid.
Keep the acceptance test intact. Even doubling the abundance offset
on the discarded states would leave 313 and 323 above 1.2.

The [candidate surface](../newton/secant/surface/README.md) and
[molecular turnover](../newton/secant/turnover/refinement/README.md)
are numerical diagnostics. At 327 the central temperature was
49,176 K. In the last 15 steps the calculation advanced 17,033 s
in 426 wall seconds. This pace remains a substantial obstacle to
long-term evolution. The [molecular rate issue](../newton/secant/turnover/chemistry/README.md)
and spatial convergence also remain open.

## Reproduction

Use the [Run 63 environment](../README.md) and a new OUT. The
prefix includes 328 checkpoints. The run stopped for its wall
budget at 327 and resumed from the same checkpoint and solver.
The mobile test reads the current history, which can be longer.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S")
p=docs/verification/z19-ion-secant/timesteps
d="$OUT/through327"
python3 -B scripts/cloud_prefix.py "$Y" 327 "$d" --extend
cmp "$d/prefix.sha256" "$p/prefix.sha256"
e="$OUT/error327"
"${j[@]}" scripts/cloud_error_trace.jl "$TABLES" "$Y" "$d/prefix.sha256" "$e" 294 295 313 323 324
cmp "$e/errors.csv" "$p/errors.csv"
python3 -B test/check_cloud_error.py "$Y" "$d" "$e" | cmp - "$p/winners.csv"
python3 -B scripts/cloud_cost.py "$d" 230 243 254 276 283 312 327 | cmp - "$p/cost.csv"
python3 -B scripts/cloud_line_work.py "$d" 231 327 "$d/stages"
cmp "$d/stages/work.csv" "$p/work.csv"
python3 -B scripts/cloud_step_limits.py "$Y" "$d" 313 327 > "$d/limits.csv"
cmp "$p/limits.csv" "$d/limits.csv"
python3 -B test/check_step_growth.py "$d" --bounds | cmp - "$p/bounds.csv"
for name in solver h2_stages radiation_midpoints
do
  awk -F, 'NR==1 || $1>=231' "$d/$name.csv" | cmp - "$p/$name.csv"
done
node test/explorer_stages.cjs "${PUBLIC}?run=run63&view=steps" "$Y"
```
