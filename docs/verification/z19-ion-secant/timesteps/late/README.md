# Would the limits from 5c940226 anticipate the retries?

**Retain the controller for this trajectory.** The promising part of
the commit is the test for rapid Eulerian compression. The one
[matched replay](../../newton/secant/surface/compression/README.md)
where it acts removes a retry, but spatial profiles do not improve
uniformly under temporal refinement. There is no evidence here for
applying the new Newton growth thresholds to the stage totals.

## 288 consecutive proposals in Run 63

Each [row](proposals.csv) is indexed by the step *attempted*.
Compare the preceding step's proposed duration with the first
request, before any retry. These are conditional tests at the same
saved states. They do not predict how later steps would evolve.
The 40 retries were all error rejections. No Newton rejection occurred.

| Newton growth rule relative to the recorded proposal | Steps | Steps retried | Shortened by the affine H₂ limit | Shortened by H₂ and retried originally |
|---|---:|---:|---:|---:|
| Shorter | 6 | 0 | 0 | 0 |
| Longer | 5 | 0 | 0 | 0 |
| Same | 201 | 27 | 24 | 11 |
| Uncertain | 35 | 5 | 6 | 3 |
| Excluded from growth check | 41 | 8 | 6 | 4 |
| Total | 288 | 40 | 36 | 18 |

* The expanded thermal criterion shortens no proposal. Compression
  alone reduces the factor after step 276 from 0.95219 to 0.90929
  for step 277. This is one of the uncertain Newton cases.
* For the [Newton comparison](../screen/README.md), use the largest
  stage count. Exclude decisions after retries and other limiters.
  The solver does not save the Cauchy correction flag. Keep all
  assignments consistent with the archived controller. In every
  uncertain case the duration could stay fixed or decrease.
* The [affine H₂ screen](../../newton/secant/molecular/README.md)
  evaluates the log curvature implied by continuing the previous
  abundance change linearly. At the same 247 eligible decisions it
  flags 14 of 32 retries, and 16 proposals accepted immediately.
  It misses the compression case. A more elaborate molecular
  predictor reduced reversals but cost more transfers over the
  matched 43-step interval. Counting only avoided rejections would
  give a misleading efficiency estimate.

## The last 67 accepted attempts

After step 452 the [67 accepted steps](solver.csv) advance
7.7103 × 10⁶ s in [2,486.84 wall seconds](cost.csv). Nine steps
retry once each. The [temperature and compression rules](limits.csv)
bind nowhere. The [growth rule](bounds.csv) would leave 47 of 57
eligible proposals unchanged and is uncertain for ten. Six of
the unchanged proposals and one uncertain proposal precede retries.
The [affine screen](affine.csv) would shorten ten incoming proposals,
including four of nine that retried.

All 67 [accepted attempts](work.csv) have two gas solves in each
stage. Their 887 Newton iterations average 3.31 per gas solve.
The peak is 17 in an accepted attempt and nine in any one
[stage](h2_stages.csv). Of 6,689 GMRES iterations, 817 lie outside
accepted stages. A high total alone does not identify a stiff
equation. Each [midpoint radiation check](radiation_midpoints.csv)
passed.

The Steps view displays the Newton total and the recorded TR and
endpoint counts when available. An unmatched part of the total is
shown separately. The optional CSV fields are `h2_midpoint_newton`
and `h2_endpoint_newton`. The mobile and desktop tests verified 535
Run 63 steps and 60 Run 65 steps over the public route. Run 60
retains its original total without a stage breakdown on all 664
steps in the loopback test.

## Reproduction

Use the [Run 63 environment](../../README.md) and fresh OUT.
The [extension](extension.sha256) adds steps 461–519 to the
[previous manifest](../../shock/README.md). For the combined
comparison regenerate both series from the same checkpoints.
The [comparison](../../../../../test/check_step_growth.py) checks
the factor times the accepted duration against the first proposed
duration, allowing two floating-point roundings for division and
multiplication. A changed request, shifted step, missing row or
inconsistent retry fails the comparison.

```bash
set -eo pipefail
p=docs/verification/z19-ion-secant/timesteps/late
m="$p/../../newton/secant/molecular"
d="$OUT/through519"
python3 -B scripts/cloud_prefix.py "$Y" 519 "$d" --extend
cat "$m/later/prefix.sha256" "$m/452/extension.sha256" "$p/../../shock/extension.sha256" "$p/extension.sha256" | cmp - "$d/prefix.sha256"
python3 -B scripts/cloud_cost.py "$d" 452 460 490 519 | cmp - "$p/cost.csv"
python3 -B scripts/cloud_line_work.py "$d" 453 519 "$d/stages"
cmp "$d/stages/work.csv" "$p/work.csv"
python3 -B test/test_cloud_step_limits.py
python3 -B scripts/cloud_step_limits.py "$Y" "$d" 231 519 > "$d/limits.csv"
python3 -B scripts/cloud_h2_screen.py "$Y" "$d" 232 519 > "$d/affine.csv"
python3 -B test/check_step_growth.py "$d" --compare | cmp - "$p/proposals.csv"
for name in solver h2_stages radiation_midpoints limits affine
do
  awk -F, 'NR==1||$1>=453' "$d/$name.csv" | cmp - "$p/$name.csv"
done
python3 -B test/check_step_growth.py "$d" --bounds | awk -F, 'NR==1||$1>=453' | cmp - "$p/bounds.csv"
node test/explorer_steps.cjs "${PUBLIC}?run=run63&view=steps" "$Y"
```
