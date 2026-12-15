# Why Run 63 slows down before the line iterations grow

The [paired replays](replay.log) reproduce all four accepted states
exactly, including the controller and both parts of the clock. Each
pair starts with a fresh line cache. This costs one extra transfer
in place of a reuse on the first step. The [stage audit](stages.csv)
reconciles work against the [solver](solver.csv) and
[accepted H₂ stages](h2_stages.csv). Each stage took two gas solves
and used zero secant predictions. The replays include discarded
attempts. Wall times in the trace include logging and compilation.

| Step | Accepted Newton | All GMRES | GMRES on discarded attempts | Gas solves in accepted attempt | Fallback corrections in failed gas solves |
|---:|---:|---:|---:|---:|---:|
| 97 | 32 | 815 | 0 | 4 | 0 |
| 98 | 33 | 3,212 | 2,363 | 4 | 48 |
| 105 | 29 | 2,128 | 1,320 | 4 | 23 |
| 106 | 48 | 1,503 | 0 | 4 | 0 |

## Rejections at 98 and 105

All 157 linear calls in the [four failed gas solves](failures.csv)
reached their internal target. In 866 of the 872 finite trials the
largest departure from ideal Newton contraction was radiation energy
row 10, the 11.2–13.589935 eV Lyman–Werner band. In 864 trials the
peak discrepancy was in a constrained row. These counts can overlap.
On 762 trials the constrained terms alone exceeded the line-search
threshold. The [split norm](97/trials.csv) uses frozen weights.
The [other pair](105/trials.csv) shows the same mechanism.

Constraining an energy correction to zero does not freeze its
equation. Fluxes and neighboring states still affect it. The linear
solver omits the constrained equations from its norm while the search
tests the full nonlinear residual. This makes it possible to solve
the reduced problem accurately and make almost no progress. On
the first rejected midpoint of 98 all 25 updates were [fallback
corrections](97/cauchy.csv). The [peak residual](97/iterations.csv)
started below the nominal Newton tolerance, yet the full convergence
criteria were never satisfied. A higher linear iteration limit alone
would leave these particular failed solves unchanged.

## Long accepted iterations at 106

The [gas solves](material.csv) took 14, 10, 14 and 10 Newton iterations.
None used the fallback. In 42 of 48 iterations the largest starting
weighted residual was group 3 energy or flux. Also 42 of 48 started
with a peak below 10⁻⁶. These counts are separate. The residual test
alone cannot establish convergence of the correction. The [linear
log](105/linear.csv) shows 25 misses in 52 calls. All 25 were at
the 40-iteration cap. This is a different issue from the stalled
line searches at 98 and 105. The peak row does not identify the
variable setting the maximum weighted change. There was one reused
band call, in iteration 7 of the first endpoint solve.

## Accuracy of a converged field

At 97 the first midpoint and endpoint [line refreshes](97/closure.csv)
changed the source by 3.614 × 10⁻⁵ and 3.325 × 10⁻⁵ respectively in
local acoustic energy units. Both subsequent [Newton exits](97/exits.csv)
took a single fallback correction. The line field then changed by
less than 1.1 × 10⁻¹⁰ in the same units. The [gas residual](97/gas.csv)
in shell 23 was still 3.614 × 10⁻⁵ and 3.325 × 10⁻⁵. The gas measure
is the magnitude of the material energy equation times stage duration
divided by shell mass times sound speed squared, after removing
combined continuum rows. It is independent of the change in source
between two transfers. The production tolerance of 10⁻⁶ applies to
the change in source. Using it also for gas is an experimental test.

The accepted midpoint at 98 shows the same problem at 3.234 × 10⁻⁶.
At 105 the large defect was discarded along with the failed attempt.
At 106 the final gas defects are below 6.1 × 10⁻¹⁴. These values
are local residuals. They cannot be interpreted as fractional
temperature errors or inferred from the [global ledger](conservation.csv).

## Fixed residual cap from `5c940226`

The [process-local probe](../../../../scripts/cloud_mask_cap.jl)
evaluates both caps at each active-set decision, including discarded
attempts. The original cap is 5% of the larger of Newton tolerance
and current peak weighted residual. The fixed cap is 5% of tolerance,
or 5 × 10⁻⁸. The physical bound and simplex tests still apply. This
isolates the cap. It leaves positive production directions, the
radiation tail rule, timestep growth and Jacobian reuse unchanged.
Each control must reproduce both complete checkpoints. Pairs with
any different decisions run again applying the fixed cap throughout.

The [decisions](cap/events.csv) were identical at 97, 98 and 105.
On the original trajectory the cap changed five decisions at 106,
one at 120 and none at 121. Every difference was a group 3 energy
constraint added after GMRES. The fixed cap let these corrections
through to the nonlinear search. The [runs](cap/steps.csv) have the
same step durations at 106 and 120.

| Step | Newton | GMRES | Absolute imbalance / escaped H₂ (ppm) | Maximum temperature difference |
|---|---:|---:|---:|---:|
| 106 | 48 → 27 | 1,503 → 844 | 0.000073 → 2.71 | 0.000584 K |
| 120 | 39 → 47 | 1,120 → 1,410 | 19.83 → 0.0236 | 0.0183 K |

The changed step 120 then proposed 35% growth instead of 20%.
Both paths rejected once at 121. Their endpoints have different
times. The [profile comparisons](cap/profiles.csv) exclude 121.
The [peak band energy at 106](cap/lw-106.csv) grew from 4.42 × 10⁻²³
to 5.56 × 10⁻²¹ erg cm⁻³, peaking in shell 3 of the trial. In Titan's
forward H₂ dissociation term this gives a maximum unshielded rate at
that instant of 3.17 × 10⁻¹⁷ s⁻¹. This bound says nothing about the
reverse term or the time integral. At [120](cap/lw-120.csv) the peak
changed by less than 4%. Keep the cap experimental.

### Refinement at 106

Starting at checkpoint 105, each rule reproduced its single-step
endpoint in a fresh process. All datasets and attributes matched
under `h5diff`. The [original](cap/refinement/standard.csv) and
[fixed](cap/refinement/fixed.csv) runs then reached the same two-part
clock with two and four subdivisions, with no retries or extra steps.
The quarter durations differ by up to four floating-point spacings
because the targets are computed on the compensated clock.

| Steps | GMRES original → fixed | Original band peak (erg cm⁻³) | Fixed band peak (erg cm⁻³) | Peak shell original → fixed |
|---:|---:|---:|---:|---:|
| [1](cap/refinement/lw-1.csv) | 1,503 → 844 | 4.418 × 10⁻²³ | 5.559 × 10⁻²¹ | 4 → 3 |
| [2](cap/refinement/lw-2.csv) | 2,039 → 1,510 | 4.493 × 10⁻²³ | 4.393 × 10⁻²¹ | 1 → 4 |
| [4](cap/refinement/lw-4.csv) | 4,391 → 3,611 | 4.375 × 10⁻²³ | 4.511 × 10⁻²³ | 7 → 6 |

The fixed rule costs less linear work on all three paths. Its
[half to quarter energy gap](cap/refinement/strict-4.csv) is still
99.0% of its half-step peak. The [original gap](cap/refinement/standard-4.csv)
is 3.83%. With four subdivisions the [difference between the rules](cap/refinement/pair-4.csv)
is 6.86% of the original peak and only 0.000071 K in temperature.
The peak moves on both paths. The large spike on the coarser fixed
steps has no support in the finest test. These data do not establish
an accurate radiation profile for either rule.

## A different fallback from 96 to the time of 100

This trial keeps the original active set. It reuses the [projection
and refit](../../z19-gravity-time/recovery/projection/decreases/README.md)
when ordinary Newton searches fail. The fit includes constrained
equations and must reduce the actual nonlinear merit. A separate
gas check can require another full solve after the line field
converges. Both changes are active here. This test cannot separate
their individual effects.

The [sequence](projected/sequence.csv) first reproduces 96 exactly.
Then it runs freely up to the two-part clock of step 100. The
second trial step is limited by that clock. Over the same 744 years
the [original and trial](projected/summary.csv) used four and two
steps respectively. Newton retries fell from two to zero. GMRES
iterations fell from 5,981 to 2,403 and transfers from 26 to 13.
Elapsed time inside advances fell from 281 to 114 seconds on this
shared host, excluding warmup. The trial [repeated three gas solves](projected/checked.csv).
The largest final gas defect on its step 97 was 3.30 × 10⁻⁹.

Absolute energy imbalance per H₂ escape fell from 19.65 to 0.00565 ppm.
Escaped energy itself increased by 88 ppm. The largest [differences](projected/fields.csv)
were 0.0213 K, 0.0129% in density and 8.95 × 10⁻⁶ in H₂ fraction.
The [Lyman–Werner energy difference](projected/lw.csv) was
1.24 × 10⁻²³ erg cm⁻³, 32.6% of the original peak. The small global
imbalance cannot establish accuracy of this radiation group.

### Replaying and subdividing the projected trajectory

A fresh process reproduced all three coarse trial checkpoints under
`h5diff`. The [control](projected/parts-1/sequence.csv) now targets
both accepted times individually. The target index and cap can
therefore differ from the free trajectory. All search decisions,
gas tests and radiation budgets matched. Finer runs use their own
controller state and land on subdivisions of the coarse intervals.
The table excludes the exact warmup at 96.

| Requested subdivisions | Accepted steps | Newton retries | GMRES | Transfers | Failed gas checks | Absolute imbalance / H₂ escape (ppm) |
|---|---:|---:|---:|---:|---:|---:|
| [One](projected/parts-1/summary.csv) | 2 | 0 | 2,403 | 13 | 3 | 0.00565 |
| [Two](projected/parts-2/summary.csv) | 4 | 0 | 5,451 | 26 | 6 | 0.00122 |
| [Four](projected/parts-4/summary.csv) | 14 | 1 | 16,969 | 102 | 27 | 1.224 |

On the finest schedule, the [first attempt at trial step 99](projected/parts-4/material.csv)
reached line closure in the endpoint stage on iteration 2. All
24 gas checks from iteration 2 through 25 failed. In shell 23
the defect fell from 1.952378000 × 10⁻⁶ to 1.952377905 × 10⁻⁶.
The relative and thermal line defects stayed at 6.58 × 10⁻¹⁴ and
2.06 × 10⁻¹¹. The gas was almost stationary under repeated corrections
while the line field was already converged. This stage was discarded.
After halving, [step 99](projected/parts-4/sequence.csv) passed with
a total of 3,278 GMRES iterations and 35 transfers including the
discarded work. Its [25 failed checks](projected/parts-4/checked.csv)
include one additional failure outside the stalled endpoint.

At the final time the maximum temperature difference dropped from
[0.0577 K](projected/parts-2/shared.csv) to [0.0164 K](projected/parts-4/successive.csv).
H₂ differences dropped from 1.82 × 10⁻⁵ to 5.30 × 10⁻⁶. The
Lyman–Werner energy differences remained 18.7% and 17.1% of each
coarser peak. The finest schedule needed six extra steps, so
there is no uniform ratio for estimating order.

For the next solver experiment, evaluate the dimensional gas
residual before declaring Newton convergence with the held field.
Keep the independent line refresh test. A stalled gas correction
needs a better search direction or a rejected stage. Repeating the
same transfer after every such correction can spend the entire
stage budget without improving energy balance. The [held-field
tests](held/README.md) now isolate this change through the failed
step. The band profile remains sensitive.

## Do later steps justify reducing growth across the board?

Across [steps 109–158](growth/solver.csv) Run 63 used 1,690 accepted
Newton iterations and 71,198 GMRES iterations including retries.
There were 15 Newton halvings across 14 steps, with no error
rejections. The [cost of the 14 entire steps](growth/cost.csv)
was 1,622 of 3,141 seconds. This includes their accepted attempts.
All [100 accepted stages](growth/h2_stages.csv) used two gas solves
and no predicted fields. The temperature and density tests in
`5c940226` did not activate on [any of these steps](growth/limits.csv).

The [growth comparison](growth/bounds.csv) uses recorded stage counts
and both possibilities for unrecorded fallback use, keeping only
assignments consistent with the actual proposal. It selects 35
unretried TR-BDF2 steps with the controller limiting growth, positive
error history, no extra transfer calls and a following observation.
All 35 would get smaller proposals. At 33 the new factor would be
below one even in the least restrictive case. Of the 35 original
proposals, 13 encountered a Newton rejection and 22 passed without
a retry. These are comparisons on unchanged states. Applying the
rule repeatedly would also change the states and solver work.

At 156 a phone-sized browser verified all 22 line histories over
157 frames against the stage and step ledgers through the public
route. At 157 and 158 [automatic updates](growth/live.jsonl) reused
the complete previous profile data. The two new 53,200 byte frames
required 24,556 and 24,580 bytes on the wire. These counts exclude
the separate history and index updates. See the [browser checks](../README.md).

The [first secant predictions](secant/README.md) extend the controller
screen through 194 and measure the effect of applying the proposed
work limit to individual gas solves and to entire stages.

## Reproduction

Use the [recorded environment](../README.md) with solver `7dafa1ed`,
Y pointing to Run 63 and a fresh output directory. Pin the first 122
steps from the live run. Compare timing-independent files in a rerun.
The offline observers never modify the managed solver.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=docs/verification/z19-ion-secant/newton
d="$OUT/ion-through122"
python3 -B scripts/cloud_prefix.py "$Y" 122 "$d" --extend
cmp "$p/prefix.sha256" "$d/prefix.sha256"
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S")
"${j[@]}" scripts/cloud_retry_trace.jl --exits "$TABLES" "$Y" "$d/prefix.sha256" "$OUT/trace" 2.840184e14 105 97
python3 -B test/check_cloud_newton_tail.py "$Y" "$d/prefix.sha256" "$OUT/trace" "$OUT/check" 97 105
for key in failures material
do
  cmp "$p/$key.csv" "$OUT/check/$key.csv"
done
for k in 97 105
do
  python3 -B test/check_cloud_retry_cost.py "$Y" "$d/prefix.sha256" "$OUT/trace" "$k"
done
cap="$OUT/cap"
"${j[@]}" scripts/cloud_mask_cap.jl "$TABLES" "$Y" "$d/prefix.sha256" "$cap" 97 105 120
python3 -B test/check_cloud_newton_tail.py --shadow "$Y" "$d/prefix.sha256" "$cap" "$cap/profiles.csv" 97 105 120
for k in 106 120
do
  python3 -B scripts/lw_budget.py --pair "$Y/ck/ck_000000$k.h5" "$cap/trial-$k.h5" | cmp - "$p/cap/lw-$k.csv"
done
std="$OUT/standard106"
fixed="$OUT/strict106"
"${j[@]}" scripts/refine_cloud_step.jl "$TABLES" "$Y" "$std" 106 1 2 4 --radiation
"${j[@]}" scripts/cloud_mask_cap.jl --refine "$TABLES" "$Y" "$d/prefix.sha256" "$fixed" 106 "$cap/trial-106.h5"
h5diff -q "$std/bins-1.h5" "$Y/ck/ck_000000106.h5"
h5diff -q "$fixed/bins-1.h5" "$cap/trial-106.h5"
python3 -B scripts/refinement_cost.py "$Y" "$std"
python3 -B scripts/refinement_cost.py --trial-reference "$cap/trial-106.h5" "$Y" "$fixed"
for n in 1 2 4
do
  python3 -B scripts/lw_budget.py --pair "$std/bins-$n.h5" "$fixed/bins-$n.h5" | cmp - "$p/cap/refinement/lw-$n.csv"
  python3 -B scripts/compare_cloud_states.py "$std/bins-$n.h5" "$fixed/bins-$n.h5" | cmp - "$p/cap/refinement/pair-$n.csv"
done
proj="$OUT/projected"
"${j[@]}" scripts/cloud_projection_trial.jl "$TABLES" "$Y" "$d/prefix.sha256" "$proj" --decrease-window 96 100
python3 -B scripts/compare_projection_window.py "$Y" "$d" "$proj" 96 100 "$OUT/checked-projection"
python3 -B scripts/lw_budget.py --pair "$Y/ck/ck_000000100.h5" "$proj/trial-98.h5" | cmp - "$p/projected/lw.csv"
series="$OUT/projected-series"
"${j[@]}" scripts/cloud_projection_trial.jl "$TABLES" "$Y" "$d/prefix.sha256" "$series" --decrease-series 96 100 "$proj/sequence.csv"
for parts in 1 2 4
do
  extra=()
  if [ "$parts" = 4 ]; then extra=(--intermediate "$series/bins-2"); fi
  python3 -B scripts/compare_projection_window.py "$Y" "$d" "$series/bins-$parts" \
    96 100 "$OUT/checked-$parts" --refine "$proj" "$parts" "${extra[@]}"
  cmp "$OUT/checked-$parts/shared.csv" "$p/projected/parts-$parts/shared.csv"
done
cmp "$OUT/checked-4/successive.csv" "$p/projected/parts-4/successive.csv"
later="$OUT/ion-through158"
python3 -B scripts/cloud_prefix.py "$Y" 158 "$later" --extend
python3 -B scripts/cloud_step_limits.py "$Y" "$later" 109 158 > "$later/limits.csv"
python3 -B test/check_step_growth.py "$later" --bounds | cmp - "$p/growth/bounds.csv"
python3 -B scripts/cloud_cost.py "$later" 108 122 134 158 | cmp - "$p/growth/cost.csv"
```
