# The first predicted H₂ fields in Run 63

## What the Newton count measures

The [solver history](solver.csv) for steps 159–194 includes 1,194
Newton iterations in accepted attempts, 44,307 GMRES iterations in
all attempts, seven Newton rejections and no error rejections.
The [accepted stages](h2_stages.csv) account for 35,542 GMRES
iterations and 162 gas solves. The first predicted field in an
accepted stage occurs at the endpoint of 190.

The [replay](replay.log) starts from checkpoint 189. Both complete
checkpoints match. The first step has one extra cold transfer.
The [independent audit](stages.csv) checks the solve, transfer,
closure and linear logs against the live history. Of the 89 Newton
iterations, [68 start](material.csv) with their largest weighted
residual in Lyman–Werner energy or flux. In 65 the largest residual
already satisfies the residual tolerance. The correction test
still matters. There are 34 missed linear targets in 94 calls.
Only one Newton correction uses a Cauchy fallback.

| Step and stage | Newton by gas solve | GMRES | Final thermal line defect | Final gas defect |
|---|---|---:|---:|---:|
| 190 midpoint | 13, 7 | 596 | 6.74 × 10⁻⁷ | 9.28 × 10⁻¹⁴ |
| 190 endpoint | 3, 15, 1, 1 | 558 | 3.03 × 10⁻¹¹ | 7.23 × 10⁻¹⁴ |
| 191 midpoint | 13, 8, 3, 1 | 797 | 4.37 × 10⁻¹¹ | 8.58 × 10⁻¹⁴ |
| 191 endpoint | 14, 6, 3, 1 | 724 | 4.48 × 10⁻¹¹ | 5.84 × 10⁻¹⁴ |

The third solve in each four-solve stage used a [predicted field](190/solves.csv).
The [maximum of both line defects](190/closure.csv) fell from
1.28–2.12 × 10⁻⁶ on the second solve to 3.60–7.58 × 10⁻⁹ on the
third. A fourth solve with freshly transferred coefficients is
mandatory. All three final solves took one Newton iteration each.
The [gas residuals](190/gas.csv) are already small at the end of
these stages. The earlier [gas stall](../held/README.md) cannot
explain the high count here.

## Applying the controller from `5c940226`

The [H₂ proposal study](molecular/README.md) compares two
alternative timestep predictions with later error retries.
It includes matched replays and temporal refinement.

[No temperature or compression limit](limits.csv) applied at any of
these 36 steps. Using the same selection as the [previous screen](../README.md),
[all 28 eligible proposals](bounds.csv) would shrink relative to the
actual proposal, 26 to below the current step size. Six of the original
28 were followed by a Newton retry. This screen holds the states fixed.

The [two replays](trace.csv) and [older pair](trace266.csv) show what
happens when an iteration count includes line refreshes. The last
column changes just the count fed to the proposed controller, keeping
the Cauchy flag, error history and all other growth bounds. All
factors apply to the next timestep.

| Run and step | Longest stage | Longest solve | Actual | Proposed using stage | Proposed using solve |
|---|---:|---:|---:|---:|---:|
| 63 at 190 | 20 | 15 | 1.20 | 0.90 | 0.90 |
| 63 at 191 | 25 | 14 | 1.35 | 0.85 | 1.05 |
| 60 at 265 | 50 | 13 | 1.00 | 0.85 | 1.00 |
| 60 at 266 | 56 | 14 | 0.75 | 0.85 | 1.00 |

None of the original next steps needed a Newton retry. The largest
single solve distinguishes inner stiffness from transfer work, but
even that substitution would increase the proposal at 266. Keep the
two measurements separate and evaluate any control law over matched
physical intervals. A lower count per step can require more total
work. See the [repeated growth experiments](../../../z19-gravity-time/candidate/controller/README.md).

## Is a prediction worth the extra verification solve?

Two independent cold starts compare Picard and secant at the same
archived time and step size. For each step the secant replay reproduces
the whole checkpoint exactly. The [work](comparison.csv) includes
one initial cold transfer per step in each method. Each stage meets
both [closure tests](closure.csv) at the unchanged 10⁻⁶ tolerance.
The last row is the earlier [Run 60 solver trial](../../../z19-gravity-time/candidate/hot/helium/step266/README.md)
with the same solver revision as Run 63.

| Run and step | Method order | Newton | GMRES | Transfers | Maximum ΔT (K) | Maximum absolute ΔxH₂ |
|---|---|---:|---:|---:|---:|---:|
| [63 at 190](profiles-190.csv) | Picard → secant | 39 → 40 | 1,114 → 1,154 | 7 → 8 | 2.15 × 10⁻⁶ | 2.74 × 10⁻¹² |
| [63 at 194](profiles-194.csv) | Picard → secant | 59 → 62 | 1,793 → 1,918 | 8 → 10 | 0.000681 | 6.40 × 10⁻⁹ |
| 60 at 266 | Picard → secant | 109 → 80 | 4,002 → 2,832 | 36 → 22 | 0.000354 | 5.23 × 10⁻⁹ |

In each stage that used a prediction at 190 or 194, Picard passed
after the third solve. The predicted third solve requires a fourth
verification solve. At 194 the final thermal line defects for Picard
were 7.65 × 10⁻⁷ and 8.68 × 10⁻⁷. Secant achieved 5.74 × 10⁻⁹
and 7.52 × 10⁻⁹. The absolute step imbalance divided by escaped H₂
energy fell from 3.21 × 10⁻⁷ to 3.02 × 10⁻⁹. The smaller residuals
do not by themselves show a more accurate trajectory.

The observed contraction suggests a way to decide when to predict.
Let D be the maximum of the two line tests. If the initial contraction
persists, one more ordinary solve gives roughly D₂² / D₁. At the
190 endpoint the two paths have identical midpoint solves. This
estimate gives 5.30 × 10⁻⁹ versus 6.15 × 10⁻⁹ measured for Picard.
In the [original Run 60 trace](../../../z19-gravity-time/line-work/iterations.csv)
at 266 the midpoint estimate gives 0.0186 versus 0.0160 measured.
This could guide which iterate to try when a fresh solve is likely
to meet the existing tolerance. Neither the peak shell nor the
contraction rate is fixed. The estimate must never authorize
acceptance. Test it over continuous intervals before changing the
solver. Run 63 still uses the original secant policy. The
[forecast experiment](forecast/README.md) finds a large retry penalty
and tests the original predictor again at 198 and 202.

The [optical depth history](depth/README.md) locates the first
sampled thick line and resolves the strongest line by shell. A
[two-direction predictor](predictor/README.md) tests convergence
on the same step in this optically thick regime.
The [later interval through 230](turnover/README.md) shows the
central chemical source reversing as line depths keep rising.

## Mobile replay

A phone-sized browser through the public read-only route verified
all 22 histories across 199 frames, including nonzero prediction
counts. [Automatic updates](live.jsonl) reached 199 and 200 while
reusing all previous profile bytes. The new 53,200 byte frames
required 24,836 and 24,902 bytes on the wire, excluding the separate
index and history updates. The initial profile load used 2,759,792
bytes for 10,586,800 decoded bytes. See the [browser checks](../../README.md).

## Reproduction

Use the [Run 63 environment](../../README.md), solver `7dafa1ed`,
a new OUT and a completed 194 prefix. The trace and the comparison
use two separate pinned histories. For the last check use Run 60
and its [through357 prefix with limits](../../../z19-gravity-time/candidate/controller/README.md).

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S")
p=docs/verification/z19-ion-secant/newton/secant
d="$OUT/through194"
pin="$OUT/through191/prefix.sha256"
python3 -B scripts/cloud_prefix.py "$Y" 191 "$OUT/through191" --extend
python3 -B scripts/cloud_prefix.py "$Y" 194 "$d" --extend
cmp "$pin" "$p/through191.sha256"
cmp "$d/prefix.sha256" "$p/prefix.sha256"
trace="$OUT/trace190"
"${j[@]}" scripts/cloud_retry_trace.jl --exits "$TABLES" "$Y" "$pin" "$trace" 2.840184e14 190
python3 -B test/check_cloud_newton_tail.py "$Y" "$pin" "$trace" "$OUT/audit" 190
python3 -B test/check_cloud_retry_cost.py "$Y" "$pin" "$trace" 190
cmp "$OUT/audit/material.csv" "$p/material.csv"
python3 -B scripts/cloud_step_limits.py "$Y" "$d" 159 194 > "$d/limits.csv"
cmp "$d/limits.csv" "$p/limits.csv"
python3 -B test/check_step_growth.py "$d" --bounds | cmp - "$p/bounds.csv"
python3 -B test/check_step_growth.py "$d" --pair "$trace/190" | cmp - "$p/trace.csv"
python3 -B test/check_step_growth.py "$OUT/through357" --pair \
  docs/verification/z19-gravity-time/line-work/krylov/265 | cmp - "$p/trace266.csv"
```

```bash
pair="$OUT/pair"
"${j[@]}" scripts/cloud_line_iteration.jl "$TABLES" "$Y" "$d/prefix.sha256" "$pair" 190 194
for k in 190 194
do
  python3 -B test/check_ion_line.py "$Y" "$d" "$pair" --secant "$k" "$pair/check-$k"
  cmp "$pair/check-$k/profiles.csv" "$p/profiles-$k.csv"
done
cmp "$pair/closure.csv" "$p/closure.csv"
```
