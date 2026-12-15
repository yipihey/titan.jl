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

## Separating the log coordinate from the sampled evolution

For a chemical winner let x₀, xγ, x₁ be the three abundance
samples. Titan evaluates curvature in L = ln(x + c) with the
solver's own offset c, weight w and tolerance ε. Before taking
the absolute value, the signed indicator is

```
S = w [(1 − γ)L₀ + γL₁ − Lγ] / (3 γε)
```

Compute S again with xγ replaced by the straight-line interpolation
(1 − γ)x₀ + γx₁. This gives the log term, nonpositive by concavity.
The stage term is the original signed S minus this log term. It
includes physical evolution and integration error. A large stage
term alone cannot distinguish them. This is a decomposition of
the recorded indicator, with no change to error control.

In the [five earlier retries](split327.csv), the log term opposes
the stage term in all five discarded attempts. At step 313 the
two contributions are −1.620 and +4.848. Their sum still exceeds
the acceptance threshold of 1.2. The tests cover a straight line
in abundance, a straight line in log abundance, equal endpoints
and a nonchemical winner.

## What actually triggered the nine late retries?

The [replayed error terms](errors.csv) recover all nine accepted
checkpoints exactly. In each pair the [largest term](winners.csv)
comes from the same species and shell on the rejected and accepted
attempts. Every rejected nonchemical term is below 0.60. The measured
shock position is from the **accepted** checkpoint only.

| Step | Species | Shell | Log term | Stage term | Rejected magnitude | Accepted magnitude |
|---:|---|---:|---:|---:|---:|---:|
| 464 | H₂ | 22 | −1.645 | −1.644 | 3.288 | 0.524 |
| 468 | H₂ | 22 | −1.653 | +3.083 | 1.430 | 0.543 |
| 469 | H₂ | 22 | −0.849 | +2.087 | 1.238 | 0.583 |
| 477 | H⁺ | 22 | −0.058 | +1.284 | 1.227 | 0.593 |
| 487 | H₂ | 23 | −1.079 | −0.648 | 1.727 | 0.353 |
| 488 | H₂ | 23 | −0.959 | −0.950 | 1.910 | 0.600 |
| 492 | H₂ | 23 | −1.634 | +3.114 | 1.480 | 0.579 |
| 511 | H₂ | 24 | −1.360 | −1.241 | 2.601 | 0.662 |
| 517 | H₂ | 24 | −0.576 | +2.002 | 1.426 | 0.571 |

In the eight molecular cases the shell's [inner radius](locations.csv)
equals the candidate shock radius. The H⁺ case lies between the
candidate surface and shock. The [signed terms](split.csv) reinforce
each other for four molecular cases at higher initial H₂ fractions
and oppose each other in the remaining cases. The previous linear
H₂ trend caught the four low-abundance molecular retries and missed
all four reinforcing cases. This explains a limitation of using the
last abundance change as a predictor. Check temporal and spatial
resolution of the moving chemical transition before changing weights
or offsets. The split alone gives no estimate of the physical error.

The [matched refinements](refinement/README.md) test 464, 468 and
477 at the same physical times. Temperature and winning abundance
differences shrink with subdivision. The H⁺ change at 477 is largest
in fractional terms despite the smallest shifted log distance.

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

Replay the [earlier five retries](../README.md) into error327.
For the later attempts use the same Julia launcher and solver
revision. Each run of the checker verifies both the attempted
durations and the complete accepted HDF5 states before analysis.

```bash
python3 -B test/test_cloud_error.py
python3 -B test/check_cloud_error.py "$Y" "$OUT/through327" "$OUT/error327" --split | cmp - "$p/split327.csv"
e="$OUT/errors519"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S" \
  scripts/cloud_error_trace.jl "$TABLES" "$Y" "$d/prefix.sha256" "$e" 464 468 469 477 487 488 492 511 517
cmp "$e/errors.csv" "$p/errors.csv"
python3 -B test/check_cloud_error.py "$Y" "$d" "$e" | cmp - "$p/winners.csv"
python3 -B test/check_cloud_error.py "$Y" "$d" "$e" --split | cmp - "$p/split.csv"
awk -F, 'NR==FNR {if (FNR>1 && $2==1) {shell[$3]=$9; inner[$3]=$22; outer[$3]=$23} next}
  FNR==1 {print "step,shell,inner_solar,outer_solar,surface_solar,shock_solar"}
  ($1+0) in shell {k=$1+0; print k,shell[k],inner[k],outer[k],$14,$15}' OFS=, "$p/winners.csv" "$d/diagnostics.csv" | cmp - "$p/locations.csv"
```
