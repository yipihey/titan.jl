# Does limiting growth before a Newton rejection help?

The new controller in `5c940226` combines several changes. This
experiment compares only the growth ceilings on Run 66. The
[earlier recovery check](../README.md) concerns the proposal *after*
a rejection. Here we test the proposal *before* a rejection.

## Which steps could the rule affect?

The [screen](caps.csv) uses all 50 adaptive steps with no retries,
a larger outgoing duration, and a recorded following step through
130. The 23 prescribed comparison steps are excluded. Every following
step without a rejection advanced by the full proposed duration.

| Accepted Newton total | Increases | Followed by Newton retry | Succeeded immediately |
|---|---:|---:|---:|
| Below 31 | 37 | 1 | 36 |
| At least 31 | 13 | 7 | 6 |

A sum of 31 over two retained stages implies at least 16 in one
stage, where the proposed non-Cauchy growth rule starts to shrink
the next timestep even with a small error estimate. The column in
the saved history can include a discarded second-stage solve.
The observed sum is a useful warning in this interval. It cannot
identify which stage was expensive or whether an update used a
Cauchy direction. These samples cluster in time and share a physical
trajectory. The high-count cases all occur in the last 30 steps.
They are not independent trials of a classifier.

The [screening code](../../../../../../../../test/check_stream_growth_caps.py)
uses conservative bounds. Each retained stage requires at least two
H₂ requests including cache hits. A discarded endpoint requires at
least one request per material solve. Each such solve is bounded by
the configured 25 iterations. An endpoint retry using a fresh matrix
can occur only if the first stage used at most ten iterations.
Enumerate the resulting range of possible retained maxima and both
Cauchy flags. Reject any original ceiling below the observed proposal.
Physical limits and time-error control can reduce the duration further.
These bounds alone leave 35 possible cuts, none certain. Direct
replay supplies the missing stage information.

## Comparison design

Use the saved step 125 state and angular history. Replay the original
steps 126 and 127 with detailed Newton traces. Independently repeat
126 using the [growth rule](../../../../../../../../scripts/cloud_stream_growth.jl)
and the original radiation transport. Require exact equality of all
material state fields except the proposal, the angular digest and
stored angular sources at 126. Each arm must reach both clock words
of the original step 128. Only the trial needs a cap to land at that
target. Include rejected attempts in linear work. The sum of Newton
counts on accepted steps is a separate statistic. Compare profile
differences without assuming that either solution is exact.

## What failed on the original trajectory?

Step 126 had a time error estimate of 0.00885. The [four material
solves](trace/126/solves.csv) took 16 and 15 Newton iterations in
the first stage and 18 and 12 in the second. The controller uses
31, the larger of the two sums. The first stage alone rules out
sharing its matrix with the second. The [proposed cap](trial/growth.csv)
changes the growth factor from 1.35 to 0.85, reducing the next
duration from 1.24984 × 10⁹ to 7.86936 × 10⁸ s.

At 127 the original proposal failed in the **first** stage. After
one [H₂ refresh](trace/127/closure.csv), the next material solve
used 25 Newton iterations and 1,575 linear iterations. Each of its
50 [linear calls](trace/127/linear.csv) met its requested target.
All 300 [Newton line searches at individual trial lengths](trace/127/trials.csv)
failed. In every trial the largest discrepancy between the measured
weighted row and the predicted reduction was the constrained LW
energy equation in shell 6. The free part of the residual alone
would have met the descent test in 275 cases. This does not justify
dropping constrained equations from the test.

The peak weighted row **before** the search was gas energy. The
largest raw correction was LW energy in shell 7. Its weight was
at least 1.47 × 10⁻⁵, above the extra 10⁻⁸ weak-group threshold in
`5c940226`. This comparison identifies one direction the new rule
would not directly constrain. Other rows can still alter the search.
The [25 Cauchy updates](trace/127/cauchy.csv) reduced the merit
from 2.13506 × 10⁻⁶ to 2.11707 × 10⁻⁶, less than 1%. Increasing
the iteration limit offers little promise here.

Contrast the [109-iteration step](../../../../../../z19-gravity-time/candidate/hot/helium/step266/README.md)
in Run 60, where repeating 34 short gas solves dominated. The
guard against unnecessary endpoint retries cannot affect a failed
first stage. A more useful direction here is to include the
constrained LW equation in the direction calculation, then require
descent and recheck the [physical flux](../lw/solver/README.md).

The [follow-up replay](../lw/solver/moments/README.md) instead
alternates a restricted LW solve with full material solves. It
clears this specific failure without changing the growth ceiling.

## Equal-time result

**Keep the current defaults.** Both policies rejected the first
proposal at 127. The shorter proposal still failed. The [trial](trial/steps.csv)
then took four steps to cover the same 1.2498397442 × 10⁹ s as the
[two original steps](../leg/steps.csv). This comparison excludes
the identical advance through 126, avoiding a one-transfer startup
difference between a cold cache and the running solver.

| From the end of 126 | Original | Growth ceilings from 5c940226 |
|---|---:|---:|
| Accepted steps | 2 | 4 |
| Newton rejections | 1 | 1 |
| Time-error rejections | 0 | 0 |
| Newton iterations on accepted steps | 83 | 150 |
| All GMRES iterations | 4,664 | 6,387 |
| H₂ transfers excluding cache hits | 12 | 24 |
| Infrared calls | 5,800 | 7,994 |
| Measured seconds | 449 | 530 |

The trial used 36.9% more linear iterations. It was already at
5,416 before its final shortened step. Peak process RSS in the
[trial](trial/cost.csv) was 6.57 GB. The [reference timing](../leg/cost.csv)
comes from the original run. Concurrent machine load can affect
these times. The trial stepped down repeatedly and its last duration
was limited by the comparison clock. This interval was selected
for an observed retry. The [earlier interval](../../../fluence/retries/README.md)
favored the proposed ceiling under a sequence of time-error retries.

The [independent checkpoint audit](check/checked.csv) includes
the common anchor advance in both totals. All material state fields
except the next proposal and all angular history fields agree at
126. Both clock words agree at the final endpoints. In this full
window the sum of absolute adjusted energy imbalances divided by
integrated H₂ escape fell from 4.65 × 10⁻⁶ to 4.49 × 10⁻⁷.
The [largest relative differences](check/matched.csv) in temperature
and density were 5.80 × 10⁻⁶ and 1.63 × 10⁻⁶ respectively. The
absolute change in molecular hydrogen fraction reached 2.52 × 10⁻⁷.
The [LW peak](check/band.csv) moved from shell 5 to shell 2.
The maximum pointwise difference was 27% of the original peak.
Both pass the necessary thin bound on all 71 tested faces.
More time resolution is needed to decide which profile is closer.

In the [original step 126](peaks.csv), LW energy or momentum supplied
the largest weighted row in 55 of 61 Newton iterations. Nuclear and
convection rows never supplied that peak. Of 65 linear calls, 33
missed the requested target. That differs from the subsequent
stalled solve described above. There is no basis here to change
nuclear mixing, the conservative turbulence operator, backward
Euler fallback or general convergence tolerances. The separate
[guarded endpoint recovery](../../../../../newton/infrared/recovery/solver/README.md)
remains useful when the earlier stage has had no effect on the
failed endpoint.

The explorer uses the verified original traces. It excludes the
alternative trajectory, whose step 130 is at the clock of original
step 128.

## Reproduction

Use the [pinned environment](../../README.md#reproduce-the-solve)
with an empty OUT and a single Julia and BLAS thread. The original
native states are included here. Use the original steps table in
the trial contract, including the entire prefix through step 130.

```bash
set -eo pipefail
r=docs/verification/z19-ion-secant/characteristics/coupled/restart
d="$r/through130"
g="$d/growth"
series="$OUT/read130"
inputs=("$TABLES" "$Y" "$pin" "$OUT/schedule.csv")
"${j[@]}" scripts/pack_ir_coupled.jl unpack "$d/cloud.h5" "$series"
cat "$r/through120/restart.csv" > "$series/restart.csv"
tail -n+2 "$d/leg/restart.csv" >> "$series/restart.csv"
cp -R "$g"/checkpoint-* "$series/"
python3 -B test/check_stream_newton.py "$series" "$g/trace" "$OUT/stages.csv"
cmp "$g/trace/stages.csv" "$OUT/stages.csv"
python3 -B test/check_stream_growth_caps.py "$series" "$Y/config.toml" 23 "$OUT/caps.csv" \
    "$g/trace" "$g/trial" "$OUT/peaks.csv"
cmp "$g/caps.csv" "$OUT/caps.csv"
cmp "$g/peaks.csv" "$OUT/peaks.csv"
"${j[@]}" test/check_stream_window.jl "${inputs[@]}" "$series" "$g/trial" "$OUT/check" growth 128
diff -r "$g/check" "$OUT/check"
```

To repeat the solves, leave the archived bundles unchanged. Timing
and file metadata can differ on regeneration.

```bash
"${j[@]}" scripts/cloud_stream_newton.jl "${inputs[@]}" "$series" "$OUT/trace" 126 127
python3 -B test/check_stream_newton.py "$series" "$OUT/trace" "$OUT/trace/stages.csv"
cmp "$g/trace/stages.csv" "$OUT/trace/stages.csv"
"${j[@]}" scripts/cloud_stream_growth_window.jl "${inputs[@]}" "$OUT/trial" \
    "$series/checkpoint-125" "$series/steps.csv" 128
cmp "$g/trial/steps.csv" "$OUT/trial/steps.csv"
"${j[@]}" test/check_stream_window.jl "${inputs[@]}" "$series" "$OUT/trial" "$OUT/replayed" growth 128
diff -r "$g/check" "$OUT/replayed"
```
