# One step covering the time of Run 66 steps 133–135

The initial proposal at 133 reached the [original clock at 135](audit/checked.csv)
in one attempt when the BDF stage used a restricted Lyman–Werner
(LW) starting estimate. This remains an experimental solver test.
The trial consumes the original [132 checkpoint](../checkpoint-132/sha256)
and never replaces a Run 66 state.

## Isolating the solver change

The [reference](../README.md#where-the-iterations-went) retries
twice. The first failure is in the second BDF material solve. The
[control](control/reason.txt) applies the previously tested
[correction after each material solve](../../through130/lw/solver/moments/incoming/README.md).
It passes both TR checks but fails in the first BDF material solve,
before the radiation correction can run.

The [trial](../../../../../../../../scripts/cloud_lw_endpoint.jl)
uses the same equations, angular source, H₂ transfer, tolerances and
material iteration limits. **Before each BDF material solve**, it
also solves the LW equations at fixed material state. A candidate
must be positive and satisfy the same radiation tests. Only the
starting values for group 3 change. Every material solve still
takes place. The original post-solve correction and full-system
check are required before proceeding with H₂ closure. The TR shell
records and incoming checks agree exactly with the control.

| Work over 1.749375693 × 10⁹ s | Run 66 | Trial |
|---|---:|---:|
| Accepted steps | 3 | 1 |
| Stage retries | 2 | 0 |
| Newton iterations, accepted attempts | 144 | 47 |
| GMRES iterations, all attempts | 9,263 | 1,333 |
| Additional restricted Newton corrections | 0 | 15 |
| H₂ transfers excluding hits | 22 | 6 |
| Infrared calls | 11,541 | 1,893 |

The [initial BDF solves](updates.csv) needed four and zero
corrections. Together the post-solve corrections required eleven.
Each of the four [full-system checks](trial/incoming.csv) recomputed
the weighted residual and a new Newton direction. The cold
[step timer](trial/cost.csv) reported 559 s including 408 s of
compilation. Different compilation and load preclude a wall-time
speedup claim. The trial's local error estimate was 0.04388.

## Limits

Across the 70 [fully thin LW faces](audit/band.csv), the maximum
normalized flux mismatch falls from 3.41 × 10⁻⁷ to 5.19 × 10⁻¹⁶.
Both pass the necessary physical bound. The peak LW energy differs
by **20.2%**. At the [same time](audit/matched.csv) the maximum
relative temperature and density differences are 6.04 × 10⁻⁶
and 2.66 × 10⁻⁵ respectively. Integrated H₂ escape increases by
6.23 × 10⁻⁵ relative to the original interval. The adjusted absolute
energy imbalance divided by H₂ escape increases from 8.05 × 10⁻⁸
to 5.01 × 10⁻⁷. A smaller closure residual alone cannot establish
temporal or thermal accuracy. The [earlier comparison](../../through130/lw/solver/moments/incoming/window/retry/chain/README.md)
addresses a different physical interval.

## Timestep refinement

From native checkpoint 132 the [two half steps](refinement/half/steps.csv)
reach the same two-word clock with zero retries, 83 Newton and 2,387
GMRES iterations. The [adjusted imbalance](refinement/audit-half/checked.csv)
falls from 5.01 × 10⁻⁷ to 1.36 × 10⁻⁷ of H₂ escape. The maximum
[temperature difference](refinement/audit-half/matched.csv) from the
single trial step is 0.00349 K. The maximum LW energy density change
is 4.54 × 10⁻²⁷ erg cm⁻³, or 0.00288% of the finer peak. This is
small compared with the 20.2% difference from the original solver.
The shell of maximum energy density moves from 1 to 28, so peak
location alone is a poor comparison.

Four [quarter steps](refinement/quarter/steps.csv) also land at the
two-word clock of reference step 135, from the same checkpoint at
132. All 16 post-correction full-system checks passed. The
[interval budget](refinement/audit/checked.csv) records 151 Newton
iterations and 4,190 GMRES iterations with zero retries. The adjusted
imbalance decreases again to 3.51 × 10⁻⁸ of H₂ escape.

| Maximum absolute change over the grid | One to two steps | Two to four steps |
|---|---:|---:|
| Temperature (K) | 0.003491 | 0.000823 |
| Density (g cm⁻³) | 2.429 × 10⁻¹⁹ | 6.124 × 10⁻²⁰ |
| H₂ abundance | 5.019 × 10⁻⁶ | 1.249 × 10⁻⁶ |
| LW energy density (erg cm⁻³) | 4.541 × 10⁻²⁷ | 3.495 × 10⁻²⁸ |
| LW flux (erg cm⁻² s⁻¹) | 6.607 × 10⁻¹⁹ | 1.430 × 10⁻¹⁹ |

Independent [profile comparisons](refinement/profiles.csv) use every
shell for scalar quantities and every face for flux. The shell volume
weighted absolute change in LW energy density divided by the finer
solution’s total LW energy decreases from 8.45 × 10⁻⁹ to 4.38 × 10⁻⁹
here. The earlier [step 92 test](../../through130/lw/solver/moments/incoming/window/retry/chain/README.md)
showed a small increase in that measure. These short intervals do
not establish convergence across the whole cloud evolution.

### Separating solver error from timestep error

The [coincident clocks](refinement/coincident.csv) give a particularly
useful control. Starting at checkpoint 132, Run 66 accepted a half
step after a rejected proposal. The trial took that very same duration
as its first half step. At this first common endpoint, step 133,
the maximum absolute temperature difference was 5.67 × 10⁻¹¹ K and
the H₂ fraction differed by at most 2.64 × 10⁻¹⁶. Central LW energy
density changed from 2.0374 × 10⁻²² to 1.5193 × 10⁻²² erg cm⁻³,
a 25.43% decrease. The absolute difference summed over shell volumes
was only 7.48 × 10⁻¹⁶ of the reference LW energy.

The measured versus required powers on the first shell’s outer
face were 0.475 versus 101.474 erg s⁻¹ in Run 66 and 0.483430018
versus 0.483430016 erg s⁻¹ in the trial. Each requirement uses that
solution’s own angular field and energy densities. The discrepancy
survives identical accepted timing. Global energy closure can hide
this local error. These tests leave spatial and angular resolution
open and do not separate the effects of the predictor, the correction
and the original retry.

## Consecutive adaptive steps

The [adaptive trial](adaptive/leg/steps.csv) starts again at reference
checkpoint 132. Its first step reproduces the standalone full
proposal exactly, including the native state, angular history and
all profile datasets. No solution data from subsequent reference
steps enter the trial. The end time is the two-word clock of 140,
5.99868 × 10⁹ s after the start.

| Same elapsed time | Reference | Adaptive trial |
|---|---:|---:|
| Accepted steps | 8 | 5 |
| Newton retries | 2 | 0 |
| Newton iterations on accepted attempts | 359 | 212 |
| GMRES iterations including retries | 16,074 | 5,926 |
| H₂ transfers excluding hits | 47 | 30 |
| IR sweep requests | 19,842 | 8,396 |
| Absolute adjusted energy imbalance / H₂ escape | 2.067 × 10⁻⁵ | 2.153 × 10⁻⁷ |

The [timing audit](adaptive/audit/timing.csv) independently reconstructs
the remaining interval at high precision. Only the first two steps
take the controller's full proposal. The remaining interval cannot
be represented as one Float64 duration. The comparison therefore
halves the remaining time twice and then lands exactly. These last
three durations arise from matching the target clock.

At this [common endpoint](adaptive/audit/matched.csv), H₂ escape
increases by 0.00758%, the maximum temperature difference is
0.00412 K and the maximum relative density difference is 5.98 × 10⁻⁵.
The [maximum normalized thin-face mismatch](adaptive/audit/band.csv)
at the end falls from 3.93 × 10⁻⁸ to 1.05 × 10⁻¹⁵. All
[24 post-correction checks](adaptive/updates.csv) pass.
[Step timers](adaptive/leg/cost.csv) sum to 1,048 s, including 420 s
reported compilation. Peak process RSS was 6.82 GB. The trial adds
dense radiation solves and extensive logging. GMRES counts alone
cannot predict the wall time of a production implementation.

### Cold restart of the last step

Starting a new process at **trial checkpoint 136** reproduced
[trial step 137](adaptive/restart/audit/checked.csv) at the reference
clock of 140. All step fields, both radiation stages, the material
state, angular digest and retained source history match exactly.
Both solves took 37 Newton iterations and 973 GMRES iterations.
The [restart log](adaptive/restart/leg/restart.csv) records six
transfers. The uninterrupted process reused one cached result and
computed five. This tests one restart on the experimental path.

## Reproduction

Use the [parent setup](../README.md#reproduction). For the saved
comparison use the unpacked profiles with the needed checkpoints.
For regeneration use fresh output paths and the same reference.

```bash
p="$a/endpoint"
ref="$OUT/read140"
cp -R "$a"/checkpoint-{132,133,134,135} "$ref/"
python3 -B test/check_lw_endpoint.py "$p/control" "$p/trial" "$OUT/updates.csv"
cmp "$p/updates.csv" "$OUT/updates.csv"
"${j[@]}" test/check_stream_window.jl "${inputs[@]}" "$ref" "$p/trial" "$OUT/check" endpoint 135
diff -r "$p/audit" "$OUT/check"
```

The first command below is expected to stop before producing a step.
Keep the failure record. The remaining commands test the estimate.

```bash
if "${j[@]}" scripts/cloud_lw_certificate.jl "${inputs[@]}" "$ref" "$OUT/control" 133 original \
    >"$OUT/control.log" 2>&1; then exit 1; fi
grep 'Initial material solve failed' "$OUT/control.log"
"${j[@]}" scripts/cloud_lw_endpoint.jl "${inputs[@]}" "$ref" "$OUT/endpoint" 133
python3 -B test/check_lw_endpoint.py "$OUT/control" "$OUT/endpoint" "$OUT/recheck.csv"
cmp "$p/updates.csv" "$OUT/recheck.csv"
"${j[@]}" test/check_stream_window.jl "${inputs[@]}" "$ref" "$OUT/endpoint" "$OUT/repeat" endpoint 135
diff -r "$p/audit" "$OUT/repeat"
```

For subdivision, start again from the original checkpoint. To
verify the archive, set `half="$p/refinement/half"` and omit the
simulation command. The dash checks a trial without requiring the
failed control to have the same timestep.

```bash
half="$OUT/half"
"${j[@]}" scripts/cloud_lw_endpoint_refine.jl "${inputs[@]}" "$ref" "$half" 133 2
python3 -B test/check_lw_endpoint.py - "$half" "$OUT/half.csv"
cmp "$p/refinement/half.csv" "$OUT/half.csv"
"${j[@]}" test/check_lw_endpoint_series.jl "${inputs[@]}" "$ref" "$OUT/check-half" \
    133 "$p/trial" "$half"
diff -r "$p/refinement/audit-half" "$OUT/check-half"
```

For the second halving use `quarter="$p/refinement/quarter"` for an
archive check and omit the simulation command. The last comparison
uses the stored reference bundles at steps 133 through 135.

```bash
quarter="$OUT/quarter"
"${j[@]}" scripts/cloud_lw_endpoint_refine.jl "${inputs[@]}" "$ref" "$quarter" 133 4
python3 -B test/check_lw_endpoint.py - "$quarter" "$OUT/quarter.csv"
cmp "$p/refinement/quarter.csv" "$OUT/quarter.csv"
"${j[@]}" test/check_lw_endpoint_series.jl "${inputs[@]}" "$ref" "$OUT/check-split" \
    133 "$p/trial" "$half" "$quarter"
diff -r "$p/refinement/audit" "$OUT/check-split"
python3 -B test/check_lw_convergence.py "$OUT/check-split" "$p/trial" "$half" "$quarter" \
    "$OUT/profiles.csv" "$a" "$OUT/coincident.csv"
cmp "$p/refinement/profiles.csv" "$OUT/profiles.csv"
cmp "$p/refinement/coincident.csv" "$OUT/coincident.csv"
```

The adaptive trial also checks the reference interval from its
native bundles. Use the exact full steps file through 140. For
archive verification set `leg="$p/adaptive/leg"` and omit the
simulation command.

```bash
cp -R "$a"/checkpoint-{136,137,138,139,140} "$ref/"
leg="$OUT/adaptive140"
"${j[@]}" scripts/cloud_lw_adaptive.jl "${inputs[@]}" "$ref" "$leg" 133 140 "$ref/steps.csv" reference
python3 -B test/check_lw_endpoint.py - "$leg" "$OUT/adaptive-updates.csv"
cmp "$p/adaptive/updates.csv" "$OUT/adaptive-updates.csv"
"${j[@]}" test/check_lw_endpoint_series.jl --adaptive "${inputs[@]}" "$ref" \
    "$OUT/verified-adaptive140" 133 140 "$p/trial" "$leg"
diff -r "$p/adaptive/audit" "$OUT/verified-adaptive140"
```

To check the saved cold restart, use `repeat="$p/adaptive/restart/leg"`
and skip the simulation. Keep the same reference clock file even
when loading a checkpoint from the trial.

```bash
repeat="$OUT/resumed137"
"${j[@]}" scripts/cloud_lw_adaptive.jl "${inputs[@]}" "$leg" "$repeat" 137 140 "$ref/steps.csv" restart
python3 -B test/check_lw_endpoint.py - "$repeat" "$OUT/resumed137.csv"
cmp "$p/adaptive/restart/updates.csv" "$OUT/resumed137.csv"
"${j[@]}" test/check_lw_endpoint_series.jl --adaptive "${inputs[@]}" "$ref" \
    "$OUT/rechecked140" 133 140 "$p/trial" "$leg" "$repeat"
diff -r "$p/adaptive/restart/audit" "$OUT/rechecked140/restart"
for f in "$p/adaptive/audit/"*.csv; do cmp "$f" "$OUT/rechecked140/${f##*/}"; done
```
