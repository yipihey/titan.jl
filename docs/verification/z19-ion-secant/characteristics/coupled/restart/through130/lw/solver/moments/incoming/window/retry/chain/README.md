# LW radiation from the end of step 66 to the clock of step 93

The conditional solver reached **both clock words** of reference
step 93 at its own step 92. It retained the original angular
source, material equations, time controller and acceptance thresholds.
It required a separate Newton solve for the LW radiation equations.
The [comparison](interval.csv) starts after native Run 66 step 66,
before the first central sign discrepancy in this window.

| Same elapsed time | Run 66 | Conditional solver |
|---|---:|---:|
| Advances | 27 | 26 |
| Stage retries | 2 | 0 |
| Time-error retries | 7 | 6 |
| Newton iterations on accepted attempts | 518 | 579 |
| GMRES iterations including retries | 12,407 | 8,925 |
| Infrared calls | 18,054 | 18,912 |
| H₂ transfers excluding cache hits | 169 | 155 |
| H₂ escape (erg) | 1.291227 × 10⁴⁷ | 1.291755 × 10⁴⁷ |
| Central LW sign disagreements at stored endpoints | 6 | 0 |

The conditional result uses three consecutive, separately audited
legs. Each continuation consumes its own predecessor’s unedited
native checkpoint and radiation history. The [ordinary path](../../README.md)
took steps 67–72. The [full proposal](../README.md) from that
checkpoint used the angular predictor at 73. The [new leg](path/steps.csv)
took steps 74–92. The table excludes the failed diagnostic at 73,
other experiments and fresh-process restart checks. The two
trajectories differ in intermediate times and number of restarts.
The 28% reduction in GMRES work does not establish a speedup.
The additional restricted corrections use their own linear algebra.

## How accurate is the endpoint?

At the final clock the unmodified run has +0.02147 erg s⁻¹ through
the first shell’s outer face and its closure requires −0.04253.
For the [conditional path](audit/centres.csv) the two values are
+0.02198969 and +0.02198970 erg s⁻¹. Each closure uses its own
radiation state. Signed disagreement here compares the two
luminosities in one solution, normalized to the larger magnitude.
The maximum mismatch in the conditional path was 1.57 × 10⁻⁶.
All 1,644 tested [thin faces](audit/band.csv) on the new leg
satisfy the necessary physical bound.

At this [equal time](audit/same_clock.csv) the largest temperature
and density differences are 0.241% and 1.54% relative to Run 66.
The largest absolute LW energy difference is 5.93 × 10⁻²³ erg cm⁻³.
Integrated H₂ escape differs by 0.041% over the common interval.
Agreement with the closure is a consistency check. The different
timestep histories preclude attributing the gas changes solely to
the LW treatment. Neither trajectory serves as an exact solution.

## Solver checks

The [choices](path/choices.csv) include rejected attempts. Of 98
restricted solves, 95 converged from the ordinary starting point.
At 80, 90 and 91 an infeasible direction required the angular
estimate. All 98 [incoming full-system checks](path/incoming.csv)
passed, each with a fresh Newton direction and a recomputed residual.
The [update audit](rows.csv) includes 227 restricted corrections.
The [19-step ledger](audit/checked.csv) reports the absolute adjusted
energy imbalance relative to integrated H₂ escape as 4.85 × 10⁻⁸.
The [step timers](path/cost.csv) sum to 1,687 s including 420 s of
reported compilation. Peak process RSS was 6.97 GB.

## Restart

The [independent restart](refinement/restart/steps.csv) used the
conditional checkpoint at 91, a new process and a fresh workspace.
The [comparison](refinement/audit-restart/matched.csv) found zero
differences at step 92. The checker also required exact equality
of the native material state, angular digest and source history,
the step row and all HDF5 profile datasets. The cold line cache
needed [six transfers instead of five](refinement/audit-restart/checked.csv).

## Subdividing the final interval

From the same step 91 checkpoint, one, two and four advances each
covered 8.69490901231108 × 10⁹ s and reached the exact two-word
clock of reference step 93. The [work ledger](refinement/audit/checked.csv)
shows 782, 1,414 and 2,211 GMRES iterations respectively, with no retries.

| Maximum absolute difference across shells or faces | One vs two | Two vs four |
|---|---:|---:|
| Temperature (K) | 0.002579 | 0.000646 |
| Density (g cm⁻³) | 1.956 × 10⁻²⁰ | 4.942 × 10⁻²¹ |
| H₂ abundance | 3.774 × 10⁻⁷ | 9.400 × 10⁻⁸ |
| LW energy density (erg cm⁻³) | 1.017 × 10⁻²⁸ | 3.210 × 10⁻²⁹ |
| LW flux (erg cm⁻² s⁻¹) | 1.530 × 10⁻¹⁹ | 3.736 × 10⁻²⁰ |

The [native profiles](refinement/profiles.csv) show a roughly fourfold
decrease for temperature, density, H₂ and LW flux. The largest LW energy
difference moves from shell 1 to 51. Summing absolute LW energy density
differences weighted by shell volume and dividing by the finer solution’s
total LW energy gives 1.28 × 10⁻⁸ then 1.43 × 10⁻⁸. This measure did
**not** decrease. This short interval alone cannot establish convergence
of the radiation field over the collapse.

## Reproduction

Follow the [parent setup](../README.md) including its `w`, `series`
and `inputs` variables. The target file must be the complete reference
through 130 because it is hashed into the contract. The compressed
archive contains the shell updates and full-solve rechecks. Use a
fresh output directory.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
q="$w/retry/chain"
cp -R "$q/path" "$OUT/restored"
tar -xzf "$q/updates.tar.gz" -C "$OUT/restored"
python3 -B test/check_lw_chain.py "$OUT/restored" "$OUT/rows.csv"
cmp "$q/rows.csv" "$OUT/rows.csv"
"${j[@]}" test/check_stream_lw_chain.jl "${inputs[@]}" "$w/retry/full" "$series" \
    "$OUT/restored" "$OUT/audit-chain" 93
diff -r "$q/audit" "$OUT/audit-chain"
a=docs/verification/z19-ion-secant/characteristics/coupled/restart/through140
"${j[@]}" scripts/pack_ir_coupled.jl unpack "$a/cloud.h5" "$OUT/reference140"
cp "$a/history/"*.csv "$OUT/reference140/"
python3 -B test/check_lw_interval.py "$OUT/reference140" "$a/lw/history.csv" "$w" \
    "$OUT/restored" "$OUT/audit-chain" "$OUT/interval.csv"
cmp "$q/interval.csv" "$OUT/interval.csv"
```

Use the parent continuation command to regenerate the conditional
leg. Repeat the checks with the newly generated directory in place
of `$OUT/restored`. No trial state enters the explorer’s Run 66.

Repeat the restart and compare to the same original parent. For
an archive-only check, set `repeat="$q/refinement/restart"` and
skip the first Julia command below.

```bash
repeat="$OUT/restart92"
"${j[@]}" scripts/cloud_lw_chain.jl "${inputs[@]}" "$OUT/restored" "$repeat" 92 93 "$series/steps.csv"
python3 -B test/check_lw_chain.py "$repeat" "$OUT/restart.csv"
cmp "$q/refinement/restart.csv" "$OUT/restart.csv"
"${j[@]}" test/check_stream_lw_refinement.jl "${inputs[@]}" "$series" "$OUT/restored" \
    "$OUT/check-restart" 93 "$repeat"
diff -r "$q/refinement/audit-restart" "$OUT/check-restart"
```

Use the same parent for both subdivisions. For archive verification
only, replace `dir="$OUT/$name"` with `dir="$q/refinement/$name"`
and skip the simulation inside the loop.

```bash
branches=("$repeat")
for name in half quarter; do
    if [[ $name == half ]]; then n=2; else n=4; fi
    dir="$OUT/$name"
    "${j[@]}" scripts/cloud_lw_refine_chain.jl "${inputs[@]}" "$OUT/restored" \
        "$dir" 92 93 "$series/steps.csv" "$n"
    python3 -B test/check_lw_chain.py "$dir" "$OUT/$name.csv"
    cmp "$q/refinement/$name.csv" "$OUT/$name.csv"
    branches+=("$dir")
done
"${j[@]}" test/check_stream_lw_refinement.jl "${inputs[@]}" "$series" \
    "$OUT/restored" "$OUT/check-split" 93 "${branches[@]}"
diff -r "$q/refinement/audit" "$OUT/check-split"
python3 -B test/check_lw_convergence.py "$OUT/check-split" "${branches[@]}" "$OUT/profiles.csv"
cmp "$q/refinement/profiles.csv" "$OUT/profiles.csv"
```
