# Why Run 60 needs more Newton iterations

The [solver ledger](solver.csv) sums Newton iterations over the
accepted attempt. Each stage alternates a gas solve with a transfer
refresh. The [stage history](h2_stages.csv) counts those gas solves.
The two columns have different meanings. Neither counts iterations
internal to the 63-level line transfer calculation.

| Step | Δt (yr) | Gas solves TR + endpoint | Newton | Newton / solve | GMRES | Peak line τ | Lines with abs(τ) ≥ 1 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 242 | 5.92 | 2 + 2 | 35 | 8.75 | 1,013 | 1.19 | 1 |
| 250 | 48.41 | 5 + 5 | 76 | 7.60 | 2,419 | 2.64 | 5 |
| 258 | 29.05 | 9 + 10 | 98 | 5.16 | 3,517 | 10.98 | 19 |
| 266 | 12.25 | 17 + 17 | 109 | 3.21 | 4,002 | 49.50 | 34 |
| 268 | 9.19 | 17 + 18 | 108 | 3.09 | 3,944 | 66.01 | 37 |

The [work breakdown](work.csv) shows 8.5 times as many gas solves
at 266 as at 242. Newton iterations per gas solve fell by 63%.
The product increased by a factor of 3.11. Linear iterations per
Newton iteration rose from 28.94 to 36.72. The latter is close to the
configured limit of 40 iterations per GMRES call. A Newton iteration
can use multiple calls. These numbers alone do not count exhausted
linear solves. A [replay of every linear solve](krylov/README.md)
found that 26 of the 28 calls reaching 40 iterations at step 266
met their prescribed targets.

The [decline after the peak](decline/README.md) includes a controlled
timestep comparison at the same initial state and separate angular
and frequency refinements up to line optical depth 912.

At each listed step all transfer calls including cache hits equal
the number of gas solves plus two initial fields. This check matters
because failed attempts add GMRES work, and rebuilding the endpoint
Jacobian can add Newton work without adding a recorded final stage.
Elsewhere read the ratios with [extra calls](work.csv) in mind.

The [depth measurements](depth.csv) use the systemic frequency on the
diameter through the origin. They measure individual H₂ transitions
at the saved endpoint. They exclude continuum opacity. Larger depth,
a growing molecular abundance and a changing timestep occur together.
The table by itself cannot identify the individual effects.

## Coupling algorithm

The existing material Jacobian differentiates the local populations
and spin response while holding the radiation coefficients fixed.
After solving for the gas, Titan recomputes the nonlocal radiation
field. Two tests stop this iteration. The global test sums absolute
changes of the shell powers relative to the sum of absolute refreshed
powers. The local test takes the largest absolute power change times
the stage coefficient in seconds divided by shell mass and sound
speed squared. Both must be at most 10⁻⁶. A small central shell can
control the second even if it hardly affects the first.

The [offline predictor](../../../../scripts/cloud_line_iteration.jl)
uses the [previously tested secant method](../../z19-wide/three-body/iteration/README.md)
to estimate the radiation field for the next gas solve. It combines
two successive freshly transferred fields using the signed local
defects. A predicted input can never give acceptance. The gas must
be solved again with the unmodified field and the transfer must pass
both original tests. This experiment leaves the managed solver,
controller and tolerances unchanged.

## Replaying the same step with a predictor

The [trace](iterations.csv) of the step 266 midpoint starts with
13 Newton iterations. The next nine gas solves each take two to
four iterations. Throughout these ten solves, the largest thermal
discrepancy is in shell 2. Its held cooling initially exceeds the
refreshed loss by 4.87 × 10¹⁷ erg s⁻¹. Over the TR stage coefficient
of 2.265 × 10⁸ s this amounts to 3.69% of the shell acoustic energy.
The discrepancy falls with the same sign. At solve 13 the global
test passes but the largest thermal defect is still 1.25 × 10⁻⁵.
The last few iterations move the peak among shells 1–3. Solves
15–17 each need just one Newton iteration. That final sequence
reflects slow convergence of the radiation field seen by the gas.

| Step and method | Gas solves | Newton | GMRES | Transfer calls | Step seconds |
|---|---:|---:|---:|---:|---:|
| 266 original | 17 + 17 | 109 | 4,002 | 36 | 574.55 |
| 266 secant | 10 + 10 | 80 | 2,832 | 22 | 136.66 |
| 268 original | 17 + 18 | 108 | 3,944 | 37 | 201.32 |
| 268 secant | 10 + 12 | 78 | 2,769 | 24 | 138.50 |

Each [pair](comparison.csv) starts from a fresh workspace and the
preceding original checkpoint. Both controls recover the complete
saved state exactly. The first transfer in a new workspace accounts
for one extra call compared with live execution. No retries occurred.
Both trials land at the exact two-part reference clock.

The first control includes 367.72 s of compilation. Compare costs
only at 268 where both sides report zero compilation. The [timed
gas solves](trace.csv) fell from 142.38 to 100.25 s and the refreshes
following them from 54.49 to 34.25 s. These two timers exclude the
initial field and other stage overhead. The complete step took 31.2%
less time and allocated 5.50 GB cumulatively versus 7.82 GB. Allocation
volume counts repeated use of storage. Each timing is a single sample.

The largest absolute temperature differences in the [266](profile-266.csv)
and [268](profile-268.csv) profiles were 0.000354 and 0.000143 K,
both in shell 2. The largest changes in any chemical abundance were
5.23 × 10⁻⁹ and 3.44 × 10⁻⁹. Step-integrated escaping energy changed
by 1.93 × 10⁻⁸ and 4.95 × 10⁻⁹ in relative terms. Signed energy
imbalance divided by escape changed from −3.01 × 10⁻⁸ to +2.97 × 10⁻⁹
at 266 and from −2.32 × 10⁻⁸ to −2.10 × 10⁻⁸ at 268. All accepted
[coupling tests](closure.csv) used a final ordinary field. These
paired steps establish local agreement at the original tolerance.

## Solver option and stage histories

The opt-in implementation in `science-line-secant` at `a52939eb`
includes the gravity and transient IR updates from Run 60. The default
remains Picard. Use `--h2-iteration secant` only on a new cloud with
H₂ transfer. The managed Run 60 checkpoints keep their original
solver and configuration. The native replay below tests a separate
copy of each starting state.

Both [unmodified controls](typed/comparison.csv) reproduced their
Run 60 endpoints exactly. Both predictor trials reproduced every HDF5
state dataset of the offline predictions. In the warmed pair at step
268, the native solver took 141.72 s with prediction versus 205.56 s
without it. The [stage history](typed/closure.csv) records 14 predictions
at step 266 and 16 at step 268. The work, initial thermal mismatch
and final peak shell agree with the independent iteration trace.
These comparisons test the implementation at the original tolerances.

At `a52939eb`, smoke, a two-step 12-shell Eulerian run with
`--h2-iteration secant`, workflow (63 checks) and solver (12,571
checks) passed. Production passed 395 of 399 checks. All four
[pre-existing failures](../recovery/projection/decreases/README.md)
and the directional derivative measurements agree with the original
solver after excluding elapsed times. The smoke and workflow gates
include ordinary defaults. The paired replays above specifically
exercise prediction.

An [independent restart](typed/restart.csv) reproduced the secant
checkpoint at 266 from the original 265. A retained workspace and
a new workspace loaded from disk then gave identical complete state
and stage results at 267. The explorer produced identical values for
all 133 radial fields and 48 scalars at the restart. The state
datasets at 267 also matched the continuous predictor trial below.

To repeat with S pointing to the solver checkout, use the inputs and
environment in Reproduction below. Run the command from the verification
checkout. Only the trial configuration gains the secant setting, so
compare the state groups between implementations.

```bash
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S" \
  scripts/cloud_line_iteration.jl "$TABLES" "$Z" "$pin" "$OUT/native" 266 268
for k in 266 268
do
  h5diff -q "$OUT/line268/trial-$k.h5" "$OUT/native/trial-$k.h5" /state
done
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S" \
  scripts/check_cloud_restart.jl "$TABLES" "$Z" "$pin" 266 "$OUT/restart" \
  "$OUT/native/trial-266.h5" --secant
```

## Continuous comparison over 62.517 years

The predictor was applied continuously across steps 266–274 using
the process-local experiment on `f9eb08e3`. The trial started at 264
and reproduced checkpoint 265 exactly with the original iteration.
After that it used only the final reference clock as a stopping target.
Each of its [accepted steps](window/sequence.csv) matched both parts
of the [original clock](window/solver.csv). Both paths used TR-BDF2
with no retries. All totals below exclude the warmup at 265.

| Measure | Run 60 | Predictor |
|---|---:|---:|
| Gas solves | 293 | 193 |
| Newton iterations | 934 | 705 |
| GMRES iterations | 33,563 | 24,937 |
| Transfer computations | 302 | 202 |
| Cache hits | 9 | 9 |
| Elapsed seconds in the solver | 1,717.13 | 1,260.47 |
| H₂ escape (erg) | 2.36121872 × 10⁴⁵ | 2.36121890 × 10⁴⁵ |
| Signed imbalance (erg) | −4.838 × 10³⁷ | +1.675 × 10³⁸ |
| Sum of absolute imbalances divided by escape | 2.049 × 10⁻⁸ | 7.689 × 10⁻⁸ |

The [stage audit](window/line-work.csv) reconciles every Newton
iteration and transfer with the [iteration trace](window/iterations.csv).
139 solves used predicted coefficients. Both acceptance conditions
passed on fresh fields at every stage. The [costs](window/cost.csv)
include the trial logging and 0.122 s of compilation after warmup.
Peak process RSS reached 6.51 GB during warmup. The measured 26.6%
elapsed time reduction compares separate executions on the same machine.

Across [all nine matched profiles](window/matched.csv), the largest
temperature difference was 0.001033 K, the largest fractional density
difference was 1.096 × 10⁻⁶ and the largest chemical abundance change
was 3.33 × 10⁻⁸ in H₂. All three maxima occurred in shell 2 at step
274. The largest velocity difference was 0.0447 cm/s at face index 47.
The [final angular IR difference](window/directions.csv) reached
8.58 × 10⁻⁶ of the bath energy density on an outgoing ray.

The [absolute energy imbalance](window/summary.csv) rose by a factor
of 3.75. Most of it tracks the difference between the escaping energy
and the line loss held in the gas solves. The sum of absolute continuum
equation residuals changed by only 0.20%. Agreement at these clocks
establishes a local cost benefit. The larger imbalance and accumulated
density difference warrant testing at tighter coupling tolerance and
over other physical regimes before changing the default.

Repeat from the verification checkout using the variables below.

```bash
python3 -B scripts/cloud_prefix.py "$Z" 274 "$OUT/through274" --extend
cmp "$OUT/through274/prefix.sha256" "$p/window/prefix.sha256"
"${j[@]}" scripts/cloud_line_window.jl "$TABLES" "$Z" \
  "$OUT/through274/prefix.sha256" "$OUT/secant274" 265 274
python3 -B scripts/compare_projection_window.py "$Z" "$OUT/through274" \
  "$OUT/secant274" 265 274 "$OUT/verify274"
h5diff -q "$OUT/secant274/trial-266.h5" "$OUT/line268/trial-266.h5"
h5diff -q "$OUT/restart/continued.h5" "$OUT/secant274/trial-267.h5" /state
```

## Halving and quartering the physical step

Starting at checkpoint 265 with the original coupling, two
[consecutive half steps](half/sequence.csv) landed at both clock
components of 266. The [first TR defect](half/iterations.csv) fell
from 3.69% to 1.08%. The four stages took 12, 12, 13 and 13 gas
solves. Over the same physical interval this required 158 Newton and
5,519 GMRES iterations. Smaller steps reduced the work per stage
while raising total work.

The [largest temperature change](half/profile.csv) from one step to
two was 0.243 K in shell 2. Central density changed by 0.127% and
the central H₂ abundance by 0.000225. Integrated H₂ escape changed
by −0.0229%. The observed time discretization differences substantially
exceed the differences from changing the iteration at the original
step size.

The [quarter steps](quarter/sequence.csv) reach both components of
the clock at the [halfway point](quarter/mid.csv) and [endpoint](quarter/profile.csv).
Each run starts directly from the same checkpoint, with ordinary
coupling and the original tolerances. The columns below compare
successive endpoint profiles over all shells.

| Maximum absolute difference | 1 vs 2 steps | 2 vs 4 steps | Reduction factor |
|---|---:|---:|---:|
| Temperature (K) | 0.24279 | 0.09124 | 2.66 |
| Density (g/cm³) | 1.3260 × 10⁻¹⁵ | 3.4310 × 10⁻¹⁶ | 3.86 |
| H nuclei fraction in H₂ | 2.2496 × 10⁻⁴ | 5.7800 × 10⁻⁵ | 3.89 |
| Velocity (cm/s) | 31.18 | 7.17 | 4.35 |

The [four-step cost](quarter/work.csv) was 234 Newton and 7,965 GMRES
iterations. The change in integrated escape from two to four steps
was −0.00564%. Several differences decrease roughly fourfold but the
temperature difference falls more slowly. A single interval does
not establish a uniform convergence order.

The sum of absolute energy imbalances divided by H₂ escape increased
from 3.015 × 10⁻⁸ to 4.938 × 10⁻⁸ to 6.602 × 10⁻⁸ for one, two
and four steps. The fixed coupling tolerance leaves closure error in
every accepted stage. Refinement alone has not demonstrated convergence
of this budget. The half and quarter trials use no predictor.

## Reproduction

Use Run 60, the H₂ tables pinned in its input, Julia 1.12.6 and
the original solver checkout G at `f9eb08e3`. Run the scripts from
the verification checkout in separate processes. Use a new output
directory OUT. The commands below are sequential.

```bash
set -eo pipefail
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$G")
p=docs/verification/z19-gravity-time/line-work
dir="$OUT/through268"
pin="$dir/prefix.sha256"
python3 -B scripts/cloud_prefix.py "$Z" 268 "$dir" --extend
cmp "$pin" "$p/prefix.sha256"
python3 -B scripts/cloud_line_work.py "$dir" 235 268 "$OUT/work"
cmp "$OUT/work/work.csv" "$p/work.csv"
"${j[@]}" scripts/line_depths.jl "$TABLES" "$OUT/depth268" "$Z" 0 268
python3 -B scripts/check_line_depths.py "$TABLES" "$Z" "$dir" "$OUT/depth268" --explorer \
  | awk -F, 'NR==1 || $1>=235' | cmp - "$p/depth.csv"
"${j[@]}" scripts/cloud_line_iteration.jl "$TABLES" "$Z" "$pin" "$OUT/line268" 266 268
python3 -B scripts/cloud_line_work.py "$dir" 235 268 "$OUT/work" "$OUT/line268" "$Z/config.toml"
for k in 266 268
do
  python3 -B scripts/compare_cloud_states.py "$Z/ck/ck_000000$k.h5" "$OUT/line268/trial-$k.h5" | cmp - "$p/profile-$k.csv"
done
python3 -B test/check_line_work.py
"${j[@]}" scripts/cloud_line_split.jl "$TABLES" "$Z" "$pin" "$OUT/split266" 266
python3 -B scripts/compare_cloud_states.py "$Z/ck/ck_000000266.h5" "$OUT/split266/trial-267.h5" | cmp - "$p/half/profile.csv"
"${j[@]}" scripts/cloud_line_split.jl "$TABLES" "$Z" "$pin" "$OUT/quarters266" 266 4
python3 -B scripts/cloud_line_work.py --split "$OUT/quarters266" "$Z/config.toml" | cmp - "$p/quarter/work.csv"
python3 -B scripts/compare_cloud_states.py "$OUT/split266/trial-267.h5" "$OUT/quarters266/trial-269.h5" | cmp - "$p/quarter/profile.csv"
python3 -B scripts/compare_cloud_states.py "$OUT/split266/trial-266.h5" "$OUT/quarters266/trial-267.h5" | cmp - "$p/quarter/mid.csv"
```
