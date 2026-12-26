# How often does gas evolution require another H₂ transfer?

The [209-shell Run 108 replay](cloud209/README.md) checks accelerated
iteration, allocations and restart through step 642 and part of 643.

Both original runs use secant iteration with LTE population starts.
In [accepted histories](windows.csv), steps 271–310 used 359 transfers
on each grid, 319 gas solves and 99 secant predictions. GMRES counts
were 2,619 and 2,621. No steps were rejected. Initial local thermal
defects reached about 0.0051, against a 1e−6 closure requirement.
In the 101-shell run the next 105 steps needed 1,425 transfers without
a retry. This identifies a regime of slow gas and line convergence
that occurs on both grids before the [hot core](../../collapse-clock/front/README.md).

Transfers and GMRES include attempts. The Newton column counts the
accepted attempt. Stage gas solves and predictions describe accepted
stages. Secant requests one starting field per stage plus a refresh
after each gas solve that passes the held-field check. Count cache
hits as requests. On steps without rejections the difference between
gas solves plus two and total requests counts repeated gas solves
before refresh. There were two such repeats at step 412 and 70 on
retry-free steps within 560–820. This accounting assumes the original
secant method. A midpoint prediction can replace a starting request.

## Why solve the gas twice?

In the original secant scheme the first field is unpredicted. If the
first refresh passes both tests the stage finishes. For this inference
exclude steps with rejected attempts or repeated gas solves before a
refresh. In the remaining stages a second solve with first thermal
error at or below tolerance implies a failed relative test.
`thermal_failed` includes stages that might also fail the relative test.
`relative_only` counts the disjoint remainder requiring another solve.
The global test sums absolute shell power errors and divides by the
sum of absolute fresh powers. The local test takes the largest shell
error times the stage duration divided by shell mass times sound speed
squared. Both limits were 1e−6.

| Run 106 steps | Classified stages | Thermal failed | Only relative failed |
|---|---:|---:|---:|
| 271–310 | 80 | 80 | 0 |
| 560–820 | 378 | 48 | 330 |
| 821–939 | 234 | 0 | 234 |
| 940–1037 | 184 | 31 | 153 |

Steps 940–1037 advanced 634,537 s with 521 transfers, five rejected
attempts and 5,673 GMRES iterations. The classification excludes five
steps with rejections and one with a held-field retry. The thermal
test becomes easier at short timesteps for the same power error.
This alone cannot establish the accuracy of the escaping spectrum
or justify removing the relative test. It motivates predicting the
material response more accurately before the first refresh.

## Matched single steps

Each row uses fresh workspaces. The cold and warm controls each
reproduced the entire archived state by Julia `isequal`. The initial
transfer is normally cached during a continuous run. Exclude the
compilation-heavy cold call from timing comparisons. The order was
cold, local population start, midpoint prediction, both, warm control.
These are single timings, sensitive to machine load.

| Trial | 137 shells, step 310 | 101 shells, step 820 |
|---|---:|---:|
| Warm control | 62.22 s | 25.72 s |
| Local population start | 56.79 s | 24.29 s |
| Midpoint prediction | 53.04 s | 24.24 s |
| Both | 46.94 s | 21.49 s |

At [310](310/work.csv) the midpoint estimate reduced the endpoint
[first thermal defect](310/stages.csv) from 0.00384 to 0.000223.
The endpoint needed five gas solves instead of six. The initial endpoint
sweep was also avoided. Transfers fell from 14 to 12, Newton iterations
from 32 to 26 and GMRES iterations from 124 to 97. Starting intermediate
population iterations from updated colliders reduced time within
transfers. The combined [temperature difference](310/states.csv)
peaked at 1.22e−5 K. Maximum absolute xH₂ change was 7.44e−11.
Signed energy imbalance changed from −1.36e36 to −4.83e34 erg
against 1.74e44 erg of H₂ escape.

At [820](820/work.csv) the combined controls saved one of six transfers.
Both [stages](820/stages.csv) still needed two gas solves apiece.
The maximum [temperature difference](820/states.csv) was 3.82e−11 K.
Signed energy imbalance changed from −2.786e33 to −2.790e33 erg
against 9.56e38 erg of H₂ escape. These local comparisons do not
validate the physical model or establish accumulated trajectory error.

## Adaptive continuation and checkpoint replay

From step 309 on the original 101-shell grid, evolve to a scheduled
output halfway through archived step 313. This avoids imposing a
nearly zero last step if a trial changes the free proposals slightly.
The control reproduced checkpoints 310–312 exactly. The two paths
advanced the same 1.310500347e9 seconds with independent intermediate
[clocks and work](interval/steps.csv).

| Four accepted steps | Secant | Midpoint plus local start |
|---|---:|---:|
| Transfers | 52 | 43 |
| Newton iterations | 116 | 98 |
| GMRES iterations | 470 | 386 |
| Maximum line closure defect | 8.014e−8 | 8.021e−8 |
| H₂ escape (erg) | 6.06062316e44 | 6.06062320e44 |
| Signed energy imbalance (erg) | −3.119e36 | +2.695e36 |
| Wall time for last three steps only (s) | 90.33 | 66.48 |

The warm portion took 26.4% less time. Each path excluded its first
call to avoid compilation bias. A fresh workspace and reloaded
accelerated checkpoint at step 311 reproduced both later states
exactly, including the short last interval. This was a same-process
restart. It required one additional transfer to recreate the cache.
The [endpoint comparison](interval/profiles.csv) covers every shell
and its outer velocity. Maximum differences were 2.34e−9 relative in
density, 8.27e−6 K, 5.23e−4 cm/s, 6.17e−10 in xH₂ and 2.30e−9 in
level population fraction. These are measured differences rounded up.

Use both options for further controlled trials. The current results
are short replays on fixed grids. They do not bound long-term drift
through protostar formation. Neither original trajectory changed.

## How much of the difference comes from the timestep sequence?

Repeat at [the 10¹² cm⁻³ crossing](../../graded-start/README.md).
Start from Run 106 checkpoint 350 and end halfway through the
original step 354. All paths cover 222,211,530.45 physical seconds.
Compare both predictors on the [adaptive schedule](transition/steps.csv)
and on the [original schedule](transition/fixed/steps.csv). For the
latter, cap proposals at the archived durations and require exact
agreement of both clock components. No tolerance changes are made.

| Four accepted steps | Control | Both, adaptive | Both, original schedule |
|---|---:|---:|---:|
| Transfers | 61 | 45 | 47 |
| Newton iterations | 124 | 98 | 99 |
| GMRES iterations | 724 | 564 | 565 |
| Maximum line closure defect | 1.795e−7 | 8.389e−7 | 3.418e−7 |
| H₂ escape (erg) | 2.96216917e44 | 2.96217221e44 | 2.96216923e44 |
| Signed energy imbalance (erg) | −2.787e37 | −9.267e36 | −1.428e37 |
| Last three wall times summed (s) | 114.08 | 78.29 | 82.72 |

The first step duration was identical, so the remaining physical
interval is also identical. The warm portion took 31.4% less wall
time with adaptive proposals and 27.5% less on the original schedule.
These are single timings. Both predictor trials reduced the actual
number of transfers and Krylov iterations. The adaptive restart from
352 reproduced steps 353 and 354 exactly with fresh workspaces.

Maximum absolute [adaptive endpoint](transition/profiles.csv)
differences from the control are 0.004711 K and 1.229e−6 in xH₂.
On the [original schedule](transition/fixed/profiles.csv) they are
0.000193 K and 2.055e−9 or less. The maximum relative density
difference falls from 1.123e−5 to 3.369e−8. This isolates the effect
of changing the step sequence for this particular interval. It does
not establish which numerical path is closer to the physical solution.

## Extending through step 360

From the same checkpoint 350, stop halfway through archived step 360.
The [two trajectories](extended/steps.csv) each advanced 526,394,323.57 s
in ten steps with the same first duration. The control reproduced the
first nine archived states exactly. Reloading the accelerated checkpoint
358 reproduced the final two states exactly in fresh workspaces.

| Ten steps | Control | Both predictors |
|---|---:|---:|
| Transfers | 151 | 114 |
| Newton iterations | 324 | 256 |
| GMRES iterations | 1964 | 1517 |
| Peak closure defect | 2.0471e−7 | 4.1621e−7 |
| H₂ escape (erg) | 7.25439195e44 | 7.25439597e44 |
| Signed energy imbalance (erg) | −7.101e37 | −2.719e37 |
| Last nine steps (wall seconds) | 358.75 | 247.15 |

The warm time decreased 31.1%. The [endpoint profiles](extended/profiles.csv)
differed by at most 1.246e−5 in relative density, 0.001023 K in
temperature, 0.361 cm/s in face velocity, 1.087e−6 in xH₂ and
1.771e−7 in level fraction. The integrated escaping energy difference
was 5.54e−7 relative. The closure test applies to individual stages,
not accumulated abundance error. This trial overlaps the four-step
comparison and does not provide an independent sample of a new regime.

## During the central molecular recovery

From step 463 through a scheduled output inside step 469 the
[six-step replay](dense/steps.csv) advanced 3,260,476.41642 s across
the 10¹⁶ cm⁻³ crossing. The control exactly reproduced steps 464–468
and the accelerated restart reproduced both subsequent saved states.
Transfers fell from 31 to 25, Newton iterations from 70 to 64 and
GMRES iterations from 541 to 499. Excluding each first step, elapsed
time fell from 83.87 to 62.37 s (25.6%, one timing pair). Both peak
closure defects were below 2.257e−7. Total H₂ escape differed by
6.51e−10 relative. Maximum [endpoint differences](dense/profiles.csv)
were 1.073e−7 relative in density, 1.46e−4 K, 5.46e−4 cm/s and
5.56e−8 in xH₂. Both paths share the same
[deuterium kinetics](../../graded-start/cycle.md), so this comparison
measures numerical sensitivity only.

## During H₂ destruction in shell 20

From step 1029 both paths advanced 42,603.08059 s to the same
scheduled output within step 1033. The control reproduced archived
states 1030–1032 exactly. Reopening the accelerated checkpoint
reproduced its final two states exactly in a fresh workspace.

| Four [steps](shock/steps.csv) | Secant | Midpoint plus local start |
|---|---:|---:|
| Transfers | 21 | 17 |
| Newton iterations | 53 | 49 |
| GMRES iterations | 245 | 222 |
| Maximum line closure defect | 1.011e−9 | 7.447e−10 |
| Signed energy imbalance (erg) | +6.91e34 | +5.67e34 |
| Wall time for last three steps (s) | 83.02 | 62.96 |

Both integrated H₂ escape energies round to 8.79071254e40 erg.
The [profiles](shock/profiles.csv) differ by at most 8.59e−13
relative in density, 5.08e−8 K, 1.68e−6 cm/s, 9.45e−12 in xH₂
and 1.10e−12 in level population fraction. The largest temperature,
velocity and abundance deviations are in shell 20. The measured
24.2% reduction in warm elapsed time is from one pair of runs.
Excluding the first step on each path removes cold compilation but
leaves slightly different intermediate times. The full intervals match.

Separate [full-step controls](shock/refresh/stages.csv) recovered
first-refresh errors with the diagnostic changes alone. Both
[endpoints](shock/refresh/states.csv) reproduced the archived state
exactly. At step 1030 the thermal checks passed at 9.46e−7 and
6.26e−7, while relative errors were 3.96e−5 and 5.46e−5. At the
original full step 1033 the first midpoint also failed thermally
(1.22e−6). The largest thermal mismatch was in shell 20 throughout.
The relative tests measure disagreement in the distribution of
shell losses. They do not imply an equally large discrepancy in
total escape. No tolerances changed.

## Is it worth building a more accurate preconditioner?

The [band replay](band/work.csv) changes only the approximation used
to solve the Newton system. The archived control keeps first derivatives
of pressure and energy in the convection response and freezes the
derivatives of the local response Jacobian in the band. The second-order
variant includes those derivatives. Fresh disables band reuse. Neither
option changes the physical residual, Krylov product or tolerances.

| Band | Step 493 GMRES | Warm s | Step 1030 GMRES | Warm s |
|---|---:|---:|---:|---:|
| Control | 149 | 22.74 | 69 | 36.58 |
| Fresh | 139 | 22.58 | 58 | 39.45 |
| Second order | 138 | — | 62 | 41.29 |
| Second order, fresh | 129 | 30.41 | 51 | 47.31 |

All options took the same physical steps, with 11 and 15 Newton
iterations respectively, including both [gas stages](band/stages.csv).
Cold and final controls reproduced each archived endpoint exactly.
Maximum [changes](band/states.csv) were below 7e−11 K and 4.2e−15
in xH₂. The first second-order solve at step 493 took 247 s including
216 s of compilation. It has no warm timing here. Step 1030 allocated
440 MB for the control and 717 MB for a fresh second-order band,
counting cumulative allocations. Keep the default settings. In these
single timing pairs, fewer iterations gave no consistent wall saving.
The benchmark uses the archived solver, before the audit changes to
nonfinite convection derivatives.

## Reproduce

Use the audit checkout for scripts, the original archived projects
SRCF (471c4992) and SRCJ (c345dfc6), F and J for Runs 106 and 107,
LIT for the verified tables and an empty OUT. The source revisions
differ in grid initialization. These tests isolate the predictors
without the later population sweep optimization.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 -B scripts/graded_line_work.py "$F" "$J" > "$OUT/windows.csv"
julia --project="$SRCF" --startup-file=no --compiled-modules=existing scripts/graded_line_options.jl "$LIT" "$F" "$OUT/band" --compare-band 493 1030
julia --project="$SRCJ" --startup-file=no --compiled-modules=existing scripts/graded_line_options.jl "$LIT" "$J" "$OUT/310" 310
julia --project="$SRCF" --startup-file=no --compiled-modules=existing scripts/graded_line_options.jl "$LIT" "$F" "$OUT/820" 820
julia --project="$SRCF" --startup-file=no --compiled-modules=existing scripts/graded_line_interval.jl "$LIT" "$F" "$OUT/interval"
julia --project="$SRCF" --startup-file=no --compiled-modules=existing scripts/graded_line_interval.jl "$LIT" "$F" "$OUT/transition" 350
julia --project="$SRCF" --startup-file=no --compiled-modules=existing scripts/graded_line_interval.jl "$LIT" "$F" "$OUT/transition/fixed" 350 fixed
julia --project="$SRCF" --startup-file=no --compiled-modules=existing scripts/graded_line_interval.jl "$LIT" "$F" "$OUT/extended" 350 adaptive 10
julia --project="$SRCF" --startup-file=no --compiled-modules=existing scripts/graded_line_interval.jl "$LIT" "$F" "$OUT/dense" 463 adaptive 6
julia --project="$SRCF" --startup-file=no --compiled-modules=existing scripts/graded_line_interval.jl "$LIT" "$F" "$OUT/shock" 1029 adaptive 4
mkdir "$OUT/direct"
cp -R "$SRCF/src" "$SRCF/Project.toml" "$SRCF/Manifest.toml" "$OUT/direct/"
ln -s "$SRCF/data" "$OUT/direct/data"
cp src/solver/H2Coupling.jl "$OUT/direct/src/solver/"
JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1 julia --startup-file=no --project="$OUT/direct" scripts/graded_line_options.jl "$LIT" "$F" "$OUT/shock/refresh" --control-only 1030 1033
python3 -B test/test_graded_lines.py
```
