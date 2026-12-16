# What limits the moving cloud before the hot start?

**Revised verification limits.** The [momentum reconstruction](paired/README.md)
recovers additional precision before evaluating pressure and force work.
It identifies an earlier group 6 discrepancy after 272 in the finer
260 run and one after 275 in the coarse 254 run. The final common
verified clock in this original series is 272. The tables below preserve
the results under the original CSV reconstruction for reproducibility.
Use the [new comparison](paired/results/replay.html) for the corrected runs.

**Keep the full Lyman–Werner (LW) checks.** Through the last common
verified clock the largest residual belonged to LW before 768 of 1,490
Newton corrections in accepted steps. Only one iterate could
have passed the other ordinary residual tests with a change from
10⁻⁸ to 10⁻⁶ in LW. At that iterate the LW residual was 1.00164 × 10⁻⁸.
The remaining work in that solve was one correction. This is a screening
test. It does not certify the inventory, dissociation or heating budget of
the intermediate state or predict how an altered trajectory would evolve.

[Correction counts](results/cost.csv) · [99 accepted substeps](results/steps.csv) ·
[Matched profiles](results/comparison.csv) · [Failed checks](results/failure.csv) ·
[60 further coarse steps](results/continued.csv) ·
[Inputs to the audit](trials.tar.xz) · [Timing samples](timings.csv)

## Where the time goes

The [short comparison](../../README.md) measures the benefit of starting
each gas solve from the previous line pass. This experiment also avoids
recomputing a converged H₂ line solution within a step if the complete
transfer input is unchanged. Match the radii, velocities, temperature,
density, all five collider profiles, continuum emission and extinction,
band edges, CIA identifier and background temperature exactly. Use a
private copy of the previous inputs. The tables and transfer settings are
fixed within a call. Recheck shell feedback, escape and energy closure on
every pass. A fresh physical step or a retry always starts without a cache.
Keep the observer read-only. Its `stats` describe the originating solve
and `reused` flags repeats. Historical iteration tables record passes,
so use the benchmark's call counts for actual sweeps.

One complete step from each original checkpoint, including gas and
radiation, with both variants using the same Newton prediction, the same
initial state and strict convergence. Timing excludes setup and disk
output and includes recording the compared fields in memory. Both paths
were warmed. Reported compilation time was zero.

| Start | Passes | Calls before / after | Time before (s) | Time after (s) |
|---|---:|---:|---:|---:|
| 254 | 3 | 3 / 3 | 10.14 | 10.17 |
| 292 | 3 | 3 / 2 | 14.64, 15.14 | 10.75, 10.62 |

The hot trial saved 28.2% of mean elapsed time in this small sample on
a shared laptop. The cooler control saw no material gain. All Newton
records and every pass's gas, radiation, velocity, mesh, level populations,
mean intensities, operators, emission, continuum absorption, collisional
exchange, luminosities and balance diagnostics agreed exactly under Julia
`isequal`. This tests the experimental moving-shell solver. It does not
establish a production speedup or reduce the required H₂ frequency
resolution.

## Accuracy across the collapse

Start separately from Run 69 steps 254 and 260 with zero H⁻ and H₂⁺, as
in the [hot experiment](../README.md). Integrate 100 Lagrangian shells
with the inner boundary at the origin. Use the next recorded duration or
two half durations and evolve the gas, radiation, chemistry and motion.
No subsequent archived field supplies boundary motion, chemistry, heating
or continuum forcing. The independent checker also uses the original
profiles for comparison. Both trials from 254 cover 443,660.55 s. Both
from 260 cover 189,233.43 s. The common comparison ends at 273, 77,117.20 s before
the hot initialization. These are prescribed clocks, so they do not
measure the production timestep controller.

| Start | Nominal parts | Accepted steps | Corrections | LW largest | Central T (K) | H nuclei in H₂⁺ | Matched velocity (km/s) |
|---|---:|---:|---:|---:|---:|---:|---:|
| 254 | 1 | 21 | 392 | 237 | 48,585 | 0.190 | −0.2300 |
| 254 | 2 | 38 | 522 | 257 | 67,270 | 0.275 | −0.2019 |
| 260 | 1 | 14 | 260 | 145 | 34,216 | 0.101 | −0.4488 |
| 260 | 2 | 26 | 316 | 129 | 41,615 | 0.162 | −0.3875 |

The velocity follows 3.36027 × 10²⁷ g, the first face mass at 292.
Use uniform density within its containing shell and linear interpolation
of velocity in radius. The archived velocity at that mass is −0.3123
km/s. The central cells contain different masses at the two starts.
Only compare their temperatures within a start. Halving the nominal
timestep changes the final central temperature by 18,685 K or 7,399 K.
The largest H₂ fraction changes across the 100 shells at that clock are
0.00897 and 0.00811 respectively. The temporal error remains unresolved.
No temperature or reversal in these trials is a converged stellar result.

Three coarse attempts reached the existing 64-correction limit and
were each replaced by two accepted half steps. They add 192 corrections
outside the accepted totals. At the exits the largest non-LW residuals
were 1.22, 0.72 and 0.88. Positive trial variables can overflow a reaction
or radiation product. The original coarse trials halted in a kinetic
scale check during the Newton line search at 270 and 272. After handling
that case, one additional proposal at 270 had nonfinite transport.
Reject only such proposals and shorten the correction. Initial-state
errors still propagate. Preserve the last accepted state and both failed
and successful histories across a split. A separate process resumed the
260 coarse trial from 272 and reproduced the rejection, half steps and
checkpoint byte for byte.

## Verification boundary

The independent reconstruction checks charge and nuclei, shell mass,
gravity, pressure, viscous heating, mechanical work, energy, both radiation
moments, H₂ line feedback and each saved state. Through 273 the maximum
scaled gas energy error was 7.38 × 10⁻⁹ and the maximum radiation group
error was 9.98 × 10⁻⁹. These residuals certify discrete equations only.

In the next interval, group 6 failed the independent energy check in
both fine runs. The 254 start failed in shell 23 at the second half
step (1.48151 × 10⁻⁸). The 260 start failed in shell 21 at the first
half step (1.16323 × 10⁻⁸). In shell 21, two work contributions
of about ±2.09 × 10¹⁸ erg/s cancel against each other while the incoming
radiative power is about 3.59 × 10¹⁰ erg/s. Rebuild the divergence from
the recorded face fields with 50-digit arithmetic before scaling, and
require both this and the recorded divergence to pass the original
tolerance. This evaluates the rounded face data and cannot recover
precision already lost in computing the pressure work. Keep both failures
as regression cases. Exclude the subsequent fine trajectories.

## Longer coarse trajectories

Both coarse trials continued from their own state through 303. All 60
additional steps passed the same checks. LW was the largest residual
before 319 of their 665 corrections. None was eligible for early
acceptance by the LW screen. The cost table includes both segments.
Column `n` gives the left endpoint. Filter on `n < 273` for the common
study. Peak resident memory was 1.67 GB and 1.63 GB for the 254 and
260 processes respectively, including Julia and compilation.

| Start | T at 292 (K) | H nuclei in H₂⁺ at 292 | Velocity at 292 (m/s) | Velocity at 303 (m/s) |
|---|---:|---:|---:|---:|
| 254 | 67,951 | 0.264 | +133.42 | +159.90 |
| 260 | 53,560 | 0.221 | +118.38 | −0.60 |
| Archived Run 69 | 51,864 | unavailable | +10.82 | +41.40 |

Temperatures and ion fractions refer to the respective central cells.
Velocities use the same fixed gas mass as the earlier comparison. At
292 substantial H₂⁺ is already present in both moving runs initialized
earlier. At 303, 13,728.33 s later, even the direction of motion at the
matched mass differs. The coarse continuations are diagnostic only.

## Reproduce

From the verification checkout use Python 3.12, Julia 1.12.6 and the
[original data roots](../../README.md). The first command checks the
archive and reconstructs the results. The second also exports isolated
solver revisions from the molecular inventory checkout, runs the focused
suite, compares the timed paths, recomputes all cases and checks the
raw records. Supply new output directories. Timing values will vary.

```bash
bash test/verify_ion_approach.sh "$OUT/check"
bash test/verify_ion_approach.sh "$OUT/rebuild" "$IV" "$TABLES"
```

The two fine trials used `63dfd7d1`. The 260 coarse trial used
`89eedbbc` with kinetic backtracking. The 254 coarse trial used
`72a60603` with transport backtracking and exact transfer reuse. The
latter two changes affect rejected trial corrections and the cost of
identical transfer evaluations. No variant changes the accepted
equations. This comparison spans solver revisions. A controlled
refinement study using one revision is still required.
