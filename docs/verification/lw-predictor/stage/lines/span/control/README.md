# How much accuracy does weak Lyman–Werner radiation need?

**Shorten the intermediate prediction only when the radiation can
have very little effect on the gas. Keep the existing timestep
and final verification tests.** The weak-field prediction saved
work in this cloud. Increasing the step after repeated H₂ line
updates was less accurate in the short refinement test. These
experiments leave the production solver unchanged.

## Effect of stopping a prediction early

The strict native LW calculation and the guarded one-direction
calculation started from the same Run 66 checkpoint at 199.
All eleven accepted durations and both words of the physical
clock agreed through 210, covering 819,952,396 s or 25.98 years.
The [prediction records](prediction.csv) include all attempts.
There were no rejected steps. The guarded calculation restarted
after step 202, adding one cold H₂ transfer. Both trajectories
used 198 joint solves and 701 Newton iterations.

| Work over nine warmed steps | Strict | Guarded |
|---|---:|---:|
| LW block solves including verification | 540 | 474 |
| GMRES iterations | 2,365 | 2,250 |
| Infrared evaluations | 11,451 | 10,676 |
| H₂ transfers | 165 | 165 |
| Cumulative allocation (GB) | 48.41 | 47.29 |
| Time in step timers (s) | 1,039.03 | 950.82 |

Excluding 200 and 203 from both timings removes all compilation
reported by the step timers. The observed 8.5% reduction is a
single comparison of archived runs on a shared machine. They
include diagnostics and different restart histories. Across all
eleven intervals the LW block count fell from 683 to 602, removing
exactly one solve per shortened prediction. Summed time including
both cold starts of the guarded run was 1,985 s versus 1,720 s
for the single strict process. Recompilation can erase the gains
of faster stepping.

Over all shells and eleven shared clocks the [largest absolute
differences](profiles.csv) in temperature and H₂ fraction were
2.01 × 10⁻¹⁰ K or less and 5.67 × 10⁻¹⁵ or less, respectively.
H₂ fraction counts hydrogen nuclei in H₂. The sums of the absolute
step energy imbalances divided by the escaping H₂ line energy
were 4.789 × 10⁻⁸ and 4.781 × 10⁻⁸. The agreement measures the
effect of this numerical shortcut within the model.

## What the switch tests

For the first post-material prediction only, keep the existing
radiation equation residual, flux, consistency and positivity
requirements. Allow the relative correction test to stop early
only after checking all of the following.

* Multiply the unshielded photodissociation rate by the entire
  proposed step duration using the larger incident field from
  either iterate in any shell. Require this dimensionless exposure
  and the accumulated estimate of the omitted chemical corrections
  to stay below the existing H₂ coupling tolerance of 10⁻⁶.
* Require the cumulative omitted band absorption estimate in each
  shell to stay within 10⁻⁶ of the hydrogen thermal scale. Keep
  the separate gas energy, velocity, momentum and radiation exchange
  checks. Save both accumulated estimates across restarts.
* Restrict the test to the validated cloud boundary conditions
  and shielding temperature range. Resolve the joint gas and
  radiation state at the original tolerance and check it again.
  Resume full prediction whenever a condition fails.

In steps 200–210 the largest candidate exposure was 4.36 × 10⁻⁸.
The accumulated chemical and thermal correction estimates reached
2.06 × 10⁻¹⁰ and 4.50 × 10⁻⁸ respectively. All [81 decisions](guard.csv) would
survive a tenfold tightening of the two extra allowances, keeping
the original residual checks. This is a retrospective sensitivity
test. No new tolerance was adopted.

The [exposure table](exposure.csv) measures a different quantity.
It reconstructs the accepted unshielded dissociation exposure
in each fixed shell from both TR-BDF2 stages. With rate coefficient
`C`, energy densities `E₀`, `Eγ`, `E₁` and the BDF weight `c₂`,
the step contribution is
`Δt C [(1 − c₂) (E₀ + Eγ)/2 + c₂ E₁]`.
The running maximum is taken over shell sums starting at the
beginning of each comparison. It includes the radiation that
was actually evolved. Only estimated omitted corrections are
charged to the cumulative predictor budgets.

Both cloud calculations reached a maximum integrated unshielded
exposure of 3.56 × 10⁻⁷ over the eleven intervals, in shell 3.
At step 210 the largest shielded rate was 1.21 × 10⁻²² s⁻¹ in
shell 97. The synthetic [bright pulse](../../../../../z19-ion-secant/characteristics/coupled/restart/through210/pulse/README.md)
gave an unshielded exposure of 0.08785 in shell 99 in a single
step. All four candidate shortcuts in that experiment were
[vetoed](../../../README.md). A small correction alone would
have missed the strong field.

The quadrature estimate pertains to the sampled radiation field
in a fixed shell. It does not bound transient illumination between
samples or follow a moving gas parcel. The shielded rate uses the
inclusive outward H₂ column at the endpoint. Before applying the
shortcut to a changing stellar source, bound illumination over
the interval or resolve its variation. The
[flash experiment](../../../../onset/README.md) illustrates why.

## Does counting the nested iterations separately help?

The [controller trial](../../../../../../../scripts/lw_work_control.jl)
changes only the next-step work ceiling. The original policy counts
the larger of the two stage totals of Newton iterations. Each total
can include many gas solves with successive H₂ line fields. The
alternative uses the larger of the maximum iterations for one gas
solve and the maximum gas solves in one stage. This tests proximity
to either loop's configured limit of 25. The local error estimator,
physical limits, line convergence criteria and radiation tolerances
remain in place. All controller trials used guarded LW prediction.

Three independent restarts from 212 reproduced the full recorded
state of 213, both stages and the angular history.
The [step trace](controller.csv) distinguishes requested growth
from shortening to hit the comparison clock. At 213 the original
count of 22 cut the next step by 25%. A maximum of five Newton
iterations in a gas solve and six gas solves in a stage allowed
the alternative to take the error controller's factor of 1.00534.

| From the clock of 213 to that of 216 | Original | Separate counts | Half steps |
|---|---:|---:|---:|
| Steps after 213 | 3 | 3 | 6 |
| Newton iterations | 107 | 115 | 168 |
| GMRES iterations | 520 | 567 | 750 |
| Time after 213 (s) | 189.24 | 199.21 | 306.46 |
| Maximum absolute ΔT vs half steps (K) | 0.553 | 0.864 | — |
| Maximum absolute ΔH₂ fraction vs half steps | 0.0001155 | 0.0001866 | — |
| Maximum Δρ divided by peak refined density | 0.342% | 0.507% | — |

The original controller reproduced steps 214–216 exactly. The
alternative had to shorten its last step from 21.76 to 7.54 million
seconds to reach the same clock. This matters for short timing
comparisons. The half-step branch subdivided every original
interval after 213 equally. The differences from that branch
assess sensitivity to temporal resolution at a common final
time. They give neither an error bound nor a convergence order.

## What happens over a longer interval?

An independent restart from 202 repeated the experiment with
separate counts through the clock of the original step 213.
Both calculations advanced 555,768,064 s. The modified controller
reached that clock at its own step 211. Its last step was shortened
from 30.17 to 18.98 million seconds to land on target.

| From the clock of 202 to that of 213 | Original (d1) | Separate counts (early) |
|---|---:|---:|
| Accepted steps | 11 | 9 |
| Rejected attempts | 0 | 1 |
| Newton iterations including retries | 602 | 575 |
| GMRES iterations including retries | 2,531 | 2,409 |
| H₂ transfers | 179 | 170 |
| Maximum accepted normalized time error | 0.636 | 1.179 |
| Time after the common first step (s) | 900.65 | 878.57 |
| Cumulative allocation after first step (GB) | 44.79 | 42.25 |
| Sum of absolute energy imbalances / escaping H₂ energy | 4.13 × 10⁻⁸ | 3.48 × 10⁻⁸ |

The [attempt log](attempts.csv) shows why a lower step count
overstates the gain. The first attempt at 209 failed the 1.2
local error test with 1.21076. The retry at 70% of that duration
passed with 0.52074. The discarded work includes 51 Newton and
236 GMRES iterations. The accepted attempt cost 44 and 190.
The [work table](work.csv) includes both. Its `retries` column
counts additional LW verification passes, while the
[controller table](controller.csv) counts rejected timesteps.
The predictor conservatively charged five shortened predictions
from the rejected attempt and seven from the retry to the saved
correction budgets. Only accepted stages contribute to elapsed
time, exposure and physical energy balance.

At the final shared clock the maximum differences were 0.796 K
in temperature, 0.000118 in H₂ fraction and 0.605% of peak
density. The earlier calculation used a different process on the
same shared machine. A 2.5% timing difference with one rejection
and increased discrepancies in the shorter refinement test gives
little reason to adopt this change. Future comparisons should
include total work per physical time and retry cost.

## Reproduction and scope

Use the [verification environment](../../../../reproduce.md),
the pinned LW solver at `436ed0f4` and the typed characteristic
solver at `10d16bfc` for DIRECTIONS. Run from the verification
checkout. Each command creates a fresh directory. The first
command rechecks the saved experiments, the second adds independent
angular replay, and the third repeats the four controller
integrations in separate one-thread processes. It uses the same
archived strict and guarded LW comparison for steps 200–210.

```bash
bash test/verify_lw_work_control.sh "$OUT/control"
bash test/verify_lw_work_control.sh "$OUT/rays" "$DIRECTIONS"
bash test/verify_lw_work_control.sh "$OUT/fresh" "$DIRECTIONS" "$LW" "${inputs[@]}"
```

The [trial archive](trials.tar.xz) contains the recorded stages,
checkpoints, predicted fields, convergence checks, work and
attempt logs. Its SHA-256 is
`6bd23c4e7d42d651fee0c2e41d719d85f3e420b1d9207a9459cf6ada604e9d2b`. The [parent archive](../README.md)
supplies the restart inputs and reference clocks. The original
processes ran simultaneously on four single threads. Julia 1.12.6
issued a warning about the new binding for `work_window`. The
repeat command declares this name before loading the same driver.

The [checker](../../../../../../../test/check_lw_work_control.py)
compares checkpoint configuration, both clock words, controller
history, cumulative LW budgets, material and radiation fields,
[stage closure](stages.csv), [energy and momentum tests](allowances.csv)
and [infrared balance](infrared.csv). The [work totals](summary.csv)
include the first step of each process. Warm times and allocations
exclude it. RSS includes compilation. The angular checks replay
each accepted stage from the parent and verify the compact history
and pressure, using the saved opacities and sources.

These are diagnostic continuations of a 100-shell cloud. They
do not establish spatial convergence, stellar feedback accuracy
or a continuous solution to stellar death.
