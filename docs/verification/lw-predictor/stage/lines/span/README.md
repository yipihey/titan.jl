# H₂ line convergence through central molecular turnover

The [follow-up controller experiment](control/README.md) separates
the cost of weak LW prediction from the timestep response to H₂
line iterations. It includes a temporal refinement and a rejected
attempt.

**Keep the second direction optional.** The two predictors reached
the same physical clocks from step 200 through 213. The speedup was
smaller in the second leg. It came with a larger summed absolute
energy imbalance across the two legs. The estimates are for two
diagnostic branches of Run 66 at a single spatial resolution.

| From step 199 through 213 | One direction | Two directions |
|---|---:|---:|
| Physical years advanced (365.25 d) | 28.59 | 28.59 |
| Newton iterations | 829 | 728 |
| GMRES iterations | 3,328 | 2,974 |
| Joint gas solves | 234 | 198 |
| Line transfers | 250 | 214 |
| Time in 12 warmed steps (s) | 1,170.57 | 1,026.73 |
| Allocation in those steps (GB) | 58.34 | 50.90 |
| Sum of absolute energy imbalances / escaped H₂ energy | 4.34 × 10⁻⁸ | 7.73 × 10⁻⁸ |
| After subtracting the escaped minus held energy gap | 3.00 × 10⁻¹⁰ | 2.85 × 10⁻¹⁰ |

The [summary](summary.csv) separates the **11 new matched steps**
203–213 from the full 14. Warm time decreased by 9.3% on the new
leg and 12.3% overall. The normalized absolute imbalances on the
new leg alone were 4.13 × 10⁻⁸ and 4.20 × 10⁻⁸. Across all 14 shared
clocks the largest temperature difference was 0.000429 K and the
largest difference in the fraction of H nuclei in H₂ was 2.57 × 10⁻⁸.
Subtracting the gap isolates the remaining budget discrepancy for
diagnosis only. No energy correction was applied to either trajectory.

## Does the solver change the H₂ turnover?

Both central fractions decrease over the interval from 205 to 206.
The changes are −5.3092 × 10⁻⁵ and −5.3087 × 10⁻⁵. This is a change
in stored abundance, which includes transport. The [chemical
audit](../../../../z19-ion-secant/characteristics/coupled/restart/through210/refinement/README.md)
independently brackets the local chemical source reversal inside that
interval on the reference trajectory.

At 206 the two-direction trajectory differs from the original
reference by at most 0.000275 K and 2.20 × 10⁻⁸ in H₂ fraction.
For comparison, dividing the single reference interval in half
changed these fields by up to 0.377 K and 1.50 × 10⁻⁵. The
[comparison](turnover.csv) includes the original one-direction
trial and the changes on quartering the reference step. Those
single-interval sensitivities give context for this comparison. They do not
bound multi-step errors.

## Why the clocks separate

The [controller audit](controller.csv) reconstructs the work cap
from the larger of the two stage Newton counts. At 213 the normalized
error estimates are 0.62019520 and 0.62019533. Both error controllers
would propose a longer step than the work cap permits. With 22 and
19 iterations respectively, the maximum factors are 0.75 and
16/19. Thus the next durations are 20,549,549.53 s and 23,073,178.42 s.
At this point a difference of one line refresh changes physical
time sampling. Both trials finish step 216. Comparisons of shell
values and quoted speedups stop at the common clock of 213.
The two-direction branch is 28.33 physical days ahead at 216.
There were no rejected steps on either branch.

The work cap determined all 28 proposed next timesteps. Across the
373 gas solves at fixed line coefficients, the most expensive
individual solve needed only six Newton iterations. At step 213 the
one-direction method used six gas solves in each stage and the
two-direction method used five.
The cap counts the total Newton iterations over successive gas solves
in a stage. In contrast, the nonlinear limit for one gas solve applies
to that solve alone. This explains how a successful stage can register
more iterations than that limit. Separate line refresh count from the
difficulty of each gas solve when assessing the controller. A larger
step still needs a fresh accuracy and retry comparison.

## Weak radiation

Across the two continuations, 81 and 70 intermediate LW predictions
respectively ended early. The largest full-step unshielded exposure
was 4.36 × 10⁻⁸. The accumulated chemical correction estimates remained
below 2.15 × 10⁻¹⁰ and all shell absorption budgets below 4.65 × 10⁻⁸.
These estimates include the saved allowances from steps 200–202.
Both methods use this shortcut. The timing difference measures the
effect of the H₂ line predictor in that setting. No stellar source
turned on in this test.

## What was integrated

The original [Run 66 experiment](../../../../z19-ion-secant/characteristics/coupled/restart/README.md)
supplies checkpoint 199. The first [three paired steps](../README.md)
were advanced in separate processes. Each continuation reads its
**own** step 202 state including all radiation and predictor history.
The controller chooses each subsequent timestep. Both use the weak
LW limits, ordinary joint verification, line tolerance 10⁻⁶, 100
fixed spherical shells and two TR-BDF2 stages. Each Julia process and
its numerical libraries ran with a single thread. The two processes
shared the machine with other work. These experiments do not
continue the original reference calculation.

The [central records](centre.csv) check both parts of the clock.
[Profile differences](profiles.csv) cover all saved shell and face
fields, populations and radiation bands at matching clocks. They
use absolute differences and the maximum magnitude of the reference
profile. Signs of near-zero velocities or fluxes require separate
inspection. The [step records](work.csv) include all solves and
formation of the residual. Wall and allocation figures for warmed
steps exclude the first step of each process, 200 and 203. Allocation
is cumulative traffic and RSS includes Julia compilation.

## Verification

* Rebuild both cumulative LW allowances from the interval logs
  preceding the restart. [Check each proposed shortcut](allowances.csv)
  against the current estimates and the original exposure, chemical,
  material, momentum and absorption limits. Verify the saved counters
  after each step. The predictor remains restricted to the current
  boundary and temperature regime.
* The [stage comparisons](stages.csv) check the thermal and total line
  power errors, reconstruct the two-direction fit from independent
  defect vectors and require a final solve at a freshly transferred
  field. The work table derives escaped and held energy from the
  actual quadrature coefficients. The difference between them is
  the signed error of the line coupling in the energy ledger.
* Check the [infrared budgets](infrared.csv) in every shell from
  the recorded sources and boundary powers. Independently replay
  both [one-direction](rays1.csv) and [two-direction](rays2.csv)
  angular histories using [Titan's characteristic solver](../rays/README.md).
  This replay verifies transport from the saved sources. It does
  not establish convergence of scattering, the angular grid or
  the opacity model.

## Reproduction

Use the [environment and schedule](../../../reproduce.md).
The pinned LW solver at `436ed0f4` runs the instrumented versions
of both predictors. For typed transport replay select DIRECTIONS at
`10d16bfc`. The [continuation archive](pair.tar.gz) contains
both sets of native checkpoints, all accepted stages, radiation
predictions, verification logs, signed defects and work counts.
Its SHA-256 is `13a52a12e9d67f0e06eaf1b15093afd41c591d26207310c7ad4329c7d7e28584`. Use the verification checkout.

```bash
bash test/verify_lw_span.sh "$OUT/recorded"
bash test/verify_lw_span.sh "$OUT/angular" "$DIRECTIONS"
bash test/verify_lw_span.sh "$OUT/fresh" "$DIRECTIONS" "$LW" "${inputs[@]}"
```

The first command checks both archived legs with Python and HDF5
tools. The second additionally reconstructs all angular histories
in Julia. The third repeats the two nonlinear continuations from the
archived starts in sequence. Timings, memory measurements and HDF5
container hashes can differ between fresh processes. The
[comparison](../../../../../../test/check_lw_line_span.py) and
[angular check](../../../../../../test/check_typed_rays.jl) use
decoded records.
