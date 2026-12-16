# What changed the molecular fraction at the same mass and time?

The [145-shell comparison](fine/README.md) extends the study to
the same endpoint, checks density crossings in both directions
and replays rejected Newton updates.

The [force and reaction comparison](arrival/README.md) attributes
the difference to mass shares and the two child abundances. It also
compares the pressure gradients and velocities at one shared duration.

At 280,078.95 s after Run 69 checkpoint 260, the two 115-shell trials
differ by **0.05363 in H₂ fraction in original shell 22**. Neither
of its two children in either trial has accumulated even 6.43 × 10⁻⁹
in direct LW destruction. Direct absorption by H₂ is far too small
to account for this discrepancy in the computed abundance ledger.
The indirect effects of radiation through the gas energy and reaction
rates remain coupled. These numbers give no bound on the effect of
removing a group or on future stellar illumination.

[Step and Newton counts](budget/summary.csv) ·
[Original mass shells](budget/parents.csv) ·
[Differences](budget/differences.csv)

## Measured changes on the accepted steps

| Grid | Steps | Pressure led | Work led | Newton corrections | LW largest | LW alone |
|---|---:|---:|---:|---:|---:|---:|
| 100 | 256 | 162 | 94 | 1,804 | 407 | 0 |
| 115 flat | 315 | 196 | 119 | 2,118 | 435 | 0 |
| 115 T | 322 | 184 | 138 | 2,160 | 437 | 0 |

Pressure and work classify the largest measured change after the
implicit solve. The controller also predicts a step from mechanical
rates and clips to the requested endpoint. The flat case rejected
one initial attempt for pressure. Across the two 115-shell runs,
another equation still failed whenever LW led. Changing only its
acceptance threshold would have saved zero of the 4,278 corrections
on these paths. The 100-shell reference already appears in the
[adaptive time comparison](../../../README.md) and should be counted
only once.

## Shell 22

The outer face encloses 7.15704 × 10³⁰ g. Both 115-shell experiments
divide this mass interval between shells 33 and 34. They differ in
the [initial reconstruction](../../README.md) of material within
the parent shells. All three trials have the same compensated
endpoint time. No temporal interpolation is needed.

| Grid | H nuclei in H₂ per H nucleus | Mean T (K) | Mean pressure (dyn/cm²) | Peak direct LW loss |
|---|---:|---:|---:|---:|
| 100 | 0.14184 | 6,538 | 5.347 × 10⁷ | 2.17 × 10⁻¹⁴ |
| 115 flat | 0.17461 | 12,804 | 1.178 × 10⁸ | 6.43 × 10⁻⁹ |
| 115 T | 0.12098 | 13,319 | 1.477 × 10⁸ | 4.11 × 10⁻⁹ |

Average pressure by volume and temperature and H₂ fraction by mass.
Density is total mass divided by total volume. Velocity is positive
outward at the original outer face. Differences are left minus right,
divided by the right value for pressure only. Use cgs throughout.
The final column rounds up the largest cumulative direct loss in
a child. It also bounds the mass average of these nonnegative losses.
Each loss sums the forward endpoint rate over accepted steps, including
hot gas outside the 10–10,000 K shielding range. This is an audit of
the implemented reaction. The comparison does not validate the rate
at higher temperatures. The pressure and composition differences
require further spatial and temporal refinement.

## Reproduce

From the verification checkout run
`bash test/verify_ion_mesh_budget.sh "$OUT/check"` with a new output
directory. This verifies checksums and appends flat steps 156–315
and T steps 155–322 to the [200,000 s archive](../README.md).
It checks the reconstruction and accepted steps from the initial
snapshot, including the rejected attempt, and regenerates all three
tables. See the [mesh setup](../../README.md) for Julia and data
requirements for numerical replay. This comparison includes only
the completed 100- and 115-shell histories.

The two processes peaked at 1.90 GB and 1.96 GB resident and used
2,409 and 2,473 user CPU seconds, respectively. Log spans were
2,857 and 2,518 seconds, including pauses in the flat run to keep
within the four-core limit. These timings include compilation and
output. The operating system elapsed counters were shorter than
single-thread CPU totals and are unreliable here.
