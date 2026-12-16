# When does LW accuracy cost a Newton iteration?

The [follow-up calculation with H₂ lines](lines/README.md) adds a
local radiation correction. With that change, strict and guarded LW
checks took the same number of Newton iterations in all nine pairs.
The results below retain the original continuum-only comparison.

**Start with the search direction.** In the three full intervals from Run 69,
a change of variables and line search cut 86 iterations to 29 at the same
acceptance tolerance. A guarded Lyman–Werner (LW) allowance saved another
six. Over the nine comparisons with 1, 2 and 4 substeps the allowance
saved 14 out of 155 iterations. Its largest effect on the fraction of
hydrogen nuclei in H₂ was 5.61 × 10⁻¹³. This is an experiment on fixed
shells. The production timestep and convergence policy are unchanged.

[Matched results](results/differences.csv) · [Energy checks](results/steps.csv) ·
[Every use of the allowance](results/relaxed.csv) · [Raw records](trials.tar.xz)

| Start | Duration (s) | Initial central T (K) | Direct | New direction, strict | LW 10⁻⁷ | LW 10⁻⁶ |
|---|---:|---:|---:|---:|---:|---:|
| 254 | 56,565.60 | 4,779 | 29 | 11 | 9 | 9 |
| 260 | 28,858.66 | 7,652 | 32 | 11 | 8 | 8 |
| 292 | 2,305.38 | 51,864 | 25 | 7 | 7 | 6 |

Counts include Newton corrections in the accepted solve. Backtracking
can evaluate the residual more than once per correction. The counts
do not predict the wall time of a moving calculation. The initial
dominant defect is He²⁺ in shell 22, 22 and 14 respectively. Using the
logarithm of its destruction to production balance makes deviations
of several orders of magnitude visible to the line search. Include
storage on both sides. Take positive Newton increments additively
to avoid exponential overshoots, retain exponential decreases for
positivity and update the transformed helium balance in log space.
Both variants use the native compensated update for infrared energy.
The direct variant uses exponential increments elsewhere. Both verify
the original untransformed equations.

## A limited accuracy experiment

Use 10⁻⁸ for the componentwise backward error. This comparison target
is 100 times tighter than the 10⁻⁶ coupling scale. The two norms
test different equations. In a preliminary
260 trial, asking for 10⁻¹⁰ in all rows stalled after 64 iterations
at 7.24 × 10⁻⁹ in the LW balance. The scale includes both stored
energies, gross continuum absorption and emission, the magnitude of
the net atomic and HD line term and both through-going face energies.
Near cancellation inside a net line term is not independently bounded
by this test.

Keep every row strict by default. Only a failing LW energy row can
use the extra allowance. Let a be its prospective relative tolerance
and R its signed integrated residual in erg/cm³. Set D to the
unshielded forward rate per energy density times the substep in
seconds, using the actual band edges and Titan's coefficient. Require
all of the following in that shell.

* Both endpoint temperatures lie between 10 and 10,000 K, keeping the
  [previous local experiment](../early/README.md) restricted to its
  original cool gas range. This range is an experimental guard.
* The usual relative backward error is at most a.
* D × max(E_old, E_new) × a ≤ 10⁻⁸. This tests the effect of a
  fractional field perturbation of size a. For a = 10⁻⁶, a shell
  with an unshielded exposure above 0.01 cannot qualify.
* D × |R| ≤ 10⁻⁸ and |R| ≤ 10⁻⁸ n_H k_B T_old. Count the defect
  both as an energy error and as a field error lasting the whole
  substep. Here n_H counts hydrogen nuclei in all forms.

This rule differs from the local test, which bounds the exposure of
the entire field. Increasing a tightens the field eligibility test
while allowing a larger relative defect. Keep evaluating the
transport and photo rates, including shielding, on every trial.
No radiation floor, hold, group deletion or timestep increase is
involved. The rule estimates a local effect. It cannot bound an
incoming front, propagation to other shells, or a long accumulated
history.

With a = 10⁻⁶ and 1, 2 or 4 substeps, 14 of 2,100 shell updates used
the allowance. Comparing all shared clocks with the strict solve,
the largest absolute temperature difference was 1.01 × 10⁻⁹ K or
less. The relative difference in integrated escaping LW energy was
under 3 × 10⁻¹⁶. At a relaxed shell the largest change in the
one-step unshielded exposure was below 8.5 × 10⁻¹⁷. Over all shells
the largest sum of absolute exposure changes was 3.94 × 10⁻⁴ at
the hot start, even with a strict core. The unshielded estimate
there is extremely large and does not give a useful absolute
guarantee for the whole cloud. The hot case needs a separate
accuracy check on the irradiation of cooler gas.

Four versus eight substeps changed H₂ by as much as 4.67 × 10⁻⁷.
Some local LW energy densities changed by over 10% under that
refinement. The timestep uncertainty matters even when a tighter
Newton test makes little difference. For a live calculation retain
full verification when testing the [guarded predictor](../../../lw-predictor/stage/lines/span/control/README.md)
until moving, illuminated tests resolve the onset of feedback.

## Scope and numerical checks

Start each case independently at the indicated checkpoint. Hold the
100 shell volumes and densities fixed. Initialize H⁻ and H₂⁺ at zero
as in the earlier experiments, then carry their finite inventories.
Solve backward Euler for gas temperature, chemistry and six groups
of radiation in the same system. Recompute exterior columns and
stationary Bézier angular factors on every residual evaluation,
freezing them only in the block tridiagonal Jacobian. Eliminate
the face flux using the static first moment with time storage,
opacity and the native thin upwind transition. The same luminosity
enters adjacent shells with opposite signs. The central face at
zero radius reflects. The outer bath is 54.5 K.

The archived source uses transient IR. This diagnostic uses stationary
angular factors even for IR, with time storage in the moments. It includes
HD, atomic and continuum exchange. It omits explicit H₂ line transfer,
motion, gravity, convection and burning. H₂ line power is absent from
the IR group. These states cannot be spliced into the original cloud.

The independent audit checks inventories, charge, positive populations,
fluxes, the first moment, six group balances and total storage at every
substep. The maximum face flux divided by c times the upwind energy
was below unity. The maximum first-moment residual relative to the
sum of absolute terms was 4.09 × 10⁻¹⁶ or less. The local total
energy error was below 5.14 × 10⁻¹¹ of the hydrogen thermal scale.

The first version of this test dropped the checkpoint's IR remainder.
At the outermost shell, one spacing between representable IR energies
times its volume was 5.77 × 10³⁸ erg. This exceeds the entire surface
energy over half the interval from 292. Restore the remainder in
both radiation and total storage and propagate it at each correction.
The maximum global error over 72 substeps was below 1.91 × 10⁻¹⁶
of the integrated thermal scale and 5.83 × 10⁻⁶ of the sum of the
absolute surface energies across groups. The column without_tail
shows the error if the saved low words are ignored during analysis.
Demanding 64 machine epsilons in each shell's thermal balance also
stalled the 254 solve. The global precision does not hold shell by shell.

In differences.csv, raw and strict compare search directions, mid and
weak use the two LW allowances. The pairs two/half and four/quarter
compare strict and 10⁻⁶ at fixed subdivision. Eight uses 10⁻⁶.
Differences are maxima at common clocks. Relative differences use
the trial as denominator. The dose column compares cumulative
endpoint quadrature. Exposure gaps sum absolute differences only
at identical timesteps. All physical quantities use cgs units.

## Reproduce

Use Julia 1.12.6, verification scripts in this checkout, the solver
checkout IV at `6fc4670a6fd87019aa6f3e8f9e299ab0f2abbea2`, and the same H₂ and CIA
table root as [Run 69](../../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/turn/mass/transport/coupled/README.md).
Choose fresh output directories. The first command audits the
archive. The second also runs the solver tests and regenerates all
27 cases for a byte comparison.

```bash
bash test/verify_ion_transport.sh "$OUT/check"
bash test/verify_ion_transport.sh "$OUT/rebuild" "$IV" "$TABLES"
```

Each nine-case batch used a single Julia thread and single-threaded
BLAS. Including compilation and CSV output, concurrent batches took
67, 66 and 58 seconds respectively on the shared machine.
Peak resident memory was below 1.68 GB per process.
