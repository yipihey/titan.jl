# Molecular inventories in both integration stages

The [six-group transport test](transport/README.md) couples radiation
between 100 static shells. A new Newton direction saved more work
than relaxing the Lyman–Werner residual. The audit measures both
effects separately and retains the infrared energy remainder.

The [earlier cloud starts and six-group exchange tests](early/README.md)
measure sensitivity to the initial ion populations, time resolution
and LW accuracy. [Replay the velocities](early/results/motion.html)
at the same mass over 25 shared clocks.

The [moving 100-shell calculation](dynamics/README.md) solves for
the interior velocities. The first mass shell reverses three times
at all seven time resolutions. A separate comparison restores
nonlocal H₂ transfer and checks a cold restart across the first turn.

The [100-shell transport experiment](flow/README.md) follows both
molecular ions through a converging flow on the Run 69 grid. At
equal gas energy, replacing the gas pressure gradient changes the
sign of the first interior acceleration at eight of eleven clocks.

The [HD exchange test](hd/README.md) compares two choices of
rate coefficients in 72 isolated cells from Run 69. HD changes
by up to 69% while pressure changes by at most 1.55 parts per million.

The [moving-shell experiment](motion/README.md) evolves the first
interior face with pressure work, self-gravity and both molecular
ions. It resolves multiple velocity reversals in one output interval
of a driven two-shell calculation.

The [gas energy experiment](energy/README.md) tests the pressure
response and finds an internal temperature overshoot of 2,510 K
that endpoint refinement alone misses.

The [retry and timestep study](refinement/README.md) recovers 16
complete two-stage steps and all 29 failed backward Euler attempts.
It also identifies a charge deficit in the remaining endpoint
failures and follows the most sensitive cells to 512 subdivisions.

**Check the physical intermediate state before using it.** In 510
of 17,500 local shell tests, the chemistry converged at the evaluation
point but reconstructing the intermediate state gave at least one
nonpositive abundance. An additional 122 cases failed at the endpoint
and seven at the midpoint. Repeating a solve with a better Newton
direction helps with convergence. It cannot make a negative physical
state acceptable.

This is an offline test of the [finite ion equations](../README.md).
It uses the existing reactions, including proton exchange through
the molecular ions. Density, temperature, incident continuum and
overlying column stay fixed in each cloud test. The local shell's
shielding column follows its trial abundances. These are independent
calculations from saved profiles, with no transport, energy update
or feedback to the gravitational field. No accepted simulation state
was changed.

## What the two stages require

At constant volume use the actual number densities of H, electrons,
H₂, H⁺, D, D⁺, HD, He, He⁺, He²⁺, H⁻ and H₂⁺. Reconstruct the
initial free H and electron densities with the two fast ions in
conditional steady state. Hold the other starting abundances fixed.
The preparation uses 32 machine epsilons to leave room for re-summing
the inventories at the existing 64-epsilon entry check. At step 132
in shell 89, a 64-epsilon preparation left a 64.71-epsilon charge
error on re-summation. One more iteration reduced this to 0.86.

For each shell take the duration of the last accepted cloud step,
or the first proposed duration at time zero. Denote the old state by
z₀ and the internal step fraction by γ = 2 − √2. At fixed volume the
first stage of Titan's time integration can be written

    m = z₀ + γ Δt R(m, (E₀ + Eγ)/2) / 2
    zγ = m + (m − z₀)

The rates use m. Test zγ for positivity before constructing the
second stage. Use the solver's actual coefficients and history rule

    z* = zγ + B (zγ − z₀)
    z₁ = z* + C₂ Δt R(z₁, E₁)

The history z* can have negative components. It is used only in
linear storage terms. In eleven successful cases a component of
this history was negative. Rejecting all such histories would lose
valid solutions. The stored intermediate and endpoint abundances
must both be positive. No clipping is applied.

Both stages carry the finite H⁻ and H₂⁺ densities through the existing
two-species implicit solve. The hydrogen charge equation evolves
H⁺ plus H₂⁺. For the kinetic backward error, use the magnitudes of
the old and new storage terms and the gross losses. The history
keeps its sign in the residual. This makes the scale meaningful
when history is negative or the initial abundance is tiny.
Only the local two-stage tests and their backward Euler comparisons
use the two-sided scale.

## Results from 175 cloud clocks

The [summary](summary.csv) covers 100 shells at each of 175
[saved clocks](../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/ions/kinetic/hydrogen/cloud/README.md).
It includes the diagnostic mixed-IR continuation. Values beyond
10,000 K are extrapolations of the shielding fit. The hot cells
also reach temperatures beyond the range of the radiative
association fit. They are stress tests only.

| Result | Ordinary Newton | With targeted correction |
|---|---:|---:|
| Two stages resolved | 16,605 | 16,846 |
| Initial inventory failed | 15 | 15 |
| Midpoint solve failed | 168 | 7 |
| Nonpositive internal state | 499 | 510 |
| Endpoint solve failed | 213 | 122 |

When the ordinary full step fails to reduce the backward error,
try one extra direction before backtracking. Retain the full Jacobian
and request zero linearized change in rows already within tolerance.
This prevents tiny residuals in fast balances from dominating a
correction in a slower one. Evaluate every nonlinear equation again,
require strict error reduction, and use the same 64-epsilon acceptance
test. If the alternate direction fails, backtrack on the ordinary
direction. Invalid reaction scales in a trial cause its rejection.
An invalid starting scale propagates as an error.

Every previously resolved case still passed. The largest relative
change in any of their twelve densities was 8.39 × 10⁻⁹ or less.
The corrected solve used 93,072 Newton iterations versus 93,152
on those shared cases. The respective trial counts were 93,809 and
94,034. These counts exclude unsuccessful solves. No runtime gain
for the full hydrodynamic solver follows from them.
The [cell table](cells.csv.gz) records fractional differences for
shared successful states and leaves other comparisons blank.

The corrected method first fails at step 233. Of the 510 nonpositive
internal states, 352 involve He²⁺ alone, 101 both helium ions, 54
the electrons and several hydrogen and deuterium ions, and three
H₂⁺ alone. Some are extremely small trace abundances. Others are
material to the charged inventory. The first case at step 236,
shell 27 reconstructs about −5,374 free electrons cm⁻³ from a
starting value near 204,500 cm⁻³.

## Separating stiffness from the initial guess

Repeat all 639 failed attempts with valid starting inventories
using one, two and four backward Euler steps over exactly the same
interval. Respectively 628, 629 and 631 converge. Of the 628 cases
with both two- and four-step solutions, the largest change in a
hydrogen-bearing species, in H nuclei per total H nucleus, is
2.54 × 10⁻¹² or less. This normalization does not guarantee relative
accuracy of rare species. Refinement is not monotone in success.
Two cases passed a coarser calculation but failed with four substeps.

The [second initial guesses](seeds.csv) replay all 29 failed backward
Euler attempts, including repeated resolutions of the same cell.
For He²⁺ starting density j, freeze the other partners for a scalar
estimate (j/Δt + production)/(1/Δt + loss/j). This recovered seven
attempts, including two of the three cooler four-step failures.
Solving the frozen linear chain of all three helium stages instead
recovered five. In each trial only the Newton starting guess changed.
The old state, rates and termination test remained intact.

At four substeps the scalar guess leaves one helium problem in
shell 22 at 271 and five hot H₂ problems in the inner six shells
at 288–290. Separately, 15 starting molecular inventories failed
at temperatures above 51,000 K. These limitations and the
[uncertain pressure response](../sound/coulomb/README.md) preclude
identifying a physical core reversal from these data.

## Radiation timing

The [illumination test](pulse.csv) uses the original outer shell
99 at 170. Apply the same weak, constant LW and optical fields
as the [earlier backward Euler test](../pulse.csv). The flash adds
the LW pulse amplitude multiplied by 16 s²(1 − s)² where s is time
divided by the interval duration. This smooth test function peaks
at one and vanishes at both endpoints. Sample it at the actual
integration clocks. The table gives changes from the initial
abundance, positive for formation.

| Field and species | One step | Two steps | 256 steps |
|---|---:|---:|---:|
| Steady bright LW, H₂ | −5.6878% | −5.6875% | −5.6874% |
| LW flash, H₂ | −1.9258% | −2.9937% | −3.0658% |
| Optical, H⁻ | rejected | −94.599% | −93.453% |

The rejected optical step reconstructed −2.62 × 10⁻¹³ H⁻ cm⁻³.
The flash loses 1.14 percentage points more H₂ after refinement.
Faint endpoints cannot certify weak exposure throughout a step.
The fields are prescribed for the test, without a stellar spectrum.

## Verification

Use the [molecular setup](../gates/README.md) and the
[assembled cloud series](../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/ions/README.md#reproduction).
Set IV to the molecular-inventory checkout at `a33db70f`, Y to the
original cloud run, pin to its verified prefix digest file and a to
the assembled series through 292. Use a new output path for each
command in the verification checkout.

```bash
bash test/verify_ion_trbdf2.sh "$Y" "$a" "$OUT/recorded"
bash test/verify_ion_trbdf2.sh "$Y" "$a" "$OUT/fresh" "$IV" "$pin"
```

The [archive](trials.tar.xz) contains all stage records and failure
logs. SHA-256 is
`e395e8f8c4a5568c20b43bd161810bd31bf646ba253ee6d28bfef95e1e67fa5e`.
The [verifier](../../../../test/check_ion_trbdf2.py) checks original
inventories against native checkpoints, reconstructs each internal
state, and checks charge, H, D and He sums. Independent reaction sums
use 256-bit arithmetic for the molecular products and helium balances
with the original Float64 rate coefficients. The 128-epsilon check
allows for reevaluating forward and reverse rates and storage terms
separately. The intermediate state check propagates the corresponding
input error scales through the exact linear combination. The second
command also rebuilds all raw tables and runs the local unit tests.
