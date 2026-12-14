# Localizing the production derivative discrepancies

## Subsequent production suite

On the Run 60 solver `f9eb08e3` the original production suite passed
395 of 399 checks. The separate branch `science-production-tangents`
at `cdef0fcac9591e0cc6558d5ec7654ac170cd3d06` records the test
changes and results in `docs/verification/production-tangents`.
All 518 revised checks passed. The [selected radiation branches](branches/README.md)
and [thermal extrapolation](tangents/README.md) test local derivatives
under explicit assumptions. The original finite differences across
switches still exceed the earlier thresholds. The running calculation
and the solver source are unchanged.

## Historical measurements

The [Run 55 production tests](../continuum/angular/continued.md)
reported three failures. They remain open. This audit changes neither
the equations nor the acceptance thresholds. It uses the D1 fixtures
from solver `6bb989bcb042146bcce9dcf988691628e89d4d52`. The checks use
analytic H₂ cooling on a 100-zone test cloud after two steps and an
independent prescribed ionization front. Neither is the live simulation.

The [later test on a405154d](branches/README.md) follows the
selected limiter branches and measures the response to rounding
the chemical composition. It resolves the cloud discrepancy along
each selected branch. The ordinary production assertions remain open.
The [ionization front tests](tangents/README.md) identify a cubic
finite difference error from the positive weights and check the
temperature derivative in four directions.

The full suite on `6bb989bc`, used for the [wide z = 19 calculation](../z19-wide/README.md),
also passed 396 of 399 production checks. D1 failed at lines 442,
472 and 532 of `test/test_production_gates.jl`. The two restart cases
passed 261 checks, the complementarity solve passed 27, and the time
order test passed 57. The separate solver suite passed 12,316 checks.
The production failures remain open on this revision as well.

The fixed-origin trial `ec6e51d6` also passed the 12,316 solver
checks and 396 of 399 production checks. The same D1 assertions
failed. Neither thresholds nor the finite difference sequence
changed in this trial.

## Cloud

The [summary](summary.csv) uses every node including both boundaries,
with the original normalized direction and a second direction shifted by
π/2. The wall velocity at the origin is fixed. At each spacing h the
secant is [R(hv) − R(−hv)]/(2h). The baseline is the automatic
derivative J(0)v. The diagnostic asserts bitwise agreement with the
production Jacobian product. All discrepancies use the original D1
denominator, including after a component is subtracted.

* **raw** compares the secant with J(0)v.
* **rest** subtracts the secant discrepancy of one term from that of the
  whole row. In E₁ this is the divergence of thin-limit pressure work,
  including the optical-depth weight. In F₂ and F₄ it is the angular
  target of the thin flux constraint with its area and weight.
* **smooth_face** isolates only the difference between the solver's
  reconstructed or upwind face energy and the arithmetic mean of the
  adjacent energies. It removes this difference from the discrepancy,
  retaining the perturbations of all angular factors. No substituted
  energy enters the state or the residual.
* **integral** compares the secant with the mean of J(−hv/2)v and
  J(hv/2)v. This is midpoint quadrature on the two halves of the
  perturbation interval. For a continuous function with a kink at
  zero, this can agree with the secant even when J(0)v does not.
  Agreement cannot establish differentiability at zero.

For each row take the smallest absolute discrepancy on the original
seven spacings 10⁻³ through 10⁻⁹. Also take the smallest maximum of
two adjacent errors. The reported **best** and **pair** maximize these
quantities over nodes separately. A remainder normalized by the full
row can be small even when the component is important in its own units.

| Row | Original best | Smooth face | After removing term | Two midpoint derivatives |
|---|---:|---:|---:|---:|
| E₁ (6) | 1.58e−6 | 1.90e−9 | 1.90e−9 | 8.34e−10 |
| F₂ (9) | 3.21e−4 | 3.21e−4 | 7.68e−11 | 1.38e−6 |
| F₄ (13) | 1.14e−4 | 1.14e−4 | 2.37e−13 | 5.15e−9 |

At E₁ node 62 and h = 10⁻³ the signed discrepancy falls from
−2.85e−6 to −1.33e−9 when removing only the energy reconstruction
contribution. At F₄ node 28 the same comparison gives −1.13725e−4
and −1.13718e−4. It takes removal of the full angular target to
bring that discrepancy down to 7.51e−13. This distinguishes the
face reconstruction in pressure work from the angular factor in the
flux equation. A different donor rule alone would leave the F₄
discrepancy almost unchanged. These are diagnostic substitutions
and do not justify changing the physical transport.

The table uses the original direction. Changing direction increases
the worst raw F₂ discrepancy to 0.0129. Even the two-midpoint comparison
leaves errors above 1e−6 in F₂ in both directions. A change to the flux
threshold based on the original direction alone would be misleading.

## Ionization front

The [species normalization trial](species/README.md) compares the
chemical Jacobian with analytic derivatives and traces the remaining
thermal discrepancy to the absorption terms in groups 4 and 5.
The trial still fails the original thermal best-error check.

With convection off, node 15 sets both temperature errors in the
original direction. The five-point stencil gives 6.29e−9 and 1.41e−8,
above the requested 2e−9 and 1e−8. Fit an odd polynomial through degree
seven to the antisymmetric differences at distances h through 8h
by unweighted least squares. This reduces contamination by lower
orders of truncation error on a smooth function. It also samples more
distant states. Use the same six base spacings for both stencils,
retaining h = 0.03 as a separate wide-spacing check. The alternative
gives 6.54e−9 and 1.63e−8. The second direction meets both limits with
either stencil. Neither observation proves roundoff is the sole cause.

## Reproduce

Use Julia 1.12.6, the [single-thread setup](../continuum/angular/coupled.md#reproduction)
and the solver checkout above. Run the scripts from the analysis checkout.
The Julia script includes the production test file solely for its state
builders. Run the production suite separately.

```sh
set -eu
work=$(mktemp -d)
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/production_slopes.jl "$work/probes"
python3 -B scripts/production_slopes.py "$work/probes" > "$work/summary.csv"
cmp "$work/summary.csv" docs/verification/production-slopes/summary.csv
```
