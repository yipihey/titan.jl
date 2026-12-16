# H⁻ statistical weight and a reduced molecular response

The [follow-up dissolution test](../dissolution/README.md) keeps
this spin correction and checks the sensitivity to density penalties
for both ions. Their inclusion changes the sign at the last sample.

At the last stored clock, updating the H⁻ spin convention moves the
inferred first interior acceleration by another −0.44 cm s⁻² for both
bound H₂⁺ spectra. The [previous test](../README.md) used weight 1.
Both versions give inward acceleration at all 14 clocks for these
two spectra when using a common free energy. Each test replaces the
thermal pressure gradient only, retaining the original masses, grid,
velocity, turbulent pressure, gravity and other forces.

| Step 292 | T (K) | H⁻ per H nucleus | H nuclei in H₂⁺ | Pressure / gravity | Acceleration (cm s⁻²) |
|---|---:|---:|---:|---:|---:|
| Archived | 51,864 | omitted | omitted | 1.01145 | +0.588 |
| Lower spectrum, old weight | 53,533 | 1.437% | 12.65% | 0.98140 | −0.959 |
| Lower spectrum, corrected | 53,586 | 2.723% | 12.32% | 0.97285 | −1.399 |
| Upper spectrum, old weight | 53,787 | 1.417% | 13.65% | 0.98451 | −0.799 |
| Upper spectrum, corrected | 53,836 | 2.687% | 13.29% | 0.97600 | −1.237 |

The ratio uses the magnitude of gravity. The [first face records](forces.csv)
include both alternate molecular partition functions. The sign change
from the archived value measures a sensitivity. It cannot establish
whether the actual cloud reversed or how long any reversal lasted.

## Which change is supported?

The negative hydrogen ion has a singlet electron ground state. With
proton spin included, the weights of H, e and H⁻ are 4, 2 and 2.
The dilute dissociation factor is therefore 4, as in Titan v1
(`archive/julia/ChemNet.jl`) and
[Hirata & Padmanabhan, equation 15](https://arxiv.org/pdf/astro-ph/0606437#page=3).
Commit `5dbfe6f0` repairs the ideal H⁻ contribution in the gas free
energy. The numerical test retains the unequal translational masses
and the first two corrections in kT/(mₑc²) to the dilute electron
partition function. Dropping these corrections at 1,000 K changes
the factor by about 0.32 parts per million. The spin correction is a
linear term in T at fixed density and composition. It changes the
chemical potential and entropy without directly changing the internal
energy or pressure there.

A larger disagreement remains in the dense gas. At the corrected
lower-spectrum centre, hold composition fixed and subtract the trace
kinetic log dissociation constant from that derived from the thermal
free energy. The [terms](analytic-terms.csv.gz) for H⁻ are

| Contribution | Δ ln K |
|---|---:|
| Mass | −0.000816 |
| Explicit trace dissolution penalty removed | −9.567300 |
| Other occupation derivatives | −0.061883 |
| Coulomb | +1.245665 |
| Hard spheres | −0.025999 |
| Total | −8.410332 |

The direct penalty is the loss of statistical weight that the trace
rates assign to the weakly bound ion. The thermal free energy lacks
this explicit term. The remaining occupation term is the difference
after subtracting the mass and direct penalty in the absence of
Coulomb and hard-sphere interactions. Their increments are additive
at fixed composition. The corresponding H₂⁺ total is −0.269.
For H⁺ the file uses the reverse sign of the ionization log constant
so all entries follow the reaction derivatives of the free energy.
The [trace-state cross-check](hot-terms.csv.gz) reproduces all 2,912
archived affinity differences after subtracting ln 2 for H⁻. The
absolute tolerance 1,024 machine epsilons allows cancellation of
logarithms of order 100, as in the parent gradient test.

The dilute spin check cannot validate either dense prescription.
The hot core also exceeds the shielding fit's range. Keep the shared
constants in local tests until the treatment of pressure dissolution
is physically justified. The production kinetics still use their
original screening. No archived checkpoint was changed or advanced.

## Cost and verification

Commit `3434a136` derives six reaction constants directly from the
nonideal mixture. H⁻ enters the excess potentials here only through
free electrons, already a Newton variable. H₂⁺ enters the positive
charge sum as well. Keep its consistency equation and recover H⁻
from the existing conditional kinetic solve. Retain both ion histories
and both contributions to charge and hydrogen. This removes one of
13 unknowns and a nested free energy gradient. Compare all 12
densities, T and pressure with the original gradient calculation
using the corrected weight and the same initial guesses.

* Both methods solved 728 primary cases. Maximum relative difference
  across fields was 7.58 × 10⁻¹⁴ or less and pressure agreed within
  3.67 × 10⁻¹⁵. The reduced method passed 728 alternate starts to
  within 6.71 × 10⁻¹⁴. The full method passed 727. At 287, shell 8,
  the [remaining failure](gradient/failures.csv) had no descent at
  1.70 × 10⁻¹⁴ against 64 machine epsilons, about 1.42 × 10⁻¹⁴.
  [Varying the initial temperature](bench/starts.csv) confirmed the
  full solve failed only for the +2% guess. No tolerance changed.
* [Independent equilibrium](equilibrium.csv.gz) used the same spin
  convention in 1,820 constrained inversions. With helium relaxed,
  differences from the finite step were below 6.04 × 10⁻⁷ in T and
  8.31 × 10⁻⁷ in pressure. The kinetics evolves D and the equilibrium
  test holds it fixed. [Comparisons](comparison.csv.gz) give relative
  differences as new divided by reference minus one. Ion fractions
  use the total hydrogen nuclei density.
* [Analytic](gates/analytic.txt) and [gradient](gates/gradient.txt)
  derivative checks passed. The timing experiment alternated six
  batches of 50 warmed residual, Jacobian and linear update evaluations
  per method and state. [Median times](performance.csv) changed from
  408 to 210 µs and 432 to 235 µs. Allocations fell from 108,416 to
  88,640 bytes per evaluation. [Measurements](bench/timing.csv)
  include garbage collection with zero recorded compilation. Other
  jobs were active. These rates apply only to local Newton work.

## Lyman–Werner response

Use the [same cloud and controls](../README.md) in shell 99 at 170.
Both variants start with the original trace-equilibrated ions,
including the weak control. The shared calculation uses the thermal
rotor partition, an extra H₂⁺ constraint and a fixed temperature.
The instantaneous comparison freezes all rates at the actual trial
composition. All 1,533 steps in each variant passed inventory and flux
checks. The original driver reproduced the previous results byte for
byte.

At 256 substeps the [new calculation](pulse.csv) gives a 5.68688%
reduction of H₂ under the LW pulse. The change from the trace
formulation is less than 10⁻¹¹ of the initial H₂ inventory. The optical
control removes 93.40% of H⁻. Last-grid orders were 1.000 and 1.027,
respectively. The weak field gives a small H⁻ readjustment of 0.0163%
because the starting ions use the earlier rate convention. A
[predictor tolerance](../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/dose/stopping/README.md)
still needs a test of current illumination and energy and momentum
exchange. The existing H⁻ cross section has no coverage in the LW
bin. This experiment cannot test that missing response.

See [reproduction and solver checks](reproduce.md).
