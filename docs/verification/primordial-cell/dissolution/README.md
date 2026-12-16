# Can ion dissolution change the sign of the central acceleration?

**Yes in this local test.** At step 292, including the existing
density penalties for H⁻ and H₂⁺ in a common free energy changes the
inferred acceleration of the first interior face from −1.399 to
+0.624 cm s⁻² for the lower bound partition sum. The upper sum gives
a similar change. These are two alternative evaluations of the same
14 saved states. Neither calculation advances the cloud.

![Acceleration changes sign with the ion penalties](acceleration.svg)

Solid curves use the lower bound partition sum and dashed curves the
upper. Positive is outward. With dissolution, the first positive
sample is 285 or 284, respectively. Without it, all 14 samples are
inward. The stored pressures give outward acceleration throughout.
Agreement with the stored sign at 292 cannot validate a prescription.

## Where the acceleration comes from

Replace only the pressure gradient on the original grid. Keep the
mass, velocity, gravity, turbulent pressure and all other forces.
The [force table](forces.csv) gives all 12 interior faces between
the 13 sampled shells. For each spectrum compare the
[corrected spin calculation](../spin/README.md) with the same
kinetic solve including the penalties.

| Step 292, first interior face (cm s⁻²) | Lower sum | Upper sum |
|---|---:|---:|
| Archived acceleration | +0.588 | +0.588 |
| Starting estimate without explicit ion dissolution | −1.399 | −1.237 |
| Change from composition and temperature | +1.159 | +1.124 |
| Direct H⁻ pressure gradient | −0.003 | −0.003 |
| Direct H₂⁺ pressure gradient | +0.866 | +0.927 |
| Final estimate | +0.624 | +0.811 |

The last four contributions beginning with the starting estimate sum
to the final estimate before rounding. The composition term evaluates
the old pressure law at the new state and subtracts its value at the
old state. The direct terms use the new state. This is an accounting
choice. Changing the order would assign the interaction differently.
The H⁻ pressure itself is positive, but here it increases outward.

For the lower sum the central temperature falls from 53,586 to
53,282 K. H⁻ falls from 2.72% to 1.28 parts per million of hydrogen
nuclei. The fraction in H₂⁺ falls from 12.32% to 11.46%. The latter
ion supplies most of the added pressure, 3.02 × 10⁹ dyn cm⁻².
The [cell table](cells.csv.gz) reports pressures in dyn cm⁻²,
temperature in K, H⁻ and H₂⁺ as fractions of hydrogen nuclei and
dimensionless log weights. Concentrations in the
[kinetic output](finite/results.csv.gz) are in cm⁻³.

## What was changed offline

In Titan v1, `archive/julia/ChemNet.jl` assigns zero direct excess
chemical potential to the two ions in `_dmu_sp`. Its seven-species
routine still includes free electrons. In
`archive/julia/FreeEnergyEOS.jl` the trace ions enter ideal
translation, binding energy and charge. The occupation calculation
uses electrons, H, H₂, He and He⁺. I found no binding-scaled
ion terms in those two routines.

The current trace rates in `src/kinetics/PrimordialNet.jl` include
direct log dissociation penalties proportional to the density of
perturbers. Use [the same two coefficients](../../../../test/ion_volumes.jl)
v₋ and v₊ in cm³. This test asks what follows if those terms arise
from a free energy bilinear in perturber and ion densities. It retains
the [shared mixture](../spin/README.md) for every other term.
It does not copy other approximations of the trace rate law.

* Let n_c = nₑ + n_H + n_H₂ + n_He + n_He⁺ + n_D + n_HD, as in the
  thermal mixture at positive electron density without heavy elements.
  The trace implementation omits D and HD from its direct penalties.
* Let S = v₋ n_H⁻ + v₊ n_H₂⁺. Add Δf = k_B T n_c S per volume.
  Uniform density scaling gives ΔP = Δf. The temperature derivative
  gives ΔU = 0 at fixed composition because these volumes are constant.
* Each perturber gains S in chemical potential divided by k_B T.
  The two ions gain n_c v₋ and n_c v₊. Omitting the reciprocal
  derivatives would give unequal mixed partials. For instance,
  changing H would affect the H⁻ potential while changing H⁻ would
  have no reciprocal effect on the H potential.

| Reaction constant | Change in ln K |
|---|---:|
| H₂ dissociation | −S |
| H ionization | 0 |
| H⁻ dissociation | n_c v₋ − 2S |
| H₂⁺ dissociation | n_c v₊ − S |
| He ionization | −S |
| He⁺ ionization | 0 |

At 292 in the lower-sum centre, n_c v₋ = 10.116, n_c v₊ = 0.181
and S = 0.0100. Consistency fixes the derivatives **given** this
free energy. It cannot justify the volumes or their density
dependence. The centre is also outside the temperature range of the
shielding fit. Keep this extension in diagnostics pending independent
dense-gas benchmarks. No solver settings, production rates, initial
conditions or checkpoints were changed.

## Independent checks

* All 728 finite solves passed at 64 machine epsilons with both
  starting guesses. The [largest repeated state difference](finite/repeat.csv.gz)
  was below 5.58 × 10⁻¹⁴ relative. All six reaction derivatives
  agreed with the gradient of the perturbed Helmholtz function to
  within 3.29 × 10⁻¹⁴ in units of k_B T. All [1,008 residual and
  derivative checks](derivatives.txt) passed.
* A separate [constrained equilibrium calculation](equilibrium.csv.gz)
  used a free energy per hydrogen nucleus, independent charge
  elimination and derivatives in log density and log temperature.
  All 1,820 cases passed chemical stability, heat capacity, pressure
  and energy checks. With helium relaxed, the largest relative
  differences from the finite step were 4.39 × 10⁻⁷ in temperature
  and 6.91 × 10⁻⁷ in pressure or less. Equilibrium holds D fixed.
* The Python audit reconstructs both volume coefficients from the
  previous trace decomposition. It checks the direct pressure and
  the sum of force changes with 16 and 32 machine epsilons respectively,
  allowing for rounding in density sums, products and division.
  The force scale uses the sum of adjacent pressures multiplied by
  face area over dual mass to allow cancellation across a face.
* The [cloud controls](pulse.csv) repeat the fixed 1,034 K test at
  step 170 in shell 99. All 1,533 substeps passed. With 256 substeps
  the injected LW pulse removes 5.68688% of H₂. The difference from
  the shared model is 3.33 × 10⁻¹⁶ of the initial H₂ abundance in
  magnitude. The largest difference across all controls and refinements
  was below 7.71 × 10⁻¹⁴. These fixed-field tests cannot establish
  the accuracy of evolving radiation around a star. See the separate
  [weak LW stopping experiment](../../lw-predictor/README.md).

[Reproduce the checks](reproduce.md)
