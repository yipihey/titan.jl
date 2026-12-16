# Molecular ions and the adiabatic pressure response

**Do not use either tested molecular-ion prescription as a general
equilibrium EOS yet.** In pure hydrogen at 0.1534 g/cm³ both give
a temperature interval where pressure falls during adiabatic
compression. A chemically stable stationary point and positive
heat capacity did not guarantee mechanical stability.

The [Coulomb decomposition and v1 comparison](coulomb/README.md)
identify a large pressure response to molecular ionization. The v1
ion sum restores a positive derivative on this grid while worsening
the comparison with molecular abundances.

This is a property of these **offline** closures. The 182 saved
hydrogen–helium shells in the [core comparison](../README.md) are
elsewhere in density and temperature. They all have positive
compressibility and Γ₁ for every prescription tested. These tests
neither establish a physical phase transition nor demonstrate
hydrostatic support or stability of a star.

![Adiabatic response with and without molecular-ion relaxation](response.svg)

## What changes when H₂⁺ can react?

The [486 samples](isochores.csv.gz) span 12,500–22,500 K in increments
of 125 K at each of three densities. Use the published partition
sum described below. Γ₁ is the logarithmic pressure derivative
with respect to density at constant specific entropy. The gas
sound speed squared would be Γ₁ P/ρ. Keep the signed derivative.

| Density (g/cm³) | Ion dissolution | Minimum Γ₁ | Samples with Γ₁ < 0 |
|---:|---|---:|---|
| 0.04213 | No | 1.156 | None |
| 0.04213 | Yes | 1.195 | None |
| 0.09986 | No | 0.503 | None |
| 0.09986 | Yes | 0.705 | None |
| 0.15340 | No | −0.708 | 15,375–17,625 K |
| 0.15340 | Yes | −0.096 | 16,250–17,000 K |

These ranges report sampled temperatures. They do not locate the
zeros exactly. In the densest gas the isothermal density derivative
turns negative over 15,250–17,875 K without dissolution and
16,000–17,000 K with it. At 16,500 K with dissolution, keeping only
the number of H₂⁺ per H nucleus fixed at its equilibrium value
changes Γ₁ from −0.096 to +1.511. Without dissolution at 15,750 K
it changes from −0.708 to +1.443. In this test all other chemical
coordinates respond while conserving charge and H. Across the
grid the minimum with H₂⁺ held is 1.318. The comparison identifies
which response allows the loss of stiffness. It supplies no reason
to freeze H₂⁺ dynamically or force a positive sound speed.

## Application to the stored Run 66 shells

Use the [same constrained gas energies](../dissolution/README.md)
at 279–292, with thermal atoms and the saved deuterium inventory.
With the [published sum](published.csv.gz) the 364 gas states
give Γ₁ ≥ 1.321 and χρ ≥ 0.869. In the earlier [nine treatments](states.csv.gz)
the 1,638 shell inversions all reproduce the prior pressure, energy,
temperature, heat capacity and ion fractions. The minimum Γ₁ is
1.306 and minimum χρ is 0.840 to three decimals.

At 292 the [first interior face](faces.csv.gz) gives −1.337 cm/s²
without dissolution and +0.696 cm/s² with it. These estimates
replace only gas pressure in the original momentum balance.
The central fraction of H nuclei in H₂⁺ is 12.71% and 11.85%
respectively. Using the published sum does not resolve the sign
ambiguity. The dissolution energy and volumes remain a modeling
uncertainty. Neither sign is a simulation outcome.

## Pure hydrogen benchmark

Use [Militzer and Ceperley, Table I](https://arxiv.org/pdf/physics/0101079#page=8)
and the [same density scale, energy convention and limitations](../scvh/components/README.md).
At fixed density and published energy the pressure errors are

| Density (g/cm³) | T of reference (K) | No molecular ions | Published sum | Published sum with dissolution |
|---:|---:|---:|---:|---:|
| 0.04213 | 31,250 | −7.74% | −17.34% | −15.03% |
| 0.04213 | 62,500 | −6.45% | −7.11% | −6.45% |
| 0.09986 | 31,250 | −14.67% | −34.79% | −29.20% |
| 0.09986 | 62,500 | −10.33% | −13.01% | −10.30% |

Omitting ions here means minimizing the same potential without
H⁻ and H₂⁺. That artificial comparison cannot justify dropping
particles or their charge from a kinetic model. In particular,
the measured grid has no data at 16,500 K at the highest density.
The sign test uses derivatives of the models, not derivatives
inferred from these widely separated Monte Carlo temperatures.

The [full comparison](comparison.csv.gz) uses all 44 points,
nine prescriptions and four constraints per point. In addition
to the omitted case, use the original rotor, oscillator, lower
and upper bound spectra with and without the [density penalties](../dissolution/README.md).
At fixed T, de is in eV/H and dp is fractional. At fixed energy,
fixed_dp and delta_T are fractional. Repeat at both quoted energy
limits without assuming pressure increases with heating. Molecular
fractions count nuclei. The published interpolation is checked
separately at the four corners above and the dense 15,625 K point.

At the latter point the [constrained free energy](curve.csv.gz)
of the lower and upper bound spectra has one sampled minimum
per treatment. Hold the H₂⁺ fraction and minimize over the other
coordinates, then bracket zeros of the envelope derivative on
the open unit interval with 128 or 256 subdivisions. Both grids
give the same [stationary fractions](stationary.csv.gz) as an
unconstrained solve to 10⁻¹¹. Values in this scan are differences
from a constant energy reference per nucleus in kT units. Highly
constrained states can have negative pressure and are never
returned as equilibrium gas. This scan cannot exclude unsampled
minima or a lower free energy in a mixture of phases.

## Interpolation and derivative checks

[Zammit et al., equations 26–27 and Tables 3–4](https://doi.org/10.3847/1538-4357/aa9712)
give the spin convention and partition sum over 423 bound levels.
Multiply the printed partition values by four to undo division
by the two proton spin multiplicities. At infinite T the sum of
Titan's weights is 44,350. Use this endpoint and the five table
points from 5,040 to 25,200 K. This only treats the ground
electronic state. At 51,864 K the interpolated sum is 28,470
compared with the earlier interval of 27,215–30,392.

Let x = hc × 21,376 cm⁻¹ / (kT). Interpolate R = exp(x/2) Q
in x and differentiate the same function for energy and pressure
response. Each exponential in R has a slope in [−½, ½] in its
exponent since the excitation cannot exceed the binding energy.
Thus |R⁽ᵐ⁾| ≤ 2⁻ᵐ max(R) with the maximum at an endpoint by
convexity. The degree-five Lagrange remainder is the product of
the six node offsets times the divided difference including x.
Differentiating the latter k times adds k copies of x and a factor
of k!. Bound it by k! max(R) / [2⁶⁺ᵏ (6+k)!]. Apply the product
rule and propagate the printed half-unit rounding through each
basis function. The [moment bounds](moments.csv.gz) on Q, dQ/dx
and d²Q/dx² are conditional on rounding to the displayed precision,
the excitation support and the published set of levels. They
exclude the plasma model and numerical errors in the underlying
level calculations. They are not bounds on Γ₁.

The [equilibrium calculation](../../../../scripts/ion_equilibrium.jl)
eliminates chemical coordinates with the composition Hessian.
Derivatives use χρ and χT of log pressure with respect to log
density and temperature and cᵥ in units of k per H nucleus.
Then Γ₁ = χρ + P χT² / (n_H,tot kT cᵥ). Check by resolving
at perturbed density and specific energy with du = P dlnρ / ρ
to first order. For [144 comparison states](errors.csv.gz) and
[384 published-sum states](direct.csv.gz) halve the log perturbation
from 10⁻⁴ twice. The first spacing balances second-order truncation
against a 10⁻¹² equilibrium solve error divided by spacing.
Errors divide by max(1, absolute derivative). The largest final
Γ₁ discrepancy is below 8.5 × 10⁻⁹. Other differences converge
more slowly near the strong response, including a remaining
Maxwell discrepancy of 0.00154. The temperature scan independently
checks all signs, including the constrained derivative.

## Reproduce

Use the [parent setup](../scvh/components/README.md#reproduce)
with IV at `a101e4bc` and [the two input tables](../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/ions/README.md#reproduction)
in `$data`. Archive inputs outside the source tree. The verifier
checks the digests and compares derived data byte for byte.

```bash
curl -fLsS 'https://iopscience.iop.org/0004-637X/851/1/64/suppdata/apjaa9712t4_ascii.txt?doi=10.3847/1538-4357/aa9712' -o "$OUT/table4"
bash test/verify_ion_sound.sh "$IV" "$data" "$OUT/table4" "$OUT/pimc.pdf" "$OUT/response-check"
```
