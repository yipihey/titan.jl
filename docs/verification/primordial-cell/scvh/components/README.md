# Separating ionization and thermal energy in the central pressure test

The [change in first-face acceleration](../README.md) at fixed gas
energy is sensitive to both hydrogen and helium. Changing the number
of H₂ molecules alone cannot explain it. An independent pure-hydrogen
benchmark also gives no reason to substitute the v1 tables wholesale.
These are offline comparisons. No accepted shell or closure has changed.

## A check independent of the v1 tables

Use all 44 states from [Militzer & Ceperley, Table I](https://arxiv.org/pdf/physics/0101079#page=8)
([journal article](https://doi.org/10.1103/PhysRevE.63.066404)). The four
corners below span the final central density and temperature. They
describe pure H in equilibrium. The actual core contains helium and
evolving populations. The results do not give a pressure correction
for the core.

| Density (g cm⁻³) | T (K) | Titan ΔE at T (eV/H) | Titan ΔP at E | SCVH linear ΔP at E | SCVH cubic ΔP at E |
|---:|---:|---:|---:|---:|---:|
| 0.04213 | 31,250 | +0.900 | −7.74% | −11.36% | −11.64% |
| 0.04213 | 62,500 | +0.619 | −6.45% | −12.83% | −12.99% |
| 0.09986 | 31,250 | +0.993 | −14.67% | −18.44% | −18.67% |
| 0.09986 | 62,500 | +0.849 | −10.33% | −15.00% | −15.16% |

[Residuals](pimc.csv.gz) subtract the Monte Carlo value. Pressure and
temperature differences are fractional. Convert rₛ to nuclei density
3 / (4π (a₀ rₛ)³). Use free charges at rest as zero for H, subtracting
13.59843449 + 4.478007/2 eV per H from the cold molecular reference.
The columns dp and de hold temperature fixed. The du columns invert
at fixed density and published energy. Titan bisection from T/2 to 2T
ends at adjacent floating point temperatures. Maximum closure over
132 inversions was below 7 × 10⁻¹⁴ eV/H. The table inversions use
the [same volume and energy constraints](../README.md) with X = 1.

The low and high columns pair opposite quoted pressure and energy
errors. All four pressure deficits persist even at the upper extreme.
The sigma columns divide fixed-T residuals by the quoted errors.
These comparisons exclude systematic uncertainties, including the
finite-size, time-step and nodal effects discussed in [the paper](https://arxiv.org/pdf/physics/0101079#page=5).
Signs vary elsewhere on this grid.

[Adjacent differences](changes.csv.gz) give the error in the energy
change in eV/H, canceling a constant reference offset. On heating
from 31,250 to 62,500 K in order of increasing density, Titan gives
−0.281 and −0.145 eV/H, SCVH linear +0.308 and +0.391 and cubic
+0.352 and +0.404. The sums of the two quoted endpoint errors
are 0.14 and 0.08 eV/H. A constant shift cannot remove the trend.

## Where the first-face force changes

At step 292 the original acceleration is +0.588 cm s⁻². The
[contributions](acceleration.csv.gz) below sum with that value to
give −2.042 or −1.856 cm s⁻². Positive points outward.

| Increment (cm s⁻²) | Linear | Cubic |
|---|---:|---:|
| Atomic excitation and trace species combined | −0.001 | −0.001 |
| H₂ | −0.116 | −0.093 |
| H⁺ | +0.956 | +0.807 |
| Helium ions | −2.395 | −2.994 |
| Separate fluids | −0.131 | −0.126 |
| Pure H at matched populations | −3.012 | −2.767 |
| Pure He at matched populations | +2.069 | +2.730 |

For the [shell terms](components.csv.gz), reproduce native P and u
exactly, thermalize atomic levels and remove trace species while
restoring the H and He totals. Convert the two particle fractions of
each pure fluid to nuclei fractions using [SCVH equations 36–37](https://adsabs.harvard.edu/pdf/1995ApJS...99..713S#page=12).
Average the three population increments over all six replacement orders.
Separate the species into pure fluids at table densities. Weight their
specific energies by mass and pressures by volume. Finally substitute
the table values at those same populations. This convention attributes
the mismatch between models without assuming a physical mixing path.

At common T, du is in erg/g and dp in dyn/cm². For each shell assign
the same finite slope (P_table(T) − P_table(u)) / (u_table(T) − u)
to each energy increment. Subtract slope × du from dp to get fixed_u.
This telescopes to the full fixed-energy difference. Take the left
minus right difference times face area divided by dual mass. The
partition depends on the chosen path, including that slope. Individual
terms are neither independent error bars nor new physical forces.

All 182 linear and 128 of 182 cubic samples have physical populations.
The remaining cubic samples imply negative He⁺⁺. Omit only their
population splits and any faces needing them. Keep the original
pressure comparisons. The [checker](../../../../../test/check_scvh_components.py)
verifies 3,100 states against independent volume and temperature
derivatives of the free energy within 64 machine epsilons in pressure
units. Recombining differences allows 128 epsilons for interpolation
and summation on the original physical scales.

## Pure-fluid grid checks

[Native grid](nodes.csv.gz) compares 176 nodes without interpolation.
LTE residuals divide by the corresponding SCVH value before subtracting
one. Use Γ₁ = 1/(ρ_P + ρ_T ∇ad) and cᵥ = S (S_T − S_P ρ_T/ρ_P)
with the tabulated logarithmic derivatives. The maximum relative
gap between Titan's two heat capacities was 5.98 × 10⁻¹¹ or less,
within the existing 10⁻¹⁰ LTE test. The normalized Maxwell residual
was at most 4.22 × 10⁻¹⁵. The largest independent derivative discrepancy
was 8.59 × 10⁻⁸ or less. The fd column uses log spacings ε^(1/5) in
a fourth-order difference of re-equilibrated states. Pressure and
energy-density derivatives use pressure units. Differencing can
amplify the equilibrium solve error by the inverse spacing.

At fixed populations, bare gives the residual without Coulomb and
hard-sphere terms. The next two columns give their additive increments
in reference units. Their sum with bare recovers matched. Twelve
rounded helium entries imply negative He⁺⁺ and leave blank splits.
At log₁₀ T = 4.74 and log₁₀ P = 11.6 the matched H pressure and
energy residuals are −2.51% and −7.21%. SCVH does not supply an
equivalent split here, so the discrepancy cannot be assigned to
the Coulomb model from this test.

## Reproduce

Use the [parent setup](../README.md#reproduce), IV at `a101e4bc`,
Python 3.12 and Poppler pdftotext. The verifier checks source digests,
reads the archived Run 66 samples, rebuilds all five datasets and
compares their uncompressed bytes. Use a fresh output path.

```bash
curl -fsSL https://arxiv.org/pdf/physics/0101079 -o "$OUT/pimc.pdf"
bash test/verify_scvh_components.sh "$IV" "$TABLES" "$OUT/pimc.pdf" "$OUT/response"
```
