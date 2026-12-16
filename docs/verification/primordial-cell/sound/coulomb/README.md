# Why pressure falls when molecular ions equilibrate

The large negative contribution to the adiabatic pressure derivative
comes from the Coulomb terms along the equilibrating composition path.
Changing how the model counts H₂⁺ in that free energy removes every
negative Γ₁ in the high-density scan. It also changes the chemistry
substantially. **Keep this comparison offline.** Neither treatment
passes all the tests below.

## What changes and what stays fixed

Both calculations use the [same partition sum](../README.md), derived
from [Zammit et al., Table 4](https://doi.org/10.3847/1538-4357/aa9712).
Both conserve charge, count two H nuclei per H₂⁺, and include the
molecular ion in the free electron density. The current ion sum
(`published` in the tables) counts H₂⁺ among singly charged ions
in the ion–ion and ion–electron free energy. The
[v1 control](../../../../../test/ion_coulomb.jl) (`trace`) omits it
from just these two sums, following the
[archived mixture](../../../../../archive/julia/FreeEnergyEOS.jl#L952).
This isolates one choice in v1. All other species retain their current
treatment. Each variant is solved with and without the
[experimental dissolution terms](../../dissolution/README.md).

The [independent test](../../../../../test/check_ion_plasma.jl)
uses the actual archived and current Julia routines on the same 644
pure-H states. Switching the molecular term changes F, P and U by the
same amounts in both implementations to [within 10⁻⁹](legacy.csv.gz)
in units of kT per H nucleus for energies and n kT for pressure, with
n the number density of H nuclei. This tests the isolated change.

## Measuring the response

Let f = F/(N kT), where N counts H nuclei, and let q = n(H₂⁺)/n.
Use chemical fractions, log T and log ρ as coordinates. At equilibrium
the chemical gradients vanish. For fixed entropy, differentiate
S/(N k) = −f − ∂f/∂log T. Thus the symmetric response matrix A is
the Hessian of f with the temperature gradient added to the T,T
entry and the density gradient added to T,ρ and ρ,T. Add that same
density gradient to ρ,ρ to account for n in P = n kT ∂f/∂log ρ.

Eliminate temperature and all free chemical coordinates except q.
Write v for a unit change in q at fixed density, w for a unit change
in log ρ at fixed q, both after elimination. The residual curvature
is K = vᵀ A v, the coupling B = vᵀ A w, and p = P/(n kT). Then

    dq/dlog ρ = −B/K
    Γ₁ = Γ₁(held q) − B²/(K p).

In the [ten-term split](terms.csv.gz) each contribution uses the same
v and w. Use the pressure row of each Aᵢ for coupling and Γ₁. The
individual terms describe the total response along one path. Removing
a term would change that path. The [decomposition](../../../../../test/ion_stiffness.jl)
reconstructs the independent equilibrium derivatives at all
[850 states](response.csv.gz).

| Minimum Γ₁ at 0.1534 g cm⁻³ | T (K) | K | B | Held q | Coulomb share of Γ₁ | Total Γ₁ |
|---|---:|---:|---:|---:|---:|---:|
| Current sum | 15,750 | 9.173 | −3.675 | 1.443 | −2.483 | −0.708 |
| Current with dissolution | 16,500 | 10.544 | −3.598 | 1.511 | −1.881 | −0.096 |

The free-electron radii at the minima are 5.20 and 5.34 Bohr radii.
The nuclear radius parameter is 2.6. [Potekhin & Chabrier,
p. 5](https://arxiv.org/pdf/astro-ph/0009261#page=5) discuss comparison
data extending to electron rₛ = 2.074 and the relevance of bound
states. This raises an extrapolation concern without defining a
sharp cutoff. The split also includes the
[electron exchange and correlation term](https://arxiv.org/pdf/1311.4903#page=3).
It cannot identify an individually incorrect coefficient.

## Independent comparisons

Unweighted mean absolute errors from the [comparison](comparison.csv.gz)
use 40 hydrogen states at T ≥ 5,040 K in
[Militzer & Ceperley, Table I](https://arxiv.org/pdf/physics/0101079#page=8).
P(E) holds density and specific energy fixed. U(T) and the fraction of
nuclei in H₂ hold density and temperature fixed. Only 34 points have
reported cluster fractions. The final columns use a separate
81-temperature scan, 12,500 to 22,500 K every 125 K at rₛ = 2.6.

| Ion sum | Dissolution | P(E) | U(T), eV/H | H₂ fraction error | Min Γ₁ | Negative samples |
|---|---|---:|---:|---:|---:|---:|
| Current | off | 7.15% | 0.662 | 0.0595 | −0.708 | 19 |
| Current | on | 6.21% | 0.610 | 0.0664 | −0.096 | 7 |
| v1 | off | 5.62% | 0.692 | 0.0712 | 1.180 | 0 |
| v1 | on | 5.19% | 0.644 | 0.0741 | 1.237 | 0 |

At 15,625 K and rₛ = 2.6 the [cluster analysis](https://arxiv.org/pdf/physics/0101079#page=10)
estimates 6% of protons in H₂⁺. With dissolution, the current sum
gives 4.23% and the v1 sum gives 0.45%. The neutral molecular fraction
is 33% in the reference and about 65% and 69% in the two calculations.
Cluster membership depends on the analysis method. We use the reported
H₂⁺ estimate directly and leave the unspeciated remainder unassigned.

The [stored core states](checks.csv.gz) cover shells 1–13 at steps
279–292 of the diagnostic Run 66 branch. For the current sum Γ₁
stays above 1.32 and relaxation lowers it by at most 0.0185. These
states do not sample the negative response above. Replacing only the
gas pressure gradient at fixed density and energy in the [first-face
budget](forces.csv.gz) gives +0.696 and +0.294 cm s⁻² at 292 with
dissolution for current and v1 respectively. Without dissolution it
gives −1.337 and −1.374. The archived rate was +0.588. No trajectory
or stellar endpoint follows from this substitution.

## Reproduce

Use [the parent inputs and Julia environment](../README.md#reproduce)
with the solver at `a101e4bc`. Run in the verification checkout.

```bash
bash test/verify_ion_stiffness.sh "$IV" "$data" "$OUT/table4" "$OUT/pimc.pdf" "$OUT/stiffness"
```

The [checker](../../../../../test/check_ion_stiffness.py) tests charge
and mass accounting, identities and the earlier equilibrium archive.
[Direct compression](compression.csv.gz) solves the fixed-energy
problem again on either side of 436 states using du = P dlog ρ / ρ.
Halving the log spacing from 2.5 × 10⁻⁵ to 1.25 × 10⁻⁵ reduces maximum
absolute Γ₁ error from 1.04 × 10⁻⁸ to 2.72 × 10⁻⁹ with all signs
preserved. Maximum error in the current sum's dq/dlog ρ falls from
1.58 × 10⁻⁹ to 4.42 × 10⁻¹⁰. The archived H2p column is 2q.
The verifier compares all seven derived tables byte for byte.
