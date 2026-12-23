# Atomic balance and a conflict between HD reaction paths

The H I, He II and He I matrix solves reproduce an independent
normalization and elimination of the same transition rates. The
deuterium network has a separate problem. Its reversible reactions
cannot all satisfy pairwise detailed balance at the same positive
composition. This matters before interpreting the dissociation front
as a physically validated result.

## Atomic coefficients

For the original, undivided intervals in [Run 106](coarse/atoms.csv)
and [Run 107](fine/atoms.csv), rebuild the atoms at each stage in
the central one and two shells respectively. Check the captured
hydrogen ionization and recombination coefficients against the
[ionization replay](ions.md) exactly. The matrix for each atom is
copied before its workspace is reused. He I receives the He II ground
population as its ion density. Both use the code's sequential coupling.

Titan eliminates the excited states and computes recombination by
branching into the ground state. Here solve for all resolved levels at
once. For every excited state impose incoming current equal to outgoing
current. Replace the ground equation with a unit bound-particle count
including the unresolved Rydberg tail attached to the top shell. A
second right-hand side has zero total bound population and a unit ion
population. Sum continuum currents directly for both responses to
obtain effective ionization and recombination coefficients in s⁻¹.
This calculation assumes the unscaled recombination matrix and checks
that the exponential scaling threshold is inactive.

Across 18 sampled atom solves and 24 thermal controls, both 128- and
256-bit arithmetic gave identical coefficients when rounded to
binary64. Relative differences from Titan were below 5e−14. The summed
absolute level and tail differences were below 4e−16 of the total
bound density. The calculation reuses the binary64 transition matrix.
It checks the elimination, normalization and recombination arithmetic.
It cannot establish that the input cross sections or level truncation
are accurate.

## Thermal controls

Use metal-free H and He with mass fractions 0.75 and 0.25, six Planck
groups and a path length of 1e14 cm, as in test_cr_atom.jl. The two
intermediate [controls](lte.csv) use the central density and temperature
of the two saved endpoints. These are manufactured thermal states.
No cloud abundances are overwritten.

At 0.02270 and 0.02279 g cm⁻³ the relative forward–reverse imbalance
|S n_bound / (R n_ion) − 1| was about 3e−10. One extra Newton update to
the four equilibrium variables using the same free-energy residual and
Jacobian, followed by a warm equilibrium solve, reduced it below 7e−15
for these densities. The archived equilibrium solver accepts an infinity
norm below 1e−10 times the larger of one and the largest log variable.
Its stopping rule can therefore limit the precision of a thermal test.
The 50,000 K example already balanced within 7e−15 and did not improve.
The diagnostic leaves this stopping rule unchanged.

## Deuterium

In the actual 42 shell-stage samples of ions.csv, the net H atomic
ionization is 3.91–3.93e−7 of gross forward ionization. Charge exchange
minus ion fractionation accounts for this net to within 6.1e−9 relative.
This is a cancellation between channels, distinct from the thermal
control. The neutral and ionic exchange contributions to HD formation
sum to 9.55e27–1.07e28 cm⁻³ s⁻¹ before other HD reactions. These
currents alone do not measure the net HD production or energy loss.

Define K = n(HD) n(H) / [n(H₂) n(D)] using neutral atomic H and D.
If each reversible pair balances individually, the [rate fits](exchange.csv)
require the following values.

| Temperature | Neutral path k54/k55 | Via D⁺ (k50/k51)(k52/k53) |
|---|---:|---:|
| 200 K | 2.060 | 13.470 |
| 1,000 K | 2.613 | 2.409 |
| 2,000 K | 3.920 | 1.942 |
| 10,000 K | 5.577 | 1.551 |
| 30,203 K | 5.884 | 1.510 |

Adding H⁺ + D ⇌ H + D⁺ to H₂ + D⁺ ⇌ HD + H⁺ gives precisely the neutral
reaction. The product and direct ratios must coincide for a common
detailed-balance composition. The conflict already occurs at 2,000 K.
At the hot front k52 is held at its 10,000 K value and k54 is
extrapolated above 2,112 K. Also, using identical effective atomic
coefficients for both isotopes would require k50/k51 = 1 at pairwise
balance, compared with about 1.016 here.

A third comparison follows from Titan's equal non-binding terms for
ln K_HD and ln K_H₂. Their uncapped equilibrium constants imply
exp[(D₀,HD − D₀,H₂)/(k_B T)] = 1.0139–1.0142 across these samples.
This refers to those constants alone. The actual kinetics also use
limited neutral reactants. The measured K is 1.468–1.471. A moving
cloud need not be in equilibrium. The incompatible rate ratios follow
from the coefficients independently of the measured abundances.

Do not infer which fit is preferable from this comparison. The
gas can carry a finite reaction cycle even at stationary abundances.
A physical resolution requires checking the partition functions,
isotope conventions, valid temperature ranges and impact of changing
reverse rates. No reaction has been replaced or disabled here.

## Reproduce

Use the [archived environment and inputs](increment.md) with fresh
output paths. The one-argument invocation reads temperatures from
the two checked-in ions.csv files. Scripts run in separate Julia
processes because they intercept the atom and chemistry calls.

```sh
julia -t1 --project="$SRCJ" --startup-file=no --compiled-modules=existing scripts/graded_atom.jl "$OUT/thermal"
julia -t1 --project="$SRCF" --startup-file=no --compiled-modules=existing scripts/graded_atom.jl "$LIT" "$F" "$OUT/atoms-coarse" 638
julia -t1 --project="$SRCJ" --startup-file=no --compiled-modules=existing scripts/graded_atom.jl "$LIT" "$J" "$OUT/atoms-fine" 636
python3 -B test/test_graded_atom.py
```

The thermal run writes atoms.csv (archived as lte.csv) and exchange.csv.
T is in kelvin, rho in g cm⁻³ and number densities in cm⁻³. Coefficients
k50–k55 are in cm³ s⁻¹. The fields l1, normalization and minimum_fraction
use bound density as denominator. Saved coefficients are from Titan,
ion and rec from the independent solve. The test bounds describe the
archived records and have no effect on physical evolution.

The [charge-transfer sensitivity study](../../exchange/charge.md) compares the two analytic fits with tabulated ground-state rates.

The [coupled response](response.md) allows H₂ and HD to react alongside the ions and measures the molecular IR term.
