# What sets the sign of the central acceleration?

The [two-stage kinetics test](stages/README.md) carries both
molecular ions through the same time integration stages as the
gas. It resolves 241 additional shell problems at the original
Newton tolerance and identifies 510 nonpositive internal states.
The calculations remain local to each shell.

The [pressure response tests](sound/README.md) use the published
H₂⁺ partition sums and find negative adiabatic compressibility in
denser, cooler pure hydrogen. All sampled core shells pass that
local sign check. The central force remains sensitive to dissolution.

The [independent SCVH benchmark](scvh/README.md) gives inward
acceleration at all 14 central samples when gas energy is held
fixed. At the archived temperature, the same table gives outward
acceleration. The two constraints lead to different pressure gradients.

**Update.** The [statistical weight comparison](spin/README.md)
restored H⁻ proton spin. The subsequent [dissolution test](dissolution/README.md)
found that two internally consistent treatments can give opposite
accelerations. The inward result below omits direct ion dissolution.

At steps 279–292 the archived first interior face accelerates outward.
With the same chemical potentials in the rates and the gas free energy,
both tested bound H₂⁺ spectra give inward acceleration at **all 14 clocks**.
Using the original trace screening instead gives outward acceleration
at the last nine or eleven clocks. This dependence is large enough to
prevent interpreting the [archived reversal](../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/README.md)
as evidence for a hydrostatic core.

![First interior face acceleration at 14 saved clocks](acceleration.svg)

Solid curves use the lower partition sum and dashed curves the upper.
The grey curve shows the archived solution. Each orange or blue sample
is an independent replacement of the thermal pressure gradient. Keep
the stored turbulent pressure, masses, gravity, momentum fluxes,
geometry and other forces. These experiments do not evolve the cloud.

| Step 292, first face | Central T (K) | H nuclei in H₂⁺ | Pressure / gravity | Acceleration (cm s⁻²) |
|---|---:|---:|---:|---:|
| Archived | 51,864 | omitted | 1.01145 | +0.588 |
| Trace screening, lower | 53,436 | 10.43% | 1.00294 | +0.150 |
| Trace screening, upper | 53,672 | 11.32% | 1.00532 | +0.273 |
| Shared free energy, lower | 53,533 | 12.65% | 0.98140 | −0.959 |
| Shared free energy, upper | 53,787 | 13.65% | 0.98451 | −0.799 |

The [first comparison](forces.csv) also includes the original
kinetic oscillator with the gas rotor energy (`legacy`), the rotor
throughout (`original`) and oscillator throughout (`oscillator`).
The [common energy comparison](common.csv) excludes `legacy`, which
has incompatible partition functions by construction. In both tables
`original` in the acceleration column means the archived acceleration.
The ratio uses the magnitude of gravity. Fractions count H nuclei.

## What is conserved?

The earlier [conditional calculation](../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/ions/kinetic/hydrogen/README.md)
held deuterium and helium fixed. The new local backward Euler solve
updates H₂, H⁺, He⁺, He²⁺, D⁺ and HD. Solve explicitly for positive free
H, He, D and electron densities using elemental and charge constraints.
Use log densities for Newton updates. In each iteration the two
molecular ions z = (H⁻, H₂⁺) obey the original conditional rate law
dz/dt = b − Az. At fixed partners the finite step is exactly

    (A + I/Δt) z = b + z_old/Δt.

The positive hydrogen ion balance is now

    Δ(n_H⁺ + n_H₂⁺)/Δt = atomic ionization − D charge exchange
                            + D⁺ exchange with H₂ − MN − DR.

MN and DR include reverse reactions. Adding the two equations cancels
association, conversion and charge transfer without assuming that the
molecular charge stays constant. The hydrogen budget includes one H
per H⁻, two per H₂⁺ and one per HD. All charge carriers enter the free
electron constraint. The original deuterium density and fraction paths
now share one reaction sum. The implicit matrix shift is used only
by the local driver. The production trajectory has no ion history yet.

## Thermodynamic check

At each clock take shells 1–13 with the original density, specific
gas energy, radiation and overlying columns. Include the trial shell
in the columns. Its initial stored ions are zero because all its H and
charge already belong to other species in the archived composition.
The previous step duration sets the local response scale. This is a
constrained inversion, with no claim of an energy-conserving evolution
under prescribed radiation.

Use the [level data and limits](../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/ions/README.md)
of the parent audit. Change both forms of the H₂⁺ equilibrium constant
and the excitation energy derived from the same partition function.
The two bound spectra cover 337 tabulated and 86 incompletely specified
levels. They do not bound the pressure gradient or the true plasma EOS.

For each reaction, differentiate the full thermal Helmholtz density in
the stoichiometric direction and divide by kT. Subtract the logarithmic
mass-action expression using the kinetic equilibrium constant. In
[910 local inversions](hot.csv.gz) the six `mu_*` columns record this
difference for H₂ formation, H ionization, H⁻ and H₂⁺ formation and the
two helium ionizations. It need not vanish for two different constitutive
laws. At 292 in shell 1 with the lower spectrum the differences are
−8.30 for H⁻ and −0.286 for H₂⁺. Direct fourth-order differences of
the free energy agree with the two molecular derivatives within
1.41 × 10⁻⁷ and 4.94 × 10⁻⁹ respectively. The stencil uses 1/128 of the
smaller reactant or product to preserve positive densities.

For [728 further inversions](shared.csv.gz) use those derivatives to
supply all six equilibrium ratios at each Newton trial. Shift the
atomic chemical potential differences consistently. Retain the
multilevel atomic populations and their excitation and pressure terms.
The EOS derivatives depend on both ion densities. Include them as two
additional positive unknowns constrained to the conditional rate outputs.
The thirteen local unknowns include T. The two extra unknowns remain
local. Save both their trial values and the conditional rate outputs.

Agreement of the six final affinities is within 1.56 × 10⁻¹⁴ kT.
A [second start](repeat.csv.gz) uses independent thermal equilibrium
abundances and a 2% temperature perturbation. Maximum relative change
in any species, pressure or temperature is 7.85 × 10⁻¹⁴. The
[comparison](comparison.csv) against the independent equilibrium
inversion, which holds D fixed, gives maximum relative differences of
7.57 × 10⁻⁷ in pressure, 5.11 × 10⁻⁷ in temperature and 1.66 × 10⁻⁵ in
H₂⁺ abundance. This tests the dense limit. The two paths share the
Helmholtz EOS and cannot establish its accuracy against external data.

## Illumination and time convergence

Use [shell 99 at 170](../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/dose/README.md) with
[one common initial state](initial.csv) equilibrated at the original
radiation field, holding H₂ and H⁺ fixed during initialization. Hold
temperature, density, radiation and the overlying column fixed in each
trial. Keep the original field, apply the added LW field, or add the
same energy density to group 2 instead. Here illumination persists
for 610,354,419 s. The separate transport test lets the pulse escape.

The [1,533 steps](light.csv.gz) carry their own ion histories on
each of nine grids. In the [refinement table](pulse.csv) changes are
relative to the initial value and the lag is relative to the instantaneous
conditional steady state at the final gas composition. At 256 steps
LW reduces H₂ by 5.687%. Added optical light reduces H⁻ by 93.41%,
leaving 26.4% more H⁻ than the instantaneous estimate. The final
three grids give observed orders 1.000 for H₂ under LW illumination
and 1.027 for H⁻ under optical illumination, as expected for backward
Euler. No time order is inferred for the nearly unchanged weak field.
The [H⁻ cross-section cutoff](../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/dose/README.md#what-the-pulse-tests-in-the-molecular-network)
remains in force. This is a local response check, with no stellar spectrum.

## Limits

Applying the current thermal free energy consistently is a diagnostic
choice. The EOS lacks some trace-ion dissolution terms present in the
kinetics. In the shared test H⁻ itself reaches 1.44% per H nucleus
in the lower spectrum at 292. Validate the nonideal free energy,
statistical weights and rate ranges before adopting either prescription.
The gas is hotter than the shielding fit and parts of the reaction
network. The deuterium channels still use Titan's existing relative
rate prescriptions. A full simulation must also transport the ion
inventories and use them consistently in the opacities, energy,
shielding columns, stage histories, checkpoints and diagnostics.

See the [verification and reproduction instructions](gates/README.md).
