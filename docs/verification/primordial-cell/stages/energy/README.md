# Gas energy during local chemical relaxation

In the central shell from step 292, two half steps agree with one
full step to better than 10⁻⁹ K at the end of the interval. Yet
the full step reconstructs 56,791 K at its internal stage. Direct
integration to that same time gives 54,281 K. **Endpoint agreement
can miss a large transient in a stiff reaction network.**

These tests start independently from saved profiles on the
[experimental infrared branch](../../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/README.md).
They hold density, incident radiation and external columns fixed and
constrain the gas specific internal energy to its input value. The
prescribed radiation enters the rates. There is no radiation energy
update, transport or mechanical work. The experiment isolates the
pressure response to the equation of state and molecular inventory.

## Equations and inputs

Solve the [finite ion balances](../README.md) together with the
energy equation at the rate midpoint and BDF endpoint. Scale the
energy defect by the input hydrogen thermal energy density
`n_H,tot kT₀` after multiplying by ρ. Use the original Newton
tolerance of 64 floating point epsilons. Recover the internal
composition as twice the midpoint minus the old composition.
Reject nonpositive reconstructed densities. Find the associated
temperature by bracketing the energy target between T₀/2 and 2T₀,
then bisect to adjacent floating point temperatures. Failure to
bracket stops the diagnostic.

* For the [five cooler tests](cool.csv) use the same conditional
  ion inventories as the [adaptive isothermal tests](../refinement/README.md).
  At 10⁻⁶ the largest absolute temperature change was 1.04 × 10⁻⁵ K
  or less and pressure changed by less than 3.77 × 10⁻⁹ relative
  to input. The electron and H₂ columns are fractional changes
  versus the isothermal results, as are the three integrated
  reaction counts.
* In shells 1 and 2 at steps 279–292, set initial H⁻ and H₂⁺
  storage to zero to match the archived inventories. Their prior
  histories are unknown. Initial energy and pressure match the
  archived EOS evaluations exactly. Shielding and some reaction
  fits are extrapolated in these hot tests. The molecular
  partition functions retain the [existing limitations](../../README.md).
  A rapid relaxation from this initial inventory does not establish
  a physical time scale for the cloud.

## Resolving the intermediate state

[States](states.csv) lists modes with positivity alone (`nothing`),
endpoint checks (10⁻⁴ and 10⁻⁶) and additional internal checks
(`internal_`). For the latter, compare the reconstructed densities
at γ = 2 − √2 with the quadratic through the old and two half-step
endpoints, using the endpoint inventory norm. Interpolation is only
an error indicator. The integrator retains the two half steps.
Extrema include rate evaluations and reconstructed states.

At 292/1 the internal checks give peaks of 54,310.007 and
54,310.018 K. The tighter test used 346 accepted substeps with a
minimum duration of 1.35 × 10⁻¹⁶ s across a 2,484.72 s interval.
Use exact binary subdivisions of a local interval and check both
half steps for representability. The test allows 80 subdivisions
in depth to cover the [scan](scan.csv). The greatest depth used
was 65. No small increments are added to the absolute cloud clock.

The scan independently integrates to γ times the trial duration
in 1, 8 and 16 equal steps. At 292/1 and level 52 the 8 and 16
results still differ by 1.92 K. The archive records nonpositive
reconstructions in both shells of 292 at level 54 and failed
eight-step integrations at level 50. Missing values are failures.

## First-face force sensitivity

Keep the archived mass, geometry, turbulent pressure, gravity
and all other terms. Replace just the gas pressure gradient in
the recorded acceleration with the gradient from the two local
solutions. [Forces](forces.csv) gives accelerations in cm s⁻²,
positive outward. With endpoint pressures, the acceleration changes
sign at all 14 clocks, reaching −2.803 versus +0.588 at 292.
This is a sensitivity test. A coupled evolution must recompute the
other terms and carry forward the ion inventory.

For the mean force, weight midpoint and endpoint pressures by
1 − c₂ and c₂, then average substeps by duration. The separate
`arithmetic` trial instead imposes the energy constraint at the
reconstructed state, with midpoint temperature and pressure
averaged from the old and reconstructed values as in the hydro
residual. In a single step at 292 the two endpoint accelerations
agree within 10⁻¹⁰ cm s⁻², while their means differ by 0.134 cm s⁻².

## Reproduction

Use Julia 1.12.6, the molecular inventory checkout at `113d3e39`
as IV and the [assembled input series](../../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/README.md#reproduction)
as a. Run from the verification checkout with fresh directories.
The first command checks the [archive](trials.tar.xz), the second
also rebuilds the four experiments and compares every raw table.

```bash
bash test/verify_ion_thermal.sh "$OUT/recorded"
bash test/verify_ion_thermal.sh "$OUT/rebuilt" "$IV" "$a"
```
