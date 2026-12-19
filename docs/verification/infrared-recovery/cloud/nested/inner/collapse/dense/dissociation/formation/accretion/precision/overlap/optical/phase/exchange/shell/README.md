# Balmer transfer in a single accretion shell

The [hydrogen population response](populations/README.md) extends this
test to seven peaks. It shows why the fixed populations here can
underestimate the resolved Balmer cooling in the hotter shells.

The group-2 radiation field at the [six optical peaks](../../README.md)
gives much larger Balmer losses in the hotter shells than an isolated
transfer calculation with the same atomic populations. At step 2257
the group calculation gives 29.86 L☉. Resolving the lines in this test
gives 1.174 L☉, of which the local continuum absorbs 1.170 L☉.
The excess reaching the two boundaries totals 0.00383 L☉.

This is a sensitivity test of the radiation field used in the atomic
rates. The level populations, temperatures, hydrodynamics and incident
radiation stay fixed. The result cannot be subtracted from the simulated
luminosity. The net cooling, populations and radiation field must respond
together in a coupled calculation.

## Budget at each peak

All powers are in L☉. The same emitting shell is selected as in the
[endpoint budget](../README.md). Group is the signed atomic Balmer term
in Titan. Resolved is the integrated net radiation produced by those
lines in the test. Return measures extra continuum absorption. Inner and
outer measure extra power leaving the shell through each face. The
comparison for these last three columns is to a ray with only continuum.
A negative difference means the line removed radiation from that ray.

| Step | Shell | Group | Resolved | Return | Inner | Outer |
|---:|---:|---:|---:|---:|---:|---:|
| 1914 | 28 | 0.000820 | −0.000482 | −0.000334 | −0.000053 | −0.000095 |
| 1999 | 28 | 37.881 | 1.9502 | 1.9487 | 0.000564 | 0.000945 |
| 2023 | 29 | 0.000584 | −0.000835 | −0.000511 | −0.000113 | −0.000212 |
| 2117 | 29 | 33.761 | 1.5764 | 1.5738 | 0.000969 | 0.001624 |
| 2155 | 30 | 0.007633 | −0.001288 | −0.000858 | −0.000153 | −0.000278 |
| 2257 | 30 | 29.857 | 1.1741 | 1.1702 | 0.001430 | 0.002397 |

[Series totals](series.csv) · [Individual lines and shell inputs](power.csv) ·
[Hα controls](checks.csv)

The [next peak](next/README.md) tests the same calculation at step 2313.

At the hotter peaks, Hα alone retains 0.13–0.26% of its local group
power. Across all 14 Balmer transitions the corresponding range is
3.93–5.15%. Higher members have smaller depths. The largest net terms
in the resolved calculation come from n = 7 or 8. The n = 16 contribution
is still 0.045 L☉ at step 2257. These sums cover the levels in the
simulation and establish no convergence with the number of levels.

At the three cooler peaks the continuum source exceeds the line
source for Hα. Keeping the absorption coefficient but setting the
continuum source equal to the incident radiation changes the sign.
Replacing the continuum source with the local Planck function keeps
the sign at all six peaks and changes the series totals by less than
1.5%. This comparison varies the source alone. No monochromatic
continuum opacity was measured here.

## Transfer and normalization

Sum coincident components for each upper principal quantum number
n = 3 through 16. Use the [Doppler depths](../README.md) from the
saved populations, including stimulated emission. The thermal windows
for distinct Balmer members are disjoint in these samples. This test
excludes scattering, overlap with other species, damping wings, turbulent
broadening and redistribution. It follows steady rays without time
history. It does not propagate excess radiation into other shells.

The incoming photon occupation at both boundaries is Titan's local
group reconstruction at line centre, held flat over the narrow profile.
The line power at that occupation is L. Let P be the spontaneous power
and scale a fractional occupation change by P − L. In these units
the incoming intensity is zero, the line source is L, and the
continuum source contrast is

    B = (P − L) × (group emission − group absorption) / group absorption.

This assumes the same within-group spectral shape for the incident field
and the continuum source. Use the directly recorded compensated
continuum difference. The continuum depth is the energy-weighted true
absorption rate times shell width divided by c. It excludes scattering.
B has units of power by construction. It is not the continuum luminosity.

Draw parallel rays at impact parameter p and integrate with projected
area 2πp dp. A ray that meets the inner sphere gives two separate
segments with different incident faces. Other rays traverse a chord.
This uses spherical symmetry to integrate over directions. On each
path, linearly interpolate the radial velocity between faces and
project onto the ray. At dimensionless Doppler offset x the line
depth per unit path is proportional to exp[−(x − u_los/b)²], where
b is the thermal speed. Velocity enters only the Doppler shift.

On a constant piece with line and continuum depths a and c, use the
formal solution with source (aL + cB)/(a+c) and transmission exp(−a−c).
Integrate the mean intensity in each piece analytically. Also solve
the continuum alone with identical incoming light. If J and Jc denote
the two path means, the contribution to net line production is
a(L − J) and the extra continuum absorption is c(J − Jc).
Measure the endpoint intensity difference independently. Integrating
each over projected area and Doppler offsets and multiplying by
Δr / (V τ₀ √π) gives powers. Here V is the shell volume and τ₀ its
radial line-centre depth. The normalization recovers L when the radiation
remains at its incident value. The largest absolute difference between
net production and the sum of return and both face powers across the
95 baseline tests was below 3 × 10⁻¹⁷ L☉.

## Numerical checks and replay

Use 16 Gauss nodes per impact interval, 64 equal path pieces per
segment and two six-point Gauss panels per thermal width. Six widths
beyond the extreme projected shifts leave a Gaussian tail of at most
erfc(6) per normalized profile. Halving all three resolutions changes
the series totals by less than 0.035%. Separate Hα checks double
each resolution and extend the wings to eight widths. The largest
relative change of net Hα power is below 0.01%. Doubling the physical
Doppler width at fixed integrated cross section changes the hot Hα
powers much more, by about 90%. The unit tests cover a homogeneous
sphere integrated by a power series, mixed uniform rays, equilibrium,
reversal of velocities and the projected volume.

The tables support replay using Python 3.12 and its standard library
from the verification checkout. The solver, Julia and the original
checkpoints are unnecessary for this step. The replay reads only input
columns of power.csv. Use a new output directory.

```sh
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/accretion/precision/overlap/optical/phase/exchange/shell
export PYTHONPATH=test:scripts
python3 -B -m unittest test_balmer_shell test_optical_exchange
python3 -B test/check_balmer_shell.py --table "$d/power.csv" shell-output
for x in power series checks; do cmp "$d/$x.csv" "shell-output/$x.csv"; done
```

To regenerate the inputs, follow the [atomic replay](../README.md)
or unpack its verified local supplement into a fresh directory.
Set REPLAY to the directory containing medium and lines. The checker
verifies the individual SHA-256 digests and reevaluates the atomic
products before forming the shell data.

```sh
python3 -B test/check_balmer_shell.py "$REPLAY" "$d/.." shell-rebuilt
for x in power series checks; do cmp "$d/$x.csv" "shell-rebuilt/$x.csv"; done
```

In power.csv, radii are in cm, velocities in thermal widths, energies
in eV and powers in L☉. Occupations, optical depths and transfer
weights are dimensionless. The controls labelled `incident_at_source`
set incident light to the continuum source, `bath` sets the continuum
source to the original incident field, and `no_continuum` drops
continuum exchange in the diagnostic. These variations apply to Hα
alone. The next physical check is to recompute level populations with
the resolved line field and test the continuum at the actual line
frequencies before interpreting a change in cooling.
