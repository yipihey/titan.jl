# Where the collapse clocks separate

The [face comparison](faces/README.md) tests pressure precision
and compares the endpoint forces with the measured velocity changes
at the centre and the change in radial spacing through 10¹¹ cm⁻³.

Runs 100 and 106 reach a central n_H of 10¹⁰ cm⁻³ at different ages.
Run 106 arrives **25,841 years earlier**. Taking the two ends of each
saved [crossing bracket](brackets.csv) gives a range of 25,820–25,887
years for that lead. At the crossing, the inner 36 shells of Run 106
have a mass-mean temperature of 776.57 K and an H₂ fraction of 0.13383.
Run 100 gives 764.67 K and 0.14324. See [definitions and solver
differences](../README.md). Each run is continuous from z = 19.

## Elapsed time per density decade

| n_H range (cm⁻³) | Run 100 (yr) | Run 106 (yr) | Run 100 / reference | Run 106 / reference |
|---|---:|---:|---:|---:|
| 10⁶ to 10⁷ | 354,281 | 359,887 | 5.81 | 5.91 |
| 10⁷ to 10⁸ | 153,465 | 133,218 | 7.96 | 6.91 |
| 10⁸ to 10⁹ | 17,341 | 15,442 | 2.85 | 2.53 |
| 10⁹ to 10¹⁰ | 2,646 | 2,466 | 1.37 | 1.28 |

The [interval bounds](pace.csv) separate the middle two decades
even allowing either crossing anywhere between the saved endpoints.
The outer two intervals overlap between runs. These bounds cover
sampling only. Use 31,557,600 s per year. Integrating the diagnostic
law d ln ρ/dt = 1/t_ff gives a reference duration of
2[t_ff(ρ_start) − t_ff(ρ_end)] with t_ff = √(3π/(32 G ρ)) and gas
ρ = n_H m_H / 0.75. This is a local dynamical scale. The simulation
has pressure, a dark halo and mass flux through the sphere.

At 10¹⁰ cm⁻³ the net neutral molecular formation rate times 4.478007 eV
per H₂ is about 86% of the instantaneous H₂ gas loss in both runs
(`binding_over_h2`). This compares two power scales. The equation
of state already includes the binding energy. Adding this as a heat
source would count it twice.

## Momentum and velocity

In the [endpoint moments](moments.csv) weight each face acceleration
by radius times the participating gas mass. At the sphere boundary
use only half the inside shell mass. Normalize by the magnitude of
the gravity moment. For the velocity equation use the full dual
mass M = (m_left + m_right)/2 in the local acceleration. Outward
spherical mass flux F gives dMᵢ/dt = (Fᵢ₋₁ − Fᵢ₊₁)/2.
Reconstruct each F from the checkpoint with that solver's density
stencil. Subtract uᵢ (dMᵢ/dt)/Mᵢ from the momentum rate per mass.

For Run 106 step 290 the pressure term is +0.91923 against gravity
−1. Advection contributes −0.38004. The net momentum rate per mass
is −0.46081. Changing dual mass contributes +0.27729, leaving
−0.18352 for the velocity rate. Across steps 289–290 the
[observed change](changes.csv) gives −0.18101 against −0.18156
from endpoint rates. Use the mean endpoint weights on Δu/Δt and
divide both estimates by the mean gravity magnitude. Across all ten
intervals the largest absolute difference is 0.000773 of gravity.
Near balance this is substantial, about 34% of the measured velocity
rate at Run 106 step 166. The endpoint average uses rounded Explorer
forces and omits the intermediate implicit stages. It checks signs
and magnitudes without measuring the solver residual.

## Two smooth spherical tests

Use the actual radii and unit density. First evaluate inward u = H r
and divide the transport acceleration including changing mass by
−H²r. Separately evaluate the pressure gradient from exact shell
averages of P₀ − C r² and divide by 2 C r. Both continuum ratios are
one. [Geometry results](geometry.csv) give the local responses and
the ratio of moments through the same radius, 1.36367 × 10¹³ cm.
Run 101 supplies only its initial 137-shell grid.

| Grid and location | Velocity transport | Pressure |
|---|---:|---:|
| 101 first face | 1.33692 | 1.04011 |
| 101 logarithmic interior | 1.11164 | 0.95751 |
| 137 first face | 1.87500 | 0.77143 |
| 137 second face | 1.00519 | 1.08194 |
| 137 refined logarithmic interior | 1.02784 | 0.98901 |
| 137 face 72 at the spacing change | 1.14428 | 0.93298 |
| 101 integrated through face 36 | 1.11164 | 0.95751 |
| 137 integrated through face 72 | 1.05910 | 0.97396 |

Interior errors shrink by about four on bisection. The central
sphere and spacing change need separate checks. The first face
carries little weight in the integrated result. The edge still
contributes appreciably. The `without_edge` column excludes that
face from both sums while retaining the original interior weights.

In all twenty 101-shell endpoint states the relative spread in u/r
through face 37 is below 3.1 × 10⁻⁶. Dividing measured velocity
transport by the moment of −u²/r gives a ratio within 4.8 × 10⁻⁶
of the smooth-flow estimate weighted at those speeds. Both runs
share this spatial bias. The pressure test uses a prescribed
quadratic profile. Inferring the true pressure error in the cloud
or attributing the timing shift to one solver change needs further
controlled comparisons. No correction is applied to either run.

## Reproduction

Use the [parent run instructions](../README.md) through steps
291 and 290 respectively, plus step zero of [Run 101](../../inner/README.md).
The compressed lists pin checkpoint hashes. The nested grid check
requires shared faces and validates the inserted radii.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/infrared-recovery/cloud/nested/graded/dynamics
(cd "$d" && shasum -a 256 -c SHA256SUMS)
w=$(mktemp -d)
python3 -B -m unittest test_material_transport test_material_inventory test_cloud_momentum test_inner_density test_common_time
python3 -B test/check_graded_collapse.py "$RUN100" "$RUN106" "$w/check" --through 10
python3 -B test/check_graded_clock.py "$RUN100" "$RUN106" "$RUN101" "$w/check" "$w/clock"
cmp "$d/brackets.csv" "$w/check/brackets.csv"
for table in moments changes pace geometry
do
    cmp "$d/$table.csv" "$w/clock/$table.csv"
done
for rev in d8a19c71 471c4992
do
    xz -dc "$d/$rev.sha256.xz" | cmp - "$w/check/$rev.sha256"
done
```
