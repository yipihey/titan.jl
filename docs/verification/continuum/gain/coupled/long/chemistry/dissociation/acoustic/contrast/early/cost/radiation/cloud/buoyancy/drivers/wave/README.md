# Can radiation follow a temperature fluctuation at face 83?

Consider the two shells exchanging convective heat in [Run 36](../../)
at steps 1–69. We need to know whether the equilibrium radiation term
used in [the parcel derivatives](../) represents energy that can follow
the local gas. Compare two forced, linear radiation problems on the
same saved states. Both predict a very small change relative to gas
enthalpy. Neither is a prescribed efficiency for moving parcels.

## What was measured

Perturb the temperature of one shell by ±h T at fixed volume, density,
composition, velocities and evolved fields. Use h = 2⁻¹² and 2⁻¹³.
The residual recomputes opacities, atomic populations and emission.
Take central differences with respect to ln T to second order. For
each group record the derivatives of ρ(η − c κ_E E) and the additional
line source Λ in the radiation energy row. These two derivatives sum
to Q. The separate nonlocal molecular cooling in the gas row is held
fixed. [Slopes](slopes.csv) use erg cm⁻³ s⁻¹ for sources and erg cm⁻³
for gas energy density and pressure. The [backgrounds](groups.csv)
include the actual E, the dimensionless Eddington factor, and the three
mass coefficients in cm² g⁻¹. The lte column is 4 aᵣ T⁴, shared by
all groups. Weight is the fraction of the Planck temperature derivative.

Locally approximate the medium as uniform. For a wave exp[i(kx + ωt)]
let L = 1/k be either the face mixing length or the distance between
the shell centres. These are inverse wavenumbers. The wavelength is
2πL. Compare the turnover frequency with √(g/r) from the [chemistry
study](../chemistry.csv). Set y = ωL/c, a = ρκ_E L, s = ρσ_s L,
b = ρχ_R L and S = QL/c. There is no fit to a measured heat flux.

* **Angular transport.** Use isotropic emission and coherent isotropic
  scattering with total extinction a+s. This uses the energy mean for
  true absorption throughout. With z = a+s+iy, J = ⟨1/(z+iμ)⟩ over
  μ from −1 to 1 and K = z(1−zJ), the energy and longitudinal stress
  amplitudes are (J,K) S/(1−sJ). This follows by integrating
  (z+iμ) I = S + s⟨I⟩ with I in energy density units. The stationary
  pure absorption limit gives the familiar a atan(1/a) energy response
  to an imposed Planck source, as in [Spiegel 1957](https://adsabs.harvard.edu/pdf/1957ApJ...126..202S#page=4).
* **Two moments.** Freeze Titan's Eddington factor f. Use the energy
  absorption and Rosseland transport means separately. Solving
  (a+iy) δE + i δF/c = S and (b+iy) δF/c + i f δE = 0 gives
  δE = S/[a+iy+f/(b+iy)] and δP = f δE. This local comparison omits
  curvature, advection, background flux gradients and perturbations of
  the angular closure. It is not a replay of the full radiation advance.

Only group 1 in shell 83 has negative net absorption, at steps 23–69.
Keep the sign. For the two moments the damping matrix has positive
trace a+b and determinant ab+f for every sampled mode. For angular
transport with gain, a+s remains positive and sπ/2 < 1. For any mode
with nonnegative growth, Re(z) ≥ a+s and Re(J) ≤ π/2 by the angular
integral. Hence 1−sJ cannot vanish. This check applies to these
wavenumbers with the sources held fixed. It does not establish the
stability of the coupled matter and radiation equations.

## Size of the radiation perturbation

The [results](summary.csv) divide the real and imaginary parts of
Σ(δE+δP) by the gas derivative d(ρe+p)/d ln T. Pressure compares
the real stress perturbation to dp/d ln T. Upper sums the magnitudes
of the energy and stress contributions for each source separately
before dividing by the gas derivative. This removes any dependence
on cancellation in the following maxima over time, length and
frequency at h = 2⁻¹³.

| Shell | Angular upper | Two moments upper | Equilibrium / gas at step 1 |
|---|---:|---:|---:|
| 83 | 4.382e−3 | 4.370e−3 | 6.385e5 |
| 84 | 1.194e−6 | 2.879e−11 | 4.32e5 |

The equilibrium column uses (4/3) 4 aᵣ T⁴ for the radiation derivative.
The planck column substitutes a times the Planck group derivative for
S and sums the magnitudes of the resulting group enthalpy responses
relative to that equilibrium derivative. It probes thermalization
independently of the much different actual emissivity derivatives.
At step 1 in shell 83 the lowest group has scattering and absorption
coefficients of 2.98e−5 and 7.36e−14 cm² g⁻¹. It accounts for nearly
the entire Planck derivative.

Halving h changes the in-phase response by at most 8.92e−5 of the
larger upper estimate. Changing frequency at the smaller h changes
it by at most 0.00415 on that scale. The two transport calculations
differ strongly for small signals in transparent gas. Fixed density
excludes expansion and composition changes. The mixing length here
even exceeds the local radius, so a uniform medium is a significant
idealization. These estimates test a premise of the equilibrium
derivative. They cannot specify a replacement isobaric heat flux.

## Reproduction

Use the original Run 36 checkout at 5f07fbd as SOLVER and a new OUT.
Run from the analysis tree with HERE set to this directory.

```sh
set -e
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_THREADS=1
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" \
    scripts/cloud_wave.jl "$RUN36" "$HERE/../../history/prefix.sha256" "$OUT" 69 83
python3 -B -m unittest discover -s test -p test_cloud_wave.py
python3 -B test/check_cloud_wave.py "$HERE/../.." "$OUT" > "$OUT/summary.csv"
for f in groups slopes summary; do cmp "$OUT/$f.csv" "$HERE/$f.csv"; done
```
