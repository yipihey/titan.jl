# Thin continuum transport in a background radiation field

The formal solution removes the isotropic boundary intensity from the
source before its sweep. It then restores the background in the angular
mean J and second moment K. The net flux moment H receives no contribution
from a static isotropic field. The returned factor h = H/J therefore
multiplies the **total** radiation energy when setting the thin flux.
This concerns the interior flux tie. The outer boundary condition uses
a separate outgoing hemisphere ratio.

## Static sphere

For constant source S and incident intensity 1 in a unit sphere, the
intensity along a ray is 1 + (S − 1)(1 − exp(−τ d)), where the upstream
distance d equals rμ + √(1 − r² + r²μ²). Integrate independently over
μ from −1 to 1. At r = 0.5 and radial optical depth τ = 0.01 the results
are as follows. H is the first angular moment in units of incident
intensity. The numerical columns use 256 shells and identical adjacent
energies derived from the independent J.

| S | Reference H | Earlier h(J−1) | Total hJ |
|---:|---:|---:|---:|
| 0.5 | −8.25472e−4 | +3.76385e−6 | −8.25815e−4 |
| 2 | +1.65094e−3 | +1.48523e−5 | +1.65163e−3 |

With total energy the relative errors decrease from 0.87% at 32 shells
to 0.042% at 256 shells. The test checks both directions through the
assembled residual at 128 shells. It also checks uneven cell energies
at zero h. The earlier split used √(h² + 10⁻¹²), giving a spurious
5e−7 c (E_left − E_right) even at zero h. The directional form chooses
the upwind cell from the sign of h. At zero the flux vanishes and the
one-sided derivative uses the left state. A change of direction with
unequal energies is a kink. Check nonlinear convergence on real runs.

## Moving transparent bath

The [grey diagnostic](grey-static.csv) evaluates radiation rows on a
prescribed flow. The gas need not solve a stationary continuity equation.
Use a fixed Eulerian sphere at the temperature of the background,
constant density and grey absorption, and u proportional to r. Make
the sphere transparent by reducing the radial optical depth. Take
the lab-frame intensity to be isotropic. To first order in u/c the
comoving flux of this field is −u(E + P) = −4uE/3, from
[Krumholz, Klein and McKee, equation 32](https://arxiv.org/pdf/astro-ph/0611003#page=5).
Energy changes only at second order. The two diagnostic inputs are
zero flux and the transformed flux.

The energy ratio divides the sum of radiation energy rows by
4πR²(4/3)u(R)E. The last columns measure flux residuals relative to the
local transformed flux after undoing the interior area and c scaling.
For zero flux the ratio is 1 with both flux residuals zero. For the
transformed flux the energy ratio approaches zero with decreasing optical
depth, while both flux residuals have magnitude 1. This persists at 8
and 32 shells. These baseline measurements use revision 22abffc.
The static normalization fix alone cannot resolve the moving-bath limit
because h vanishes in this equilibrium. The moving case requires a
separate check before using a collapse time as a scientific result.

```sh
julia --startup-file=no --compiled-modules=existing -t1 -O0 --project=. test/test_thin_flux.jl
julia --startup-file=no --compiled-modules=existing -t1 -O0 --project=. scripts/background_balance.jl
```
