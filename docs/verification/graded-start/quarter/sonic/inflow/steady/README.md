# Can a steady flow appear to drain a shell?

Yes. The difference between flux errors at the two bounding faces
controls the spurious gain or loss. A constant bias in the mass flux
can also leave the shell mass unchanged. Test both observables.

## Manufactured spherical continuity test

On a dimensionless annulus prescribe u = ±1/(r²ρ) and exact volume
averages of density. The signed mass rate is ±4π everywhere. Each
profile has a simple primitive in x = r³, proportional to enclosed
volume. The test exercises Titan's face area and graded reconstruction
directly. Momentum, energy, boundaries and time integration are outside
this test. The singular power laws are evaluated only at positive radii.

| Case | Density | Primitive in x |
|---|---|---|
| Free fall | r^(−3/2) | 2√x |
| Constant speed | r⁻² | 3 x^(1/3) |
| Smooth front | 16/(1+r³)⁴ | −16/[3(1+x)³] |

The front has unit density and logarithmic slope −6 at r = 1. The
fine run's time-mean face densities fall by a factor of 5.35 between
parent faces 15 and 16, a secant slope of about −6.5 in log coordinates.
The manufactured profile tests comparable steepness without fitting
a shock. The ratio of these two radii defines one parent interval.
Divide that interval into n logarithmically equal shells. The
[analytic results](analytic.csv) give signed relative flux error at
unity, peak absolute relative error over two parent intervals on each
side, and net gain inside the next outward interval divided by 4π.
Positive gain means accumulation. Direction −1 is inflow.

| Native inward error | n = 1 | n = 2 | n = 4 |
|---|---:|---:|---:|
| Free fall at unity | −3.66% | −0.93% | −0.23% |
| Constant speed at unity | −5.37% | −1.38% | −0.35% |
| Front at unity | −27.50% | −7.38% | −1.75% |
| Front net gain | −10.15% | −4.58% | −1.33% |

The power laws are self-similar under logarithmic spacing, so their
gain vanishes to roundoff despite nonzero flux errors. On the front,
the native flux underestimates supply at the outer face more strongly.
The centroid variant uses the [spherical mean radius](../terms/README.md).
The quadratic variant solves for a polynomial matching the donor and its
two neighbours in volume average, using a coordinate centred on the
face in donor widths. At an extremum, boundary or overshoot it returns
the native estimate. This is an offline probe. Bounded face values
alone do not guarantee positive solutions after integration.

The finest pair checks order two for native and centroid, and order
three for quadratic. The regression tolerance of a quarter order
separates those orders while allowing finite-spacing corrections.
For power-law gain the absolute tolerance of 256 machine epsilons
allows subtraction of primitive values about 1/Δln r times the local
increment on the finest grid. On the coarse front the quadratic method
produces **+30.58%** gain. Its improved asymptotic accuracy does not
protect poorly resolved gradients.

## Frozen ABN02 profiles

The [replay](flux.csv) compares both methods using identical face
velocities and exact checkpoint densities. The two [time averages](means.csv)
use the original [density interval](../README.md) or the first 7000 s
after crossing 0.010 g cm⁻³, the longest whole thousand seconds common
to all three intervals. Fluxes are inward positive in M☉ per Julian
year. Times are seconds, radius is in R☉ and rho is central g cm⁻³.

| Run 108 relative to 107 | Native | Quadratic |
|---|---:|---:|
| 0.863 R☉, density interval | +11.2% | +5.9% |
| 0.863 R☉, first 7000 s | +11.4% | +6.2% |
| 1.117 R☉, density interval | −2.5% | −8.4% |

The shorter duration on Run 108 alone cannot explain the peak gap.
At the next radius the change of reconstruction increases disagreement.
The candidate has no production role. A physically evolving test would
also need consistent energy and species fluxes. The analytic errors are
not corrections to apply to a simulation.

## Pressure support and gravitational work

The [sphere tests](gravity.csv) compare the native upwind face,
linear interpolation between radial midpoints, the bounded quadratic
and the exact face value. Use a gas-only sphere with ρ = r^(−p) and
m = 4π r^(3−p)/(3−p). At r = 1, write g = G m(1). Up to a constant,
P = −g r^(2−2p)/(2−2p) solves dP/dr = −ρ G m(r)/r². Use exact
volume averages of pressure and density in each shell. Singular
profiles have finite enclosed mass and are sampled away from zero.
These are spatial operator tests. They do not evolve an EOS state.

For dual mass M, face area A and binding derivative jump D, report

```text
support     = A (P_left − P_right)/(M g) − 1
flux_error  = reconstructed face density − 1
correction  = A (reconstructed face density) D/(M g) − 1
```

Support measures the pressure force excess relative to gravity.
Correction is the [signed gas correction](../../dense/jump/layer/refinement/README.md)
divided by signed gravitational momentum work for an infinitesimal
velocity of either sign. Both powers vanish at rest. No velocity
perturbation enters the pressure calculation.

At Run 108 spacing (n = 4), inward results are percentages.

| p | Support | Native flux error | Centered flux error | Quadratic flux error | Correction with exact density |
|---|---:|---:|---:|---:|---:|
| 0 | −0.277 | 0 | 0 | 0 | +0.693 |
| 1.5 | −0.226 | −0.234 | +0.156 | +0.028 | +0.069 |
| 2 | −0.139 | −0.347 | +0.278 | +0.051 | 0 |

For p = 2 the nodal potential is constant and D = G M/r. Consequently
the correction equals the mass flux error for any of the four methods.
For p = 0 all methods give exact flux and a nonzero work mismatch.
The sign reversal seen with centered interpolation in the cloud can
therefore occur on a smooth profile. A smaller correction alone cannot
rank flux accuracy. At fixed shell states the same pressure deficit
remains with all methods. Under refinement the pressure error tends
to second order for all three spheres. The nonconstant profiles give
second-order flux accuracy for native and centered, third for quadratic,
in both directions. Production transport remains unchanged.

## Evolving mass, signed energy and composition together

The [transport experiment](transport.csv) prescribes velocity and
advects four conserved quantities using the same numerical mass flux.
On the smooth inward front at n = 4 the mass-coordinate fit cuts the
specific energy and fraction errors by factors of 4.8 and 5.1 compared
with native graded transport. Halving the nominal Courant number
changes these two errors by less than one part per million.

| Reconstruction | Specific energy error | Fraction error |
|---|---:|---:|
| Native graded | 1.479e−3 | 1.509e−4 |
| Volume quadratic for all fields | 7.042e−4 | 7.005e−5 |
| Volume density, mass-coordinate scalars | 3.058e−4 | 2.981e−5 |
| Same with upstream check | 3.058e−4 | 2.981e−5 |

Density is averaged over spherical volume. Specific internal energy
and passive fractions are averaged over mass. The mass-coordinate
fit integrates the same three-cell quadratic with unit weight in
cumulative mass. On both smooth profiles it gives third-order
convergence in these specific quantities in both directions. Fitting
them over volume or using the native reconstruction gives approximately
second order between n = 16 and 32.

**A moving contact exposes a failure.** The mass-coordinate fit stays
between the adjacent means at every face but permits intermediate
cell fractions outside [0,1] by up to 0.0197. Halving the nominal
Courant number leaves a violation of 0.00275 for inward flow at n = 4.
In the limited variant, reflect the fitted value about the donor
mean. If that reflection passes the upstream mean, fall back to
the existing graded reconstruction. This tests the opposite side
of a linear profile with the same donor mean. It never clips cell
values. The largest violation falls below 4e−15 on the sampled
contacts. This is an empirical check for two complementary fractions.
It cannot establish positivity or isotope balance for general networks.

### Exact solution and error definitions

Use the wind and front above with two analytic ghost shells at each
end. Omit the common factor 4π. With m the initial enclosed mass
relative to r = 1, z = m − direction × time labels transported
material. Smooth specific quantities are e = z + 0.2 z² − 0.25,
X = 0.4 + 0.1 z + 0.01 z² and 1 − X. At the wind contact X is
one for z < 0 and zero otherwise, with e = 1 − 2X. Integrate
these functions exactly over each initial mass interval for reference.

Use three-stage third-order SSP Runge–Kutta over half the parent
logarithmic width in dimensionless time. Choose equal steps no larger
than the specified Courant number times the shortest initial shell
crossing time. The CSV mass, energy and species errors sum absolute
cell errors in conserved amounts and divide by total reference mass.
Specific energy and fraction errors use reference-mass weighted mean
absolute differences. Defect compares net stored changes to integrated
boundary transport across all four quantities (maximum below 2e−15).
Closure is the final maximum departure of the two fractions' sum
from one. Excess tests bounds at every stage. No chemistry, EOS,
momentum, radiation or implicit solver is included. These explicit
tests leave production fluxes unchanged.

## Reproduction

Use Julia 1.12.6, the project Manifest and the [parent archive](../README.md).
Use a new output directory. The script checks checkpoint hashes and all
180 native rates against independent Python reconstruction. Exclude
Run 107 steps 1028–1030 from timing comparisons as a precaution because
the checks briefly borrowed that CPU slot.
The gravity checks also borrowed time during steps 1080 and 1081.
The transport checks borrowed time during steps 1083 and 1084.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
julia --project=. --startup-file=no --compiled-modules=existing -t1 test/test_spherical_inflow.jl
julia --project=. --startup-file=no --compiled-modules=existing -t1 scripts/spherical_inflow.jl > analytic.csv
julia --project=. --startup-file=no --compiled-modules=existing -t1 scripts/spherical_inflow.jl gravity > gravity.csv
julia --project=. --startup-file=no --compiled-modules=existing -t1 test/test_spherical_transport.jl
julia --project=. --startup-file=no --compiled-modules=existing -t1 scripts/spherical_transport.jl > transport.csv
data=docs/verification/graded-start/quarter/sonic/inflow
python3 -B scripts/spherical_replay.py julia "$F" "$J" "$Q" "$data" "$out"
python3 -B -m unittest test.test_spherical_replay test.test_graded_inflow_terms
```
