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

## Reproduction

Use Julia 1.12.6, the project Manifest and the [parent archive](../README.md).
Use a new output directory. The script checks checkpoint hashes and all
180 native rates against independent Python reconstruction. Exclude
Run 107 steps 1028–1030 from timing comparisons as a precaution because
the checks briefly borrowed that CPU slot.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
julia --project=. --startup-file=no --compiled-modules=existing -t1 test/test_spherical_inflow.jl
julia --project=. --startup-file=no --compiled-modules=existing -t1 scripts/spherical_inflow.jl > analytic.csv
data=docs/verification/graded-start/quarter/sonic/inflow
python3 -B scripts/spherical_replay.py julia "$F" "$J" "$Q" "$data" "$out"
python3 -B -m unittest test.test_spherical_replay test.test_graded_inflow_terms
```
