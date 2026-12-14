# A common energy flux for time-dependent infrared transfer

These results are pinned to `53d1a8d1`. Run the instructions below
from that revision. The [weighted solver](../ir-weighted/README.md)
uses a different angular redistribution in later experiments.

Experimental continuation of [the momentum trial](../ir-momentum/README.md).
No change to the opacity, input profile, boundary, timestep tolerances,
rejection policy or non-transient equations. The trial addresses one
discrete inconsistency. Pressure accuracy and physical energy closure
require separate tests.

## Discrete equations

Let J be the spherical volume and direction average of 4πI/c, K its
radial pressure moment, V the shell volume and h = c θ Δt. Use
deviations from the same time-independent isotropic bath. In the
backward Euler equation for a half chord the time and extinction
terms contribute (χ + 1/h) times its stored mean. Here χ is per cm.
The shell mean of streaming is the outer minus inner luminosity
divided by cV. The existing ray solution uses luminosities Lᵣ.
The gas solver transports L, including advection and radiation work.

Retain the directional deviations of the ray streaming term from
its shell average. Use the finite-volume divergence of L for the
average. This changes all half-chord means in a shell by

```
δ = [(Lᵣ − L)outer − (Lᵣ − L)inner] / [c V (χ + 1/h)].
```

This is a split discretization of the streaming operator. No
energy source is added. In particular, the shift uses face powers
and extinction independently of the discrepancy measured in stored
energy. It cancels from pairwise intensity differences and K − J/3.
During each nonlinear iteration the pressure uses the current energy
unknown E through f = 1/3 + (Kᵣ − Jᵣ/3)/E. Newton products include
the dependence on E and the angular solution. Explicit half-chord
means are needed for history and diagnostics only. The shift precedes
midpoint extrapolation and BDF history construction. The positivity
check on actual endpoints remains active. A rejected proposal may
still contain negative intensities. There is no positivity guarantee
for a general change in face flux.

At a converged stage the stored mean and E should agree up to the
linear propagation of any incoming discrepancy and the residual of
the scalar energy equation. The shift does not set either of those
terms to zero. The angular dependence of the streaming operator is
still approximate. The formal outgoing angular distribution alone
does not determine the transported flux on opaque faces.

## Tests on a prescribed medium

[The sphere test](../../../scripts/ir_sphere.jl) solves the assembled
radiation rows with zero velocity and constant grey absorption. Fix
the duration at R/c and start with an isotropic bath. Eliminate E by
the analytic discrete energy row. A three-colour centred difference
Jacobian solves the remaining tridiagonal flux equations. The
perturbation ε^(1/3)/n balances second-order differencing with
roundoff and compensates for the factor n in the discrete divergence.
The iteration aims for 1e−13 in dimensionless rows and stops after
ten iterations. Always inspect the actual residuals in the tables.

Independently integrate the formal solution of the time-discrete
equation along straight rays to r = R/2, then integrate over direction.
In units of R, τ is the total absorption depth and τ + 1 includes
implicit storage. The source above the bath is 1 − (r/R)² in bath
units. Its exact shell averages determine the gas temperature. The
reference integral uses the continuous source. Comparing 32 and 64
angular quadrature nodes checks the angular integration. This tests
spatial error at fixed time discretization.

| Total depth | Shells | Default relative flux error | Momentum throughout |
|---:|---:|---:|---:|
| 0.08 | 128 | +0.0054% | −0.0040% |
| 4 | 128 | +0.0452% | −0.0309% |
| 16 | 128 | +0.431% | −0.0294% |
| 64 | 128 | +4.381% | −0.0272% |
| 512 | 128 | −0.0147% | −0.0147% |

Across the 35 [default cases](sphere-default.csv) the largest storage
error fell from 0.01234 of bath energy on the [parent branch](sphere-control.csv)
to 1.79e−15. The flux error remains nonmonotone. At total depth 64
the default error grows from −0.095% on 64 shells to +4.38% on 128,
then decreases to +1.52% on 256 and +0.391% on 512
([refinement](sphere-refine.csv)). The largest excursion occurs in
the transition to the ray constraint. The [momentum control](sphere-moment.csv)
uses the existing flux_tie_hi = 0 option on this one-group fixture.

## Coupled impulse

The [moving sphere](transition.csv) repeats the same 15 coupled
cases as the parent. Peak absolute discrepancy over all 45 endpoints
is 1.69e−15 of the incident bath. All 15 checkpoint continuations
reproduce their second step exactly. Accepted times can differ across
grids. These data do not establish convergence of the gas response.

## Failure with concentrated emission

The [compact source](core.csv) has excess blackbody energy of 1 or
100 bath units inside R/4 and zero outside. The discontinuity is
always on a face. Only rays in the cone intersecting the source
contribute to the reference flux at R/2. The formal integral includes
the attenuation on the remaining path through the dark envelope.
This is still a prescribed gas test with one backward Euler stage.

The isotropic change in streaming can subtract intensity from
directions with too little light. Ten of 60 solutions of the
radiation rows have negative half-chord means (four default, six
momentum throughout). At depth 16 and brightness 100 on 32 shells
the default flux error is just +0.059%, yet the minimum intensity
is −0.889 bath units. This precludes using the trial for production.
The coupled acceptance check would reject a negative endpoint.
No negative intensity was clipped in these tests.

In a [separate offline control](shape.csv) distribute the same
streaming change with angular weight Iᵣ/Jᵣ using total intensity,
including the bath. The angular average of this weight is one and
K/J is invariant. This permits using the parent solver's pressure
equation for this one-stage problem. Independently compute the shift
from face powers and verify K/J after integration. All 60 cases
retain positive means (minimum 0.455 bath units). On the same bright
32-shell test the minimum becomes 0.925 and flux error +0.082%.
Coarse-grid flux errors remain significant. At depth 16 and brightness
100 the 8-shell error is +8.99%. This control requires a positive
angular mean. Subsequent stages, extrapolation, strongly anisotropic
incident radiation and moving media still need tests. It is an
offline comparison, with no adjustment to any accepted state.

## Repeated angular history and arrival time

The [static front experiment](../../../scripts/ir_front.jl) carries
the intensity-weighted streaming control through 4, 8 and 16 backward
Euler steps up to one light crossing time. It uses the bright core,
the default flux transition and total depths 4 and 16. Only the
radiation subsystem evolves. This is a time integration benchmark
for backward Euler. The cloud's TR-BDF2 stages have a different
temporal response.

In units of R and R/c, take λ equal steps per unit time. At distance
s the exact continuous solution only receives radiation emitted after
turn-on when t ≥ s. Replacing the time derivative by backward Euler
adds λ to the extinction and λ times the previous intensity to the
source. Convolving the resulting exponential kernel k times introduces
the factor (λs)ᵏ/k!. Thus, at step m, multiply the stationary integrand
by exp(−λs) times the sum of those factors for 0 ≤ k < m. Integrate
in path length and direction, splitting the cone at the advancing
physical front. This gives separate spatially continuous references
for the [discrete clock and physical clock](front.csv). The largest
absolute change on doubling the quadrature order from 16 to 32 is
2.11e−15 in flux units.

At total depth 16 the error in flux at R/2 after one crossing,
relative to the exact **time-discrete** reference, is

| Shells | 4 steps | 8 steps | 16 steps |
|---:|---:|---:|---:|
| 32 | +1.933% | +4.048% | +8.365% |
| 64 | +0.579% | +1.360% | +2.858% |
| 128 | +0.140% | +0.332% | +0.699% |
| 256 | +0.033% | +0.079% | +0.166% |

The solver must resolve space and time together. At t = 1/4 the
physical flux at R/2 is still zero. Even with space resolved exactly
the backward Euler flux is already 0.01571 for four steps per crossing
and 0.01372 for sixteen, compared with the stationary value 0.05979.
On 256 shells and sixteen steps the final flux of 0.059827 is close
to the continuous value partly because the spatial and time errors
have opposite signs. All 280 saved states retain positive half-chord
means. The largest angular storage error is 3.56e−13 of the bath.
These tests do not establish a timestep policy for the cloud.

## Reproduction

Use Julia 1.12.6 with the same manifest in this tree and a separate
checkout PARENT of `f11b6ccc`. Use one thread for Julia, BLAS and
Accelerate. Use the test configuration below to reproduce the CSVs.
The columns flux and reference are normalized by c times the bath
energy density. Relative error is flux/reference − 1. The flux row
is in bath units after division by area (the boundary uses flux/c).
The energy row is multiplied by the duration and divided by volume
and bath energy density. The gap and minimum intensity use bath units.

```sh
set -eu
b=docs/verification/ir-projection
tmp=$(mktemp -d)
run_ir() {
  project=$1
  shift
  julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$project" "$@"
}
for mode in default moment refine core
do
  run_ir . scripts/ir_sphere.jl "$mode" > "$tmp/$mode.csv"
done
for mode in default moment refine
do
  cmp "$tmp/$mode.csv" "$b/sphere-$mode.csv"
done
cmp "$tmp/core.csv" "$b/core.csv"
run_ir "$PARENT" scripts/ir_sphere.jl shape > "$tmp/shape.csv"
cmp "$tmp/shape.csv" "$b/shape.csv"
run_ir "$PARENT" scripts/ir_front.jl > "$tmp/front.csv"
cmp "$tmp/front.csv" "$b/front.csv"
run_ir "$PARENT" scripts/ir_sphere.jl > "$tmp/parent.csv"
cmp "$tmp/parent.csv" "$b/sphere-control.csv"
run_ir . scripts/ir_transition.jl > "$tmp/transition.csv"
cmp "$tmp/transition.csv" "$b/transition.csv"
run_ir . test/test_ir_projection.jl
run_ir . test/test_opaque_ir.jl
```
