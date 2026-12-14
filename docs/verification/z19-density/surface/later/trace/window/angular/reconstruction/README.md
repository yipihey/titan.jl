# Can one stored ray mean resolve time dependence?

**Reconstructing the profile within each ray segment removes the
stationary drift and reduces the timestep sensitivity of the IR flux
in a coupled replay.** The two-segment fit performs best on the
smooth time-dependent benchmark under joint refinement. The simpler
one-segment method gives the smaller maximum flux change in the
coupled test. Neither trial resolves the separate group 5 residual.

These are numerical experiments with the existing infrared transfer
equation. The original Run 57 and the production solver are unchanged.
The [previous steady-field test](../README.md) identified a dependence
on timestep in a prescribed medium. Subtracting a global steady field
failed a dark-start positivity test. Here each segment retains its own
stored mean and the physical emissivity remains in the equation.

## Reconstruction

Use path coordinate u from 0 to 1 on each half chord of length L,
x = χL, y = L/(c Δt) for the implicit stage, Q = qL and
a = x+y. Define

```text
w(x) = (1-exp(-x))/x                     w(0) = 1
v(x) = (1-w(x))/x                        v(0) = 1/2
R(u) = A exp(-xu) + B (1-exp(-xu))/x
M    = A w(x) + B v(x)
```

M is the previous mean, supplied by the existing integrator.
R is its reconstructed spatial profile, with A its incident value.
For x = 0 use R = A + Bu. The new implicit equation is
dI/du + aI = Q + yR. Integrate it from the **current** upstream
intensity J. With K = exp(−x) w(y) the exact exit and mean satisfy

```text
exit = J exp(-a) + Q w(a) + y [A K + B (w(a)-K)/x]
mean = (J-exit+Q+yM)/a.
```

At x = 0 the coefficient of B in brackets is v(a). These identities
also give a direct shell energy check. The implementation uses
factored expressions for the differences, carries low words on
long-lived means and accumulates paired directional power at each
radius. Constant backgrounds can be subtracted from the stored
intensities provided the emissivity is reduced by χ times the
background. Bounds below apply to total intensities.

* **constant** uses the production sweep, R = M.
* **shape** takes B = Q if the inferred incident intensity A is
  nonnegative. Otherwise set A = 0 and B = M/v. For nonnegative M
  and Q this is the largest emission contribution allowed by the
  stored mean. It is exact for steady constant coefficients within
  a segment. There is no use of the neighbouring old segment.
* **fit** assumes an equal temporal derivative b on the two sides
  of a segment boundary. Set B = Q − Lb on each side and solve
  for b by matching the preceding exit to the current incident
  intensity. For the first segment use the constant exterior
  boundary. For the next pair use the preceding mean and
  coefficients again, avoiding propagation of a slope error down
  the ray. With H = (w − exp(−x))/(xw), H(0) = 1/2, the
  reconstructed exit is exp(−x) M/w + HB. For a nonnegative
  mean, constrain B to [−exp(−x)M/(wH), M/v]. This enforces the
  two endpoint inequalities and hence positivity throughout the
  monotone reconstructed segment. A bound can break interface
  matching. Restore Q − B analytically in the new formal integral.

Neither reconstruction requires additional checkpoint fields.
The positive-profile argument presupposes a physical old mean
and nonnegative total emissivity. The fictitious BDF history need
not satisfy those conditions. Nor does the argument guarantee
a positive TR endpoint after extrapolation. In particular, if the
old mean is negative the fit omits its infeasible bounds and the
integral still uses the zero-incident branch for negative inferred
incident intensity. No negative accepted state is repaired.

## Prescribed-source tests

On the unit sphere χ = 1 and c = 1. The stationary reference integrates
the exact continuum solution down each discrete ray at 256-bit
precision. This holds the angular quadrature fixed. It does not test
quadrature against a continuum of directions.

In [switching tests](sphere.csv) a source inside radius 1/2 stays
on, switches on from darkness or switches off from equilibrium.
The fixed-step table includes inadmissible results to expose
undershoots. At 128 shells with 16 steps to t = 1/4 the minimum
final-stage intensity over the switch-off steps reaches −3.25e−4
for constant, −2.88e−4 for shape and −2.89e−3 for fit.
These would fail the solver's physical endpoint test.

The [retry test](retry.csv) rejects a negative TR or BDF endpoint
and bisects the failed interval. This isolates the positivity rule
from the Newton controller. At 128 shells with 16 requested steps
each switch-off sequence needs 32 accepted steps. Constant and
shape each reject 16 BDF endpoints. Fit rejects 16 TR endpoints.
The shell balance metric sums absolute discrepancies between
stored energy changes and integrated sources minus net outward
power. Its denominator sums initial, final and emitted energies.

No change can reach r > 3/4 by the end. Normalize the absolute
volume integral of the discrepancy there by the exact energy
change, the emitting volume times 1 − exp(−1/4). For switch-off
compare with the stationary solution outside the front.

| 128 shells, 16 requested steps | Constant | Shape | Fit |
|---|---:|---:|---:|
| Switch-on error outside front | 1.30e−4 | 1.34e−4 | 2.26e−5 |
| Switch-off error outside front | 5.22e−4 | 2.52e−4 | 9.94e−5 |
| Switch-off absolute relative error in total change | 9.66e−4 | 2.17e−6 | 2.17e−6 |

For [smooth variation](transient.csv), q(t) = exp(λt) throughout
the sphere. Emission a distance s upstream occurred at t − s.
The exact answer is therefore the steady solution at χ + λ
multiplied by exp(λt), including the transparent limit at λ = −1.
Initialize with this solution at t = 0 and compare at t = 1. The
relative L1 shell energy error weights each absolute discrepancy
by volume and divides by the exact total. All three algorithms
use the same source quadrature and timestep sequence.

| 128 shells, 16 steps | Constant | Shape | Fit |
|---|---:|---:|---:|
| Rising energy error | 1.62e−3 | 1.34e−3 | 3.55e−5 |
| Decaying energy error | 5.09e−3 | 3.17e−3 | 7.88e−5 |

All three errors can increase at 64 steps on the same mesh. For
example the rising fit error reaches 1.03e−4. Shortening the
timestep alone cannot establish accuracy. At four steps on this
mesh the rising **edge** flux is more accurate with constant
than either trial. The fit assumption can also fail when the two
adjacent time derivatives differ sharply.

## Continuum and derivative checks

The [joint refinement](joint.csv) also checks the finite angular disk.
For impact parameter p the full path length is 2√(1−p²). Integrate
the exact radiance at t = 1 over 2πp dp. With k = 1 + λ the result is

```text
P = exp(λ) (π/k) [1 − (1 − (1+2k) exp(−2k))/(2k²)].
```

At k = 0 the result is exp(λ) times the sphere volume. At k > 0
the exact radiance is concave in path length. Using each annulus's
mean length overestimates the mean radiance. That quadrature bias
falls from +0.921% at eight shells to +0.0135% at 128 shells for
the rising source. The signed **total** edge error of fit relative
to the continuum is +1.46%, +0.255% and +0.0361% at 8/4, 32/16
and 128/64 shells/steps. The shell energy errors in the previous
table refer to the discrete disk. These two references answer
different questions.

The [derivative test](../../../../../../../../../test/check_ir_shape_derivative.jl)
integrates the profile independently in 256-bit arithmetic and
differences the result at ±2⁻⁶⁴. It checks a chord with two unequal
segments in each direction and three ways to split off a constant
background. The largest absolute directional discrepancy is below
2 × 10⁻¹⁶ for the tested direction. This checks a fixed choice of
branches and does not establish differentiability at a slope bound.

An early implementation of v differentiated (1−w)/x after first
resolving the numerator. At x = 10⁻¹⁸ the computed slope was
zero. Below x = 1/2, the split used by the original integration
coefficients, evaluate v directly with the 16 terms starting
1/2 − x/6 + x²/24. The alternating series bounds the omitted term
by (1/2)¹⁶/18! and its derivative by 16(1/2)¹⁵/18!. This recovers
the zero-depth limit and the derivative at 10⁻¹⁸. The high-precision
test covers eight nonzero depths through 10⁴.

## Frozen cloud

At checkpoint 259 hold the sources, extinction and velocity work
fixed. Repeat the [four sequences](../README.md) from a stationary
field and the saved angular history. Both the [one-segment](shape.csv)
and [two-segment](fit.csv) trials preserve the stationary flux at
face 33 and both adjacent energy densities to within 2.23 × 10⁻¹⁶
relative at every output. The [control](../frozen.csv) drifts by
up to 0.684%. Starting from the saved field, each trial's final
flux differs from steady by less than 1.03 × 10⁻⁷ relative on all
four sequences. This test isolates the formal lab-frame sweep and
omits the coupled moment update.

## Coupled Run 57 test

Use the same checkpoint 259 and advance exactly 3714.166128741825 s
for each trial. The gas, gravity, radiation groups, chemistry, opacity,
convection and H₂ line field all evolve here. The process-local change
is confined to the angular sweep, including in the Jacobian. The
solver retains its own angular redistribution and endpoint positivity
checks. Take one, two and four equal steps without replacing any
state between steps. The original one-step control must recover the
archived checkpoint exactly. The earlier single-interval and continuous
refinements used slightly different rounding in their time partitions.
The [continuous controls](../../README.md) match the durations here.

In the [summary](summary.csv) compare each method with its own
four-step result. For a profile, divide the largest absolute difference
by the largest absolute reference value across the mesh. Report that
location using the inside shell number. Face index 33 in Julia is the
outer face of shell 32. The separate signed `face_error` normalizes
by the comoving flux on that face alone. The four-step solution is a
comparison point with its own discretization error.

| Sweep | Face 33, 1 vs 4 | Peak flux change, 1 vs 4 | Peak flux change, 2 vs 4 | Shell with largest 1 vs 4 change |
|---|---:|---:|---:|---:|
| Constant | +0.1351% | 0.1291% | 0.0879% | 32 |
| Shape | −0.0133% | 0.0205% | 0.0169% | 30 |
| Fit | −0.0130% | 0.0261% | 0.0172% | 30 |

At the same timestep the central temperatures agree across methods
to within 7 × 10⁻¹⁶ relative, and integrated escaping H₂ energies
to within 5 × 10⁻¹¹. All three give 40099.90, 40101.44 and
40101.83 K as the interval is subdivided. The peak relative angular
and scalar energy discrepancy across the 21 steps stays below
3.62 × 10⁻⁹. The gross continuum residual on the single step remains
about 1.08 × 10⁴¹ erg for all three methods. Its magnitude grows
slightly going from two to four steps. The [group 5 midpoint
problem](../../../README.md) occurs outside the infrared sweep.

The six timed calls per method at two and four subdivisions total
129.94 s for constant, 130.17 s for shape and 133.22 s for fit.
Median allocated bytes per call are 310, 313 and 322 MB respectively.
These workloads had concurrent host activity and different iteration
counts. They exclude single-interval calls to avoid mixing compilation
with throughput. Peak process RSS including compilation was 6.31 GB
for [constant and shape](shape-run/cost.csv) and 6.53 GB for
[fit](fit-run/cost.csv). Each process used one thread.

The remaining sensitivity, especially from two to four substeps,
requires further spatial and temporal checks. Both trials start
from angular histories produced by the original method. This single
interval cannot establish long-term accuracy, restart equivalence
for a changed solver or the dilute convection response. Keep both
reconstructions experimental.

The [control and one-segment profiles](shape-run/fields.csv) and
[two-segment profiles](fit-run/fields.csv) use cgs units. Radius,
velocity, eddy speed and group 1 flux are on outer faces. The state
columns are temperature, density, fraction of hydrogen nuclei in H₂
and radiation energy densities for groups 1 and 5.
The [first](shape-run/intervals.csv) and [second](fit-run/intervals.csv)
interval tables retain both clock words, minimum total intensity
in 4πI/c units, integrated line escape and energy diagnostics in erg.
`gap` is the largest absolute difference between stored group 1
energy density and the ray moment including the background, divided
by that shell's energy density. The moment sums high words.
`absolute_erg` sums absolute radiation energy residuals across
groups, shells and stages before cancellation.

See the [commands, checks and provenance](reproduce.md).
