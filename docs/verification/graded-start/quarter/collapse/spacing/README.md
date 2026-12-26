# Why a smoother grid does not resolve the first-face bias

[Run 108](measured.csv) supplies the first six interior faces at both ends
of each [density bracket](../README.md). The first four shells have equal
radial widths. The next two have equal logarithmic widths. The reconstruction
uses the pinned solver's harmonic velocity slope and checks the saved
momentum advection on all 60 samples. No run was restarted with a new grid.

At step 549, the range of u/r divided by its magnitude at face six is
8.63e−6 or less. The analogous spread of the Eulerian velocity rate
divided by radius is below 5.64e−5. Both indicate nearly homologous
central motion despite a wide variation in individual terms.

| Face | Pressure / inward gravity | Transport / (−u²/r) | Inferred pressure / inward gravity |
|---:|---:|---:|---:|
| 1 | 1.13732 | 1.87498 | 0.88665 |
| 2 | 0.96379 | 1.26923 | 0.88666 |
| 3 | 0.92247 | 1.12498 | 0.88666 |
| 4 | 0.87322 | 0.95305 | 0.88667 |
| 5 | 0.88866 | 1.00695 | 0.88667 |
| 6 | 0.88866 | 1.00695 | 0.88667 |

Transport includes the changing dual mass. The inferred pressure force
adds measured transport minus the homologous value to the saved pressure
force, holding the velocity rate and all other forces fixed. This is a
budget identity conditional on linear flow. It shows how closely the
pressure variation compensates for discrete transport. It cannot measure
the true continuum pressure or predict a rerun with altered transport.
No such correction should be applied to the evolved state. Units are cgs.

## Geometry screen

The [spacing table](spacing.csv) uses the uniform-density manufactured
profiles and definitions of A and B from the [force audit](../README.md).
Keeping all logarithmic faces, the nearest integer to R/Δr_outer is 15.
This would take 220 shells with 15 equal radial cells and the same
35 quartered logarithmic parents. The table includes the neighboring
integer choices. These are analytic evaluations only.

| Core cells | Width ratio across join | A at join | B at join | B just inside | B just outside |
|---:|---:|---:|---:|---:|---:|
| 4 | 0.26690 | 1.05362 | 0.95306 | 1.12500 | 1.00696 |
| 15 | 1.00088 | 0.99850 | 1.00521 | 1.00594 | 1.00696 |

For uniform radial spacing the transport ratio at interior face j is
1 + 7/(6j² + 2). The error at fixed j persists as the cell size falls,
although its absolute acceleration decreases with radius for a fixed
velocity gradient. In particular B stays at 1.875 on the first face.
Even allowing arbitrary positive spacing, the next radius divided by
the first is y > 1 and B = 3(y − 1 + y⁻²)/2 there. Its minimum at
y = ∛2 is about 1.335. The origin remains at zero in this derivation.

Matching widths improves the join without moving a large error into
its immediate neighbors. The first face needs a separate consistency
study of the momentum operator, associated energy flux and kinetic
energy accounting. The bounds apply to the original harmonic slope
with half-shell mass lumping.

## Direct residual test with the new kinetic energy limiter

`test/test_central_transport.jl` runs the Julia residual with uniform
ideal gas at 1000 K and 1 g/cm³, zero gravity and viscosity, and closed
walls. Face velocity is ±0.01 r per second except at the outer wall.
The core extends to 10⁹ cm and five log shells use the first Run 108
radius ratio. The outer turn to zero is outside the reported stencils.
These manufactured states are separate from the checkpoint measurements.

| Direction | Core cells | B at first face | B just inside join | B at join | B just outside |
|---|---:|---:|---:|---:|---:|
| In | 4 | 1.87500 | 1.22518 | 0.87005 | 1.00696 |
| Out | 4 | 1.40625 | 1.04464 | 1.08994 | 0.96397 |
| In | 15 | 1.87500 | 1.00594 | 1.00521 | 1.00696 |
| Out | 15 | 1.40625 | 1.00212 | 1.00162 | 0.98533 |

For inflow the new limiter increases the magnitude of the four-cell
join error from 4.69% to 13.00%. Matching widths still helps there.
The first-face bias persists. The test records the existing behavior
so that a deliberate change will require independent verification.

The gas residual at twice the velocity minus twice the original
residual plus the stationary residual isolates six times the cubic
kinetic term in this flow. The sum equals the discrete kinetic energy
rate Σ(u d(Mu)/dt − u² dM/dt / 2) within 64 machine epsilons times
the sum of absolute face contributions. The sign is negative for
these closed profiles. The gas gains the lost kinetic energy.

In particular, the innermost shell receives approximately |F|u²/8
in both directions, where F is the mass flow rate at its outer face.
For fixed uniform density and velocity gradient this scales as radius
to the fifth power, or radius squared per gram. A closed global
energy ledger therefore does not rule out local numerical heating.
This is an instantaneous discrete test. It does not measure accumulated
heating in the evolving cloud. The [Run 108 energy audit](../heating/README.md)
estimates the contribution in the original solver.

```sh
python3 -B scripts/graded_spacing.py "$Q" docs/verification/graded-start/quarter/collapse/core.csv "$newdir"
python3 -B -m unittest discover -s test -p test_graded_spacing.py
julia -t1 --startup-file=no --project=. test/test_central_transport.jl
```
