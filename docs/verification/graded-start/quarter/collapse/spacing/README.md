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
with half-shell mass lumping. Test the newer limited formulation
independently before transferring these results.

```sh
python3 -B scripts/graded_spacing.py "$Q" docs/verification/graded-start/quarter/collapse/core.csv "$newdir"
python3 -B -m unittest discover -s test -p test_graded_spacing.py
```
