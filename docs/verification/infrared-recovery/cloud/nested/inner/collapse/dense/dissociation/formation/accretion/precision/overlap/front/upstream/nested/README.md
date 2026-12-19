# Upstream gravity work on two evolving grids

In the same volume upstream of the newly formed protostar, the magnitude
of the gravity correction fell from **520 to 66 L☉** on the finer mesh.
Applying the coarse formula to that same fine flow gives 286 L☉.
The numerical representation explains part of the difference. The gas
on the two trajectories also differs. The finer result is hotter and
less molecular.

This test concerns an earlier, less supersonic inflow than the
[three later minima](../inflow/README.md). The two runs started
independently at z = 19. No states were transferred between runs.

## Comparing the same volume

The diagnosed shock stayed at 0.862703 R☉ from steps 694–744 of Run 100
and 704–737 of Run 101 on its way out. We selected the third original
shell outside this face, from 1.446381 to 1.872809 R☉. This is shell 18
on the 101-shell mesh and shells 35 and 36 on the 137-shell mesh.
The [earlier aperture study](../../../../../../apertures/README.md)
explains why the phase cannot be identified by elapsed time alone.

Use all common enclosed gas masses inside 4.065611 R☉ while the shock
is at this radius. That sphere includes all 21 original shells used
to reconstruct the correction and check the two momentum faces.
The overlap runs from 0.0041009213 to 0.0041631050 M☉. The two runs
take different amounts of time to cross that interval. The table gives
time means from the saved endpoints.

| Quantity | Run 100 | Run 101 |
|---|---:|---:|
| Elapsed seconds | 9,323 | 8,473 |
| Temperature (K) | 4,310 | 4,666 |
| H nuclei in H₂ | 57.28% | 46.45% |
| Compression heating (L☉) | +284.3 | +478.9 |
| Gravity correction (L☉) | −519.9 | −66.0 |
| Kinetic advection and redistribution (L☉) | +144.1 | +7.8 |
| Artificial viscosity (L☉) | 0 | 0 |
| Gravity correction / compression | −1.83 | −0.138 |

The powers describe selected terms in the local gas energy equation.
Energy carried across the faces and radiation exchange also matter.
A negative correction removes gas energy to maintain compatibility
between potential energy and work on the staggered momentum grid.
Neither temperature difference nor molecular fraction difference
can be attributed to that term alone.

## Separating mesh effects

To test the spatial operator on a single solution, sum the child
masses and divide by the parent volume. Keep enclosed masses and
velocities on the common faces. Reconstruct the [gravity work](../../../../../../transport/work/README.md)
on these grouped cells at every saved time, with the same quadrature
and the same halo. This increases the magnitude by a factor of 4.34
on Run 101. The resulting −286.3 L☉ still differs from −519.9 L☉
on Run 100. Changes in the evolved profiles and phase matching enter
the latter comparison. Two grids alone do not establish the converged
temperature or an order of accuracy of the evolving shock.

[All 85 snapshots](profiles.csv) give mass-weighted temperature and
molecular fraction, summed powers in L☉, enclosed masses in M☉, the two
clock words in seconds and checkpoint digests. At each step the script
checks the reconstructed pressure against the independent Mach-number
estimate within Float32 rounding intervals. It checks both bounding
face accelerations and the common radii including the origin.

[Matched means](matched.csv) repeat the calculation using each of
the four original outer radii from face 18 to 21. For each radius
we verify strictly increasing mass, intersect the two sampled ranges
and cut the first and last segments by linear interpolation in time.
The means use trapezoids in time, with both clock words retained.
The shortest overlap lasts only 398–449 s. Across the four choices
the fine solution is 343–355 K hotter and the magnitude of its gravity
correction is 60–66 L☉ versus 509–520 L☉. This range tests the choice
of mass used to align the histories. It does not bound time or spatial
discretization errors.

## Reproduce

Use the verification checkout and the two managed histories as R100
and R101, with Python 3.11 or later and h5dump on the path. Only
committed histories through the selected intervals and their adjacent
shock diagnostics are required.

```sh
export PYTHONPATH=test:scripts
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/accretion/precision/overlap/front/upstream/nested
(cd "$d" && shasum -a 256 -c SHA256SUMS)
w=$(mktemp -d)
python3 -B -m unittest test_upstream_mesh test_aperture_history test_formation_work test_upstream_work
python3 -B test/check_upstream_mesh.py "$R100" "$R101" "$w/pair"
cmp "$w/pair/profiles.csv" "$d/profiles.csv"
cmp "$w/pair/matched.csv" "$d/matched.csv"
```
