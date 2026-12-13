# Initial force balance on nested red grids

[Run 50](../time/README.md) uses 200 zones. Run 51 uses 399.
They have identical boundary data, time tolerance and input physics.
The first sphere includes the origin and has the same outer radius
of 0.03 R☉ in both. Each remaining logarithmic radius interval is
bisected. All coarse radii, enclosed masses and initial velocities at
those radii agree exactly. The saved gravitational accelerations agree
on all 199 shared interior faces. This comparison tests resolution
outside the first sphere. Central cell size requires a separate test.

| Initial quantity | Run 50 | Run 51 |
|---|---:|---:|
| Last complete plateau shell | 130 | 259 |
| Radius at its outer face (pc) | 0.00906715 | 0.00906715 |
| Next face (pc) | 0.0102972 | 0.00966264 |
| Density in the following shell (g/cm³) | 1.83781 × 10⁻¹⁸ | 1.84706 × 10⁻¹⁸ |
| Gravitational acceleration (cm/s²) | −1.48208 × 10⁻⁸ | −1.48208 × 10⁻⁸ |
| Pressure acceleration (cm/s²) | +3.49537 × 10⁻⁸ | +2.33651 × 10⁻⁸ |
| Net acceleration (cm/s²) | +1.90789 × 10⁻⁸ | +7.44691 × 10⁻⁹ |
| H₂ luminosity at the exterior (erg/s) | 2.52097 × 10³³ | 2.52674 × 10³³ |

The flat core ends at about 0.00924 pc. In both grids the adjacent
outer shell straddles this transition. Its average density is closer
to the plateau value of 1.85161 × 10⁻¹⁸ g/cm³ on the finer grid.
The temperatures on both sides are 254.138 K. The pressure acceleration
depends on this density difference and the mass assigned to the face.
At this face it drops by 33% on refinement. One coarse face farther
out at 0.0102972 pc it rises by 3%. These initial differences motivate
tracking the wave across the transition. They cannot establish a
converged wave amplitude.

[Face accelerations](nested.csv) are in cm/s². [Moments](regions.csv)
weight the acceleration by radius and mass, stopping at the indicated
radius and counting only the interior half of the final face mass.
They use the magnitude of the gravity moment as the denominator.
[Integrated powers](thermal.csv) include the outermost sphere. They
use Float32 frame diagnostics and geometric volumes. A shell's line
loss and the flux difference can differ due to storage precision.

## Reproduce

Use the [time refinement recipe](../time/README.md) for TIGHT. For
FINE repeat that same command in the original solver checkout with
--nz 399, --wall 5400 and a fresh output directory. Use the same
target clock. In the analysis checkout run the following checks.

```sh
set -eu
p="$PWD/docs/verification/red/density/space"
(cd "$FINE" && shasum -a 256 -c "$p/initial.sha256")
python3 -B scripts/compare_cloud_forces.py "$TIGHT" 0 "$FINE" 0 | cmp - "$p/nested.csv"
python3 -B scripts/compare_cloud_forces.py --regions "$TIGHT" 0 "$FINE" 0 | cmp - "$p/regions.csv"
python3 -B scripts/compare_cloud_forces.py --powers "$TIGHT" 0 "$FINE" 0 | cmp - "$p/thermal.csv"
```
