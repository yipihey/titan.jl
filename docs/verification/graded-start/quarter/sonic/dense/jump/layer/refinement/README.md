# Artificial heating still depends on the grid

Between log₁₀(ρ₁/m_H) = 22.1 and 22.6 in cgs, the medium and fine
grids differ by 4.0% in elapsed time and 14.7% in integrated viscous
heating, relative to the medium grid. At the upper crossing the fine
grid dissipates 19.2% less power in a 41.1% narrower region. Refinement
moves the centroid outward. The power difference grows late in the
interval. At 22.2 the medium and fine powers agree within 2%.

| Zones | Elapsed s | Heat erg | Final erg/s | Centroid R☉ | RMS width R☉ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 101 | 43113 | 1.251e42 | 5.958e37 | 0.690 | 0.147 |
| 137 | 33177 | 6.561e41 | 3.460e37 | 0.727 | 0.098 |
| 209 | 31850 | 5.599e41 | 2.794e37 | 0.759 | 0.058 |

The fixed band spans 0.237032 to 2.424958 R☉ on all grids. It includes
all artificial heating there, including smooth compression with shear.
This alone cannot identify a physical shock or determine how much
dissipation is necessary. The first cell volumes differ, so matching
by the explorer's central density also admits a phase offset.

## Same central volume and gas energy balance

The [common-volume comparison](common.csv) uses the volume-weighted
mean density inside 0.02316917 R☉, spanning 1, 2 and 4 central cells.
The 14.7% medium-to-fine heating difference persists. The integrated
gas internal energy changes agree to 1.03% across the whole band,
but appreciable local differences cancel in the sum.

All entries below are in 10⁴¹ erg, positive into the gas, from 22.1
to 22.6 on the common density scale.

| Zones | Pressure work | Viscous | Gravity correction | All local sources | Net transport | Stored change |
|---:|---:|---:|---:|---:|---:|---:|
| 101 | 146.85 | 12.51 | −24.78 | 136.46 | −55.24 | 81.01 |
| 137 | 120.35 | 6.59 | −5.67 | 121.81 | −40.26 | 81.54 |
| 209 | 116.30 | 5.62 | −1.48 | 120.73 | −38.35 | 82.37 |

The compatible gravity correction becomes less negative, offsetting
much of the drop in pressure and viscous work. This term reconciles
discrete gravitational binding energy transport and momentum work.
Its magnitude alone cannot measure the gravitational force error.
Between 0.515 and 0.666 R☉ the source integral falls from 27.91 to
23.86, while between 0.666 and 0.863 R☉ it rises from 19.19 to 22.26.
In the inner of these two bands the stored change even reverses sign
between 101 and 137 zones. Local convergence remains unresolved.

In the CSV, band numbers denote coarse shells, inner and outer are
in solar radii, and erg is the artificial viscous contribution.
Blank moments mean zero heating. The source column integrates the
specific-energy diagnostic total minus its advection term. Transport
uses signed mass flux times reconstructed specific internal energy at
the two boundaries, inner minus outer. Stored is the change in summed
shell mass times EOS internal energy, linearly interpolated at both
crossings. At 22.6, source plus transport minus stored is 0.157%,
0.0095% and 0.0077% of source. These endpoint comparisons include
time interpolation and quadrature errors. Only the [stage audit](../README.md)
uses the actual TR-BDF2 weights for step 689.

## Following enclosed gas mass

The [mass comparison](mass.csv) uses the same central sphere and time
interval as common.csv. Across 0.0018–0.0029 M☉ the fine grid deposits
13.9% less artificial heat than the medium grid, while the integral
of **all local sources rises by 4.3%**. The gravity correction changes
from −5.35 to −1.39 in units of 10⁴¹ erg. This difference exceeds the
drop in viscous heating. The dissipation is also redistributed toward
larger enclosed mass. A displacement in radius alone cannot explain
the differences.

| Enclosed gas mass (10⁻³ M☉) | Zones | Viscous | Pressure | Gravity correction | Local sources | Stored change |
|---|---:|---:|---:|---:|---:|---:|
| 1.8–2.4 | 137 | 3.17 | 30.20 | −2.76 | 30.71 | 30.15 |
| 1.8–2.4 | 209 | 2.09 | 28.17 | −0.59 | 29.77 | 29.72 |
| 2.4–2.9 | 137 | 3.35 | 9.61 | −2.59 | 10.74 | 11.30 |
| 2.4–2.9 | 209 | 3.52 | 10.55 | −0.79 | 13.46 | 13.53 |

Values are energies in 10⁴¹ erg. The table assumes uniform specific
rates and energy per cell. For each saved state intersect the cells
with fixed enclosed-mass intervals and integrate the overlap. Check
the difference of exported faces against the native shell mass,
allowing four rounding units per face for unit conversion and
subtraction. The selected range stays inside the radial sample on
all three meshes. The 0.0006 M☉ spacing is comparable to a broad
coarse shell near the layer. The outermost band stops at 0.0029 M☉
to retain coverage at the earliest snapshots.

For linear=1, reconstruct each specific quantity about the cell's
mass midpoint with the smaller adjacent slope when both agree in
sign and zero otherwise, including at the sampled edges. This
preserves whole-cell integrals. The combined viscous difference
is then 14.0%. Both projections use Eulerian averages. Neither
tracks individual molecules. Numerical mixing, unresolved gradients,
motion of band boundaries through cells and time quadrature can
all contribute to differences between source and stored. On the
coarsest grid the outer band's stored change shifts from 13.21 to
10.75 under reconstruction, so interpreting that band alone is risky.

## What drives the compatible gravity correction?

The [gravity comparison](gravity.csv) evaluates the signed gas power
from the [binding energy derivative](../../../../../../../gravity/README.md)
on the same endpoint states. The attribution depends on the choice
of reference density and length. Use the mean density of the two
shells weighted by volume and the distance between radial midpoints.

At one face let F be outward reconstructed mass flux, u outward
velocity, M half the sum of adjacent shell masses, g inward gravity
and D the jump in the derivative of binding energy with respect to
shell mass. Let L be half the separation of the two neighbouring
faces and H half the combined shell volume divided by face area.

```text
gas correction = M u g − F D
               = (M u − F H) g + F (H − L) g + F (g L − D)
                   density         geometry       potential
```

The first term vanishes for transport at the volume-weighted density,
the second for a constant-area mesh, and the third for a derivative
jump equal to point gravity times the midpoint spacing. The halo
contribution uses the analytic constant-density core throughout this
region. The mass-weighted split between adjacent shells follows Titan.
The largest sum of absolute shell discrepancies divided by the sum
of absolute native corrections is 1.06e−13 across all endpoints.

Integrated terms below are in 10⁴¹ erg. The mass interval spans
0.0018–0.0029 M☉ with piecewise constant projection. The radius
interval is the full fixed band above. Centered is a separate offline
estimate of the **whole correction** with density interpolated
linearly between adjacent radial midpoints at the same face velocity.

| Interval | Zones | Density | Geometry | Potential | Native sum | Centered |
|---|---:|---:|---:|---:|---:|---:|
| Radius | 101 | −7.118 | −13.516 | −4.145 | −24.779 | +18.587 |
| Radius | 137 | −1.788 | −2.940 | −0.940 | −5.668 | +3.818 |
| Radius | 209 | −0.530 | −0.720 | −0.229 | −1.480 | +0.910 |
| Mass | 101 | −8.836 | −6.470 | −3.638 | −18.943 | +12.661 |
| Mass | 137 | −2.978 | −1.492 | −0.881 | −5.350 | +2.939 |
| Mass | 209 | −0.816 | −0.362 | −0.208 | −1.386 | +0.693 |

Geometry accounts for 49% of the fine-grid correction at fixed radius.
The density contribution accounts for 59% at fixed mass. The native
mass-band correction removes 2.09% of gravitational momentum work on
the fine grid, down from 7.52% on the medium grid. The CSV momentum
column is the signed work −M u g, with mass_ marking the mass interval.
The centered calculation changes the sign on all grids. It holds the
trajectory fixed and does not test stability or accuracy of replacing
the limited upwind flux. No production equations or inputs changed.
The [analytic spheres](../../../../inflow/steady/README.md) isolate
the roles of face density and pressure support on smooth profiles.

## Measurement

[Matched data](matched.csv) give the lower step, fraction to the next
step and SHA-256 of both checkpoints. Interpolate each shell's power
linearly at the first upward crossing in each window, using linear
log density versus time. Weight radius by power, assuming uniform
power per radial length within each shell. Integrate power by trapezoids
using both clock parts. Taking every second endpoint and retaining the
last changes the final integral by at most 0.14%. This tests sampling
only. In the [stage audit](../README.md) over shells 51–64 of Run 108
step 689, summing factor times viscous gives 1.396219e40 erg versus
1.396294e40 erg for the endpoint trapezoid, a 0.0054% difference.

For these inputs cq1 = 0, cq2 = 1, cqvis = 4/3 and av_zone = 2.
An independent calculation from the face velocities, radii and density
agrees with the native powers to within 1.3e−15 in summed absolute
difference divided by total power at every saved endpoint.

## Reproduction

Follow the [jump audit](../../README.md) for the pinned solvers,
tables and zones.csv files. Set f, j and q to subdirectories 101,
137 and 209 of the profiles directory. Use fresh output directories
and one Julia and BLAS thread. Exclude Run 107 step 1071 from timing
comparisons because that worker yielded its CPU slot. The second
extraction including energy fluxes also interrupted step 1073.

```sh
julia --project="$srcF" -t1 --startup-file=no --compiled-modules=existing scripts/graded_wall_heat.jl "$LIT" "$F" "$rates/101" 635 673 11 19
julia --project="$srcJ" -t1 --startup-file=no --compiled-modules=existing scripts/graded_wall_heat.jl "$LIT" "$J" "$rates/137" 633 662 21 38
julia --project="$srcQ" -t1 --startup-file=no --compiled-modules=existing scripts/graded_wall_heat.jl "$LIT" "$Q" "$rates/209" 640 696 41 76
python3 -B scripts/graded_viscosity.py "$profiles" "$rates" > matched.csv
python3 -B scripts/graded_viscosity.py "$profiles" "$rates" --common > common.csv
python3 -B scripts/graded_viscosity.py "$profiles" "$rates" --mass > mass.csv
cmp "$F/boundary.toml" "$Q/boundary.toml"
cmp "$J/boundary.toml" "$Q/boundary.toml"
python3 -B scripts/graded_gravity.py "$profiles" "$rates" "$Q/boundary.toml" > gravity.csv
python3 -B -m unittest test.test_graded_gravity
python3 -B -m unittest test.test_graded_viscosity test.test_graded_wall_heat test.test_graded_layer test.test_graded_jump test.test_graded_surface
```
