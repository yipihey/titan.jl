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
comparisons because that worker yielded its CPU slot.

```sh
julia --project="$srcF" -t1 --startup-file=no --compiled-modules=existing scripts/graded_wall_heat.jl "$LIT" "$F" "$rates/101" 635 673 11 19
julia --project="$srcJ" -t1 --startup-file=no --compiled-modules=existing scripts/graded_wall_heat.jl "$LIT" "$J" "$rates/137" 633 662 21 38
julia --project="$srcQ" -t1 --startup-file=no --compiled-modules=existing scripts/graded_wall_heat.jl "$LIT" "$Q" "$rates/209" 640 696 41 76
python3 -B scripts/graded_viscosity.py "$profiles" "$rates" > matched.csv
python3 -B -m unittest test.test_graded_viscosity test.test_graded_wall_heat test.test_graded_layer test.test_graded_jump test.test_graded_surface
```
