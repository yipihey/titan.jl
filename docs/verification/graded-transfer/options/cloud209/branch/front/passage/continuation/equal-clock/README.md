# Equal-clock comparison of Runs 110 and 111

Both solutions advanced 72,462.8640844 s from [checkpoint 954](../README.md)
to the exact clock (136594465467000, 0) s. The trial changes only
dterr_rtol. It remains experimental.

| Quantity | Run 110 | Run 111 |
|---|---:|---:|
| Curvature tolerance | 0.0003125 | 0.00125 |
| Endpoint step | 1092 | 1026 |
| Accepted steps | 138 | 72 |
| Solver time (s) | 9911 | 5408 |
| Wall seconds per step | 71.8 | 75.1 |
| Newton iterations | 1459 | 776 |
| H₂ transfers | 568 | 299 |
| Allocations (GB total) | 130.0 | 82.6 |
| Peak process RSS (GB) | 3.62 | 3.61 |

The 45.4% reduction in solver time comes from fewer solves. The
[work comparison](work.csv) includes the entire interval, rejections,
in-step compilation and the short pause at step 963. Run 110 resumed
at 999 and Run 111 at 984. Run 111 also had a cold start at 954.
The timers exclude time between workers, process startup and output
outside the timed advance. The runs shared the laptop. Allocations are
cumulative traffic through the allocator, with less than 0.22% of solver
time spent in garbage collection in either run.

The [endpoint diagnostics](diagnostics.csv) put the shock at the same
grid face, 1.35591 solar radii. Central temperatures differ by 18.46 K.
The largest fractional density difference is 0.455% in shell 58 and
the largest fractional temperature difference is 0.130% in shell 56.
The largest velocity difference is 0.0858 km/s at face 56 (outer face
of shell 55), about 8% of the local Run 110 inflow. This is inside
the hydrostatic boundary at face 60. The maximum absolute H₂
abundance difference is 7.38e−5 in shell 69. The integrated escaping
H₂ energies agree to 1e−13 relative, which does not establish local
convergence. See the [tighter replay](tight/README.md) for a third resolution
and an independent test of the infrared flux.

[Profiles](profiles.csv) give shell density (high word, g/cm³),
temperature (K), H₂ abundance, outer radius (cm) and outer face
velocities u and w (cm/s). [State norms](state.csv) use Run 111
as the coarse reference and Run 110 as its refinement, including
density and radiation low words. Fractional differences use the
coarse denominator. See compare_cloud_states.py for array indexing.

## Reproduction

Use the original run roots and the two included observer logs.
The script checks the logs against the solver ledgers and provenance,
recomputes H₂ stage quadrature and reads the endpoint checkpoints.
Use fresh output directories.

```sh
d=docs/verification/graded-transfer/options/cloud209/branch/front/passage/continuation/equal-clock
python3 -B scripts/cloud_prefix.py "$run111" 1026 "$prefix" --parent "$run110" --trial-rtol 0.00125 --extend
PYTHONPATH=scripts python3 -B "$d/compare.py" "$run110" "$run111" "$d/observer110.csv" "$d/observer111.csv" "$out"
```
