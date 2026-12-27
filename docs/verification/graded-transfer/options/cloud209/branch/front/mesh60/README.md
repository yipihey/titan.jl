# Can 60 zones follow the ABN02 collapse?

The [104-zone control](thermal/README.md) preserves every outer
face and isolates the effect of removing the inner subdivisions.
It also checks HD and H₂ cooling during the cold phase.

The speed benefit is substantial. The current moving mesh misses much
of the molecular column in an offline test. None of these tests change
Run 110 or evolve the complete coupled equations on moving faces.

The [nested refinement trial](refine/README.md) follows the 104-zone control
through a single split to 209 zones and compares profiles at matched density.

## Measured fixed-grid cost

The [first ten accepted steps](startup.csv) from z = 19 have matching
clocks, configuration hashes and H₂ stage quadrature checks. The 60-
and 100-zone grids use four equal shells at the origin and logarithmic
spacing outside. The 209-zone grid also subdivides the first 35
logarithmic shells into quarters. These are different spatial
discretizations of the same inputs. The initialized central densities
differ. Treat the measured ratio as specific to this startup window.

| Zones | Wall seconds for steps 2–10 | Relative speed | H₂ escape relative to 209 |
| ---: | ---: | ---: | ---: |
| 209 | 162.99 | 1 | 1 |
| 100 | 41.79 | 3.90 | 0.9942 |
| 60 | 18.66 | 8.74 | 0.9758 |

The [timings](timing.csv) omit the first step to reduce compilation bias.
Each window spans 224660156.25 simulated seconds, 64 Newton iterations
and 27 H₂ transfers on one CPU. Another independent worker ran on the
other core. The experiments ran sequentially in order 60, 209, 100.

## Collapse at matched central densities

Use the initial central gas free-fall time as a common dynamical unit,
following the convention in ABN02.jl. Evaluate
`t_ff,0 = sqrt(3π/(32 G ρ_c,0))` on the 209-zone reference. This is
a normalization for the gas, without adding halo density to the
denominator. The simulated gravity still includes the halo. Each
grid's own clock is shown for scale. Using different denominators for
the two times before subtraction would mix initial sampling effects
into the measured phase shift.

| Zones | Initial gas density (g cm⁻³) | Own initial free-fall time (Myr) | Time to 10²² in reference units | Shift in reference units |
| ---: | ---: | ---: | ---: | ---: |
| 209 | 3.4081e-21 | 1.14025 | 3.79603 | 0 |
| 100 | 3.5049e-21 | 1.12439 | 3.79788 | +0.00185 |
| 60 | 3.4925e-21 | 1.12638 | 3.83262 | +0.03659 |

The [crossings](crossings.csv) use the first upward crossing of each
integer log₁₀(ρ_c/m_H), with ρ_c/m_H in cm⁻³. This density proxy
includes helium mass. Interpolate time, central temperature and
central H₂ fraction linearly in log density. The bounds on each
shift span both saved time brackets. These bounds exclude spatial
and integration errors.

| ρ_c/m_H | Temperature in K (209 / 100 / 60) | H₂ fraction (209 / 100 / 60) |
| ---: | ---: | ---: |
| 10⁸ | 401 / 345 / 146 | 0.00302 / 0.00358 / 0.01004 |
| 10¹² | 1226 / 1216 / 1124 | 0.903 / 0.905 / 0.922 |
| 10²⁰ | 5672 / 5601 / 5217 | 0.334 / 0.353 / 0.467 |
| 10²² | 27548 / 26967 / 23502 | 0.0495 / 0.0532 / 0.0810 |

At 10⁸ the 60-zone crossing occurs only 0.00255 reference units
early, even with a large thermal difference. The 100-zone calculation
reduces the discrepancy but still differs in temperature by 14%.
These are fixed grids. The 209-zone reference is Run 108, parent of
Run 110, with secant iteration on revision 682e39d6. The two smaller
runs use f441d875 with midpoint prediction. They share the same line
closure tolerance. The density comparison therefore includes a solver
revision difference. The startup timings above use the same revision
on every grid. Neither comparison establishes spatial convergence.

## Tracking the later shock

[Replay](track.jl) uses every original Run 110 checkpoint from step
681 through 2631. At each saved state project the resolved density and
molecular fraction by spherical overlap, temperature by mass and
radiation energy density by volume. The temperature average is a monitor
input, not an energy-conserving remap. Check gas and molecular mass
at relative roundoff allowance 1e-12. Advance the original adaptive
mesh monitor once per accepted step with these projected values.
Its displacement per step is independent of dt because the relaxation
time is five steps. No hydrodynamic state is advanced. This experiment
continually supplies information a coarse simulation would have lost.

The [six diagnostic samples](track.csv) compare the radial sum of
density times H₂ fraction times shell width with the reference. This
is a column proxy. It does not determine line optical depths without
level populations, frequency and velocity. The shell count across the
two original shells bracketing the shock uses fractional overlap in
radius. The temperature and abundance errors compare piecewise constant
projected values at each original shell's volume midpoint.

* The default adaptive monitor lets the first face outside the origin
  grow from 0.00579 to 0.458 solar radii by step 2631. The radial
  column proxy then falls 72% short. Pinning the four core cells alone
  leaves an 87% deficit. Both resolve the two reference shock shells
  with less than one effective shell.
* The fitted tests reserve those four cells and six reference cells
  on each side of the known shock, then logarithmically distribute
  the remaining zones. Six is an exploratory stencil, not a physical
  shock width. These placements know the shock location in advance.
* The targeted tests keep that stencil and split the remaining regions
  at reference faces to minimize the largest local log temperature
  range, absolute H₂ fraction range or share of the total column error.
  These are dimensionless diagnostic choices. They do not constrain
  pressure balance, radiation history or mesh velocity. The 60-zone
  column deficit is 3.1–4.9% and the largest sampled local temperature
  error reaches 13.4%. At 100 zones the ranges are 0.6–1.4% and up
  to 3.4% respectively. These independently fitted geometries are
  optimistic tests of spatial representation, not executable mesh paths.

## Implementation boundary

The original fixed-grid configuration requires compatible gravity
work, density remainders, transient angular IR history, thermal group
correction, LW preconditioning and accelerated H₂ prediction.
Changing only the mesh mode fails validation. To retain this physics,
test conservative redistribution between accepted fixed-grid steps
or derive the corresponding moving-volume terms. Verify mass, species,
momentum, total energy including gravity, radiation history, constant
states under mesh motion and restart equivalence before using either
route in the continuous simulation.

## Reproduction

Use Julia 1.12.6, the Run 110 solver checkout at f441d875, verified
line inputs and absolute paths. Run from the audit checkout, with a
fresh directory for each output. The startup script creates the runs
directory. The reference run must retain every checkpoint in the
stated range.

```sh
d=docs/verification/graded-transfer/options/cloud209/branch/front/mesh60
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
bash "$d/startup.sh" "$solver" "$tables" "$runs"
mkdir "$out"
PYTHONPATH=scripts python3 -B "$d/timing.py" "$runs" "$out"
julia --startup-file=no --project="$solver" --compiled-modules=existing "$d/track.jl" "$tables" "$run110" "$runs/cloud60" "$out/track.csv"
cmp "$d/track.csv" "$out/track.csv"
```

For the longer fixed-grid runs, resume the two smaller benchmarks
from step 10 with the same tables and one core per simulation. The
60-zone run first stops at the Run 110 output clock and continues
from step 199. Set run108 to the archived 209-zone parent.

```sh
resume_cloud() {
    "$solver/bin/titan" resume "$runs/cloud$1" --existing-cache --h2-tables "$tables" --every 1 --snap 1 --steps "$2" --wall "$3" --until "$4"
}
resume_cloud 60 800 5400 136594473667000
resume_cloud 60 550 5400 143424197350350
resume_cloud 100 800 10800 143424197350350
PYTHONPATH=scripts python3 -B "$d/collapse.py" "$out/crossings.csv" "$run108" "$runs/cloud60" "$runs/cloud100"
```
