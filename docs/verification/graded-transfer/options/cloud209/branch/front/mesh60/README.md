# Can 60 zones follow the ABN02 collapse?

The speed benefit is substantial. The current moving mesh misses much
of the molecular column in an offline test. None of these tests change
Run 110 or evolve the complete coupled equations on moving faces.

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
