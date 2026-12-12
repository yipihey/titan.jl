# Fixed faces during a Newton solve

The H₂ comparison found the central face at −0.704 cm in a historical
bounce checkpoint. The regular-centre grid equation in the dynamic
Eulerian solver requires the **previous radius**, even when an old
checkpoint already contains an offset. A restart must preserve that value.
A new calculation starts at zero. No radius threshold is needed.

When a fixed face already satisfies its equation, its exact Newton increment
is zero. A finite-accuracy linear solve can introduce a small nonzero
component. A steepest descent fallback can move the same face even with
a zero grid residual, since the other equations also depend on radius.
The solver now restricts the direction before measuring a step and before
computing the Cauchy directional derivative. This leaves both the residual
and its automatic derivative intact. A displaced initial guess still solves
the radius equation.

The rule comes from `Residuals.fixed_radius`. A piston may move, as may
interior and free-surface radii when the hydrostatic momentum balance
replaces the grid row. The Lagrangian predictor, compression bound and
adaptive boundary conditions use the same classification.

## Reproduction

Use [the pinned environment](../abn02-manifest.toml) in separate checkouts
at 292d54b and 868ac40. Save the absolute path to [replay.jl](replay.jl)
from this report as PROBE. Run each command from the checkout being
measured with OUT set to an existing directory unique to that revision.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 JULIA_IMAGE_THREADS=1
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. "$PROBE" cloud "$OUT/cloud" 3
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. "$PROBE" bounce "$OUT/bounce" 1
```

Use h5diff on corresponding checkpoint files. Compare physical time and
integration mode before comparing states. Check both the first stage and
the accepted state against the grid at the beginning of each replay.

The three cloud steps ended at 2,000,000, 5,000,000 and 9,500,000 seconds.
The original and revised states matched in all HDF5 fields after each step.
Neither replay moved a face, including in the intermediate stages. This
case checks for unwanted changes. The explicit direction tests exercise
nonzero proposed motion on fixed and unconstrained faces.

The bounce replay advanced from step 140 by 25,995.542853733645 s in
13 Newton iterations with normalized curvature 0.4125512. All HDF5 fields
matched. Both solvers retained the initial −0.7037326588 cm at the centre
and moved no faces in either stage. Neither this comparison nor the cloud
replay identifies the step or solver path that produced the old offset.

The stationary gravity test kept every radius fixed and the maximum
speed reached only 7.20e-10 cm/s after 20 steps. Compression and expansion
with nonzero gas flow also kept every face fixed. The direct direction
tests verify the constraint without assuming that a particular linear
solver or platform will reproduce a nonzero radius increment.
