# Can the molecular adjustment preserve gas energy?

At the dissociation front, the combined temperature equation can hide
opposing gas and radiation errors. Check the separate equations before
considering the [conditional increments](increment.md) for use in Titan.

Each replay first reproduces the complete original nonlinear residual vector
exactly, using the field held during that solve. In disposable copies, replace
H₂ and HD in the central sphere by the 256-bit joint solution rounded to
Float64. Rebuild the conservative BDF history from the adjusted first stage.
Evaluate the full equations again. Finally try Titan's existing thermal
radiation correction when gas closure fails, carrying its midpoint radiation
into the final stage. Each substep starts from its own saved initial state.

| Grid | Original gas failures | Molecular trial failures | After radiation correction | Peak before | Peak after |
|---|---:|---:|---:|---:|---:|
| 101 | 0/14 | 9/14 | 0/14 | 6.60e−6 | 2.89e−7 |
| 137 | 0/14 | 10/14 | 0/14 | 4.75e−6 | 6.43e−7 |

In feedback.csv, peak is the maximum absolute gas residual over the grid,
multiplied by stage duration h and divided by local scale mθ cₛ². The
original gas threshold is 1e−6. The rows report the innermost one or two
shells. Their combined gas and continuum residual in these units stayed
below 2e−15 throughout. The field outcome describes the radiation trial for
all three records of each stage. The six species columns are signed raw
tracer residuals times h / mθ. Original H⁺ and D⁺ residuals reach 0.362 and
6.49 respectively. These differences between large reaction terms cannot
be interpreted as measured changes in abundance.

This is an offline sensitivity test. It reuses the original remaining
Newton allowance for the radiation correction alone. The chemistry change
is outside that allowance. The line field stays fixed, the trajectory is
never overwritten and no full step acceptance is inferred. The interception
of solver methods requires a separate Julia process for each replay.

Use the same environment and inputs as in [the molecular replay](increment.md)
and fresh output directories.

```sh
julia -t1 --project="$SRCF" --startup-file=no --compiled-modules=existing scripts/graded_feedback.jl "$LIT" "$F" "$OUT/feedback-coarse" 638 1 2 4
julia -t1 --project="$SRCJ" --startup-file=no --compiled-modules=existing scripts/graded_feedback.jl "$LIT" "$J" "$OUT/feedback-fine" 636 1 2 4
python3 -B test/test_graded_feedback.py
```

## Does coupling ions and temperature change this conclusion?

Differentiate the six species and assembled temperature equations together
in the same central sphere. Use all 7 or 14 unknowns, including cross-shell
derivatives, at fixed geometry, velocities, exterior state and radiation.
Scale columns by current values and rows by their largest absolute derivative
after column scaling. A centered relative spacing of ε^(1/3) balances
second-order truncation and first-order roundoff amplification. Repeat with
half that spacing. Reject a Newton correction larger than its stencil.
Recompute the residual and try the same radiation correction as above.
Rebuild the second stage history from this trial midpoint.

| Grid | Largest relative species correction | Largest relative temperature correction | Stages needing radiation correction | Largest absolute D⁺ gap |
|---|---:|---:|---:|---:|
| 101 | 5.82e−14 | 8.21e−16 | 11/14 | 3.55 |
| 137 | 3.67e−14 | 1.24e−15 | 13/14 | 10.7 |

At full spacing all 28 trials passed separate gas closure after correction.
Halving the spacing changed predicted relative species corrections by less
than 1.2e−19. On both grids the inferred two-stage H₂ and HD increments
agree with the conditional 256-bit reference within 7.1e−16 absolute
abundance at full spacing. This checks the local molecular budget only.
The ion rates still need independent verification. The large raw gaps
persist despite tiny and reproducible Newton corrections. Demanding yet
smaller raw residuals risks wasted iterations in this regime. The replay
does not measure the cost of these gaps in production.

In block.csv, j indexes H⁺, H₂, He⁺, He²⁺, D⁺ and HD in that order. Scale
multiplies the differencing interval. Delta and temperature_delta are the
predicted relative changes before rounding. Before, after and total are
local signed gas residuals before and after the radiation trial and the
final combined residual in the same energy units as peak. Closed checks
the entire grid. The required increment is (mass × value − history_g −
transfer) / mass, where transfer includes advection and mixing. Kinetic
is the direct chemical source integrated over the stage and divided by
the same **new** mass. Gap is the independently assembled tracer residual
in these units. For a two-stage increment multiply the first required
increment by (1 + B) times the first-to-final mass ratio, then add the
second. Numerical bounds in the regression tests characterize these
archived states only. They have no effect on solver tolerances.

```sh
julia -t1 --project="$SRCF" --startup-file=no --compiled-modules=existing scripts/graded_block.jl "$LIT" "$F" "$OUT/block-coarse" 638 1 2 4
julia -t1 --project="$SRCJ" --startup-file=no --compiled-modules=existing scripts/graded_block.jl "$LIT" "$J" "$OUT/block-fine" 636 1 2 4
python3 -B test/test_graded_feedback.py
```

The [ionization check](ions.md) solves the two charge equations independently and compares with these storage budgets.
