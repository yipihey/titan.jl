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
