# Reusing an identical infrared sweep during matrix assembly

On four recorded stages of Run 66, the five preconditioner colours
required only one distinct infrared sweep per matrix build. The
[trial](../../../../../../../../scripts/ir_trial_reuse.jl) stores
the most recent scalar inputs and the result of both scattering
passes. Its purpose is to avoid repeating the same calculation
when only the derivative seeds of the local equations change.

| Step | Stage | Direct (ms) | Reuse (ms) | Reduction |
|---:|---|---:|---:|---:|
| 67 | TR | 237.7 | 180.6 | 24.0% |
| 67 | BDF | 206.7 | 148.7 | 28.1% |
| 93 | TR | 243.3 | 182.2 | 25.1% |
| 93 | BDF | 216.6 | 155.4 | 28.3% |

Each number is the median of five assemblies in one process,
after warmup. The [reference](direct.csv) and [trial](reuse.csv)
ran in separate processes under concurrent load. Each measured
assembly starts with the previous result invalidated. The hashes
of the residual, convection derivative maxima and all five block
bands match exactly for all 20 pairs. These measurements cover
preconditioner assembly only. The active Run 66 continuation uses
the unmodified solver.

## Whole steps

The [direct replay](step-direct/verified.csv) and the
[reuse replay](step-reuse/verified.csv) both reproduced the native
material state, angular digest, profile datasets and accepted step
rows at 127 and 128. Both retried step 127 once after a Newton
failure. Restarting at 126 cost both replays one extra H₂ transfer
at 127 relative to the uninterrupted run.

| Step | [Direct wall time (s)](step-direct/cost.csv) | [Reuse wall time (s)](step-reuse/cost.csv) |
|---:|---:|---:|
| 127, including compilation | 710.37 | 702.64 |
| 128, warm | 141.12 | 137.70 |

Of 5,800 requests across both steps, [615](step-reuse/sweeps.csv)
could reuse the previous sweep. Peak process memory was 6.67 GB
direct and 6.72 GB with reuse. The single warm comparison saved
3.42 s (2.4%) under concurrent load. This is too little evidence
to infer a repeatable speedup. The iteration counts were identical.
For reducing solver work, investigate the repeated linear solves
and rejected attempts before extending the cache.

## Lifetime and invalidation

The pinned streaming experiment uses a separate scratch field per
scalar type. Reuse is limited to that stream's ordinary Float64
scratch. Its stage source must be the same read-only field and the
previous preparation must still be active. Duration, stage parameter,
background, gas-dependent extinction, initial emission, scattering
and radiation energy must match exactly. The second pass modifies
the source in place, so reuse must restore it too. A miss invalidates
the entry before writing scratch. A failed evaluation cannot leave
a valid but partially overwritten entry.

A sweep that requests a new history always executes. A differentiated
sweep also runs normally. During preconditioner assembly the solver
already freezes the nonlocal response by taking the primal coefficients.
Only these scalar evaluations or identical scalar residual calls can
benefit. The test is confined to the pinned driver, whose Float64
scratch has no competing writer on this path. The entry is transient
and is never checkpointed. The [tests](../../../../../../../../test/test_ir_trial_reuse.jl)
perturb individual inputs by one floating-point increment, check
the source history, exercise failed evaluations and compare derivatives.

## Reproduction

Use the [solver setup](../lw/solver/moments/README.md#reproduction)
and its freshly generated `trace` for steps 67 and 93. Only load
locally generated serialized snapshots. Keep one Julia and one
BLAS thread per process. The first command checks the stored samples.

```bash
set -eo pipefail
q="$d/ir-reuse"
python3 -B test/check_ir_band_reuse.py "$q/direct.csv" "$q/reuse.csv"
for mode in direct reuse; do
    "${j[@]}" test/check_ir_band_reuse.jl "$TABLES" "$Y" "$pin" "$trace" "$OUT/$mode.csv" "$mode" 67 93
done
python3 -B test/check_ir_band_reuse.py "$OUT/direct.csv" "$OUT/reuse.csv"
```

For a separate full solver comparison, supply the merged series with
native checkpoints 126–128. Each process must match the original
material state, angular checksum, profile datasets and accepted
step rows. Its temporary checkpoint is discarded after verification.
Timing and H₂ transfer counts can vary after a restart.

```bash
for mode in direct reuse; do
    "${j[@]}" test/check_ir_reuse_step.jl "${inputs[@]}" "$series" "$OUT/step-$mode" "$mode" 127 128
done
for name in verified steps; do
    cmp "$OUT/step-direct/$name.csv" "$OUT/step-reuse/$name.csv"
done
```
