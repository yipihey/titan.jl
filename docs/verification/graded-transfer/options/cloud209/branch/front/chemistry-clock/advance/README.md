# Chemistry timestep sensitivity across five shock transitions

This continues the [core comparison](../README.md). The three
trajectories start together at Run 110 step 954. Each retains its
own physical state and controller across the output at 136594465467000 s.
The following [step counts](summary.csv) cover only the subsequent
200,000 s ending at the exact clock (136594465667000, 0) s.

| Calculation | Start → end step | Steps | Mean Δt (s) | Median Δt (s) |
|---|---|---:|---:|---:|
| Run 110 | 1092 → 1287 | 195 | 1026 | 905 |
| Fourfold chemical tolerance | 1053 → 1186 | 133 | 1504 | 1430 |
| Fourfold tighter global tolerance | 1224 → 1606 | 382 | 524 | 465 |

The trial took 31.8% fewer steps than Run 110. Across the two core
intervals combined it took 232 steps versus 333. The [trial origin](origin.csv)
pins the previous trial endpoint. The common driver verifies the
reference by replaying its final two steps and independently verifies
the last two trial steps after reloading the trial checkpoint.
The chemistry factor is external to these experimental checkpoints.

## What changed physically?

The [surface history](passage.csv) shows the same five outward changes
of the shock marker in the same order. The [time brackets](shocks.csv)
overlap across all three calculations for each change. The initial
and final shock radii are 1.356 and 1.873 solar radii. The marker
selects a face, so these timings cannot resolve subcell motion.
Here x, T and u refer to shell 70 and its inner face. The five
[H₂ crossings](crossings.csv) also have overlapping brackets.
The largest difference in interpolated crossing time between any
two runs is 26.93 s, at x = 0.025.

| Maximum endpoint difference from Run 110 | [Chemistry trial](state.csv) | [Tighter integration](../../passage/continuation/equal-clock/second/state.csv) |
|---|---:|---:|
| Velocity (cm/s) | 61.95 | 98.99 |
| Temperature (K) | 0.423 | 0.849 |
| Fractional density | 3.44e−5 | 3.68e−5 |
| Absolute H₂ fraction | 1.36e−5 | 1.29e−5 |
| IR flux (erg cm⁻² s⁻¹) | 509 | 6339 |

The velocity difference has diminished since the first core
interval. Small endpoint differences cannot establish convergence
inside every step. In particular the [IR replay](../../passage/continuation/equal-clock/tight/README.md)
remains sensitive to subdivision. The trial is a promising candidate
for a longer controlled comparison. Production settings are unchanged.

## Reproduction

Use the [parent instructions](../README.md) for the core replay with
the original solver and one CPU. Keep its output in core. Use the
tight run verified in the [second refinement study](../../passage/continuation/equal-clock/second/README.md).
Set replay and out to new directories.

```sh
d=docs/verification/graded-transfer/options/cloud209/branch/front/chemistry-clock
julia --startup-file=no --project="$solver" --compiled-modules=existing "$d/replay.jl" "$tables" "$run110" "$replay" advance "$core"
julia --startup-file=no --project="$solver" --compiled-modules=existing "$d/passage.jl" "$tables" "$run110" "$replay" "$out" advance "$core" "$tight"
PYTHONPATH=scripts python3 -B "$d/measure.py" "$replay" "$out"
```
