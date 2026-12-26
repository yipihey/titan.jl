# One million additional seconds of shock propagation

Continue the [preceding trial](../advance/README.md) without resetting
the state to Run 110. The control advances from step 1287 to 1725
and the chemistry trial from 1186 to 1476. Both stop at 136594466667000 s.
The trial divides only the chemistry curvature score by four.

| Quantity | Run 110 | Trial |
| --- | ---: | ---: |
| Accepted steps | 438 | 290 |
| Mean step (s) | 2283 | 3448 |
| Median step (s) | 1933 | 3255 |
| Smallest step (s) | 837 | 1666 |

The trial needs 33.8% fewer steps. Since the common checkpoint at
954, it has taken 522 steps versus 771 for the same 1,272,462.864 s.
These are physical timestep comparisons. Compilation and shared machine
load make the timing columns unsuitable for inferring a wall time gain.

The shock marker moves from 1.873 to 3.349 solar radii. All nine
[face transitions](shocks.csv) have overlapping time brackets.
The five [shell 78 abundance crossings](crossings.csv) also overlap,
with interpolated times differing by at most 56 s. This limits what
we can infer about timing accuracy within an accepted step.

At the [endpoint](state.csv) the largest absolute differences are
0.245 K in temperature, 0.000194 km/s in velocity and 3.55e-6 in
H₂ fraction (rounded up). The largest relative density difference
is 2.18e-5. The largest absolute radiation flux difference is
5.74e3 erg cm⁻² s⁻¹. Small gas differences do not establish flux
convergence. This interval has no independently refined third trajectory.
Keep the change experimental.

## Reproduction

Use the same solver, tables and environment as the previous trial.
Set advance to its replay directory with step-1186.h5. Use fresh
replay and out directories. The replay uses an in-process override,
so a standard resume of these trial files would lose the override.

```sh
d=docs/verification/graded-transfer/options/cloud209/branch/front/chemistry-clock
julia --startup-file=no --project="$solver" --compiled-modules=existing "$d/replay.jl" "$tables" "$run110" "$replay" million "$advance"
julia --startup-file=no --project="$solver" --compiled-modules=existing "$d/passage.jl" "$tables" "$run110" "$replay" "$out" million "$advance"
PYTHONPATH=scripts python3 -B "$d/measure.py" "$replay" "$out"
```
