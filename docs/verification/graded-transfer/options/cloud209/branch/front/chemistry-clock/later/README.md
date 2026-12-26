# Matched shock passage over seven million seconds

Branch at Run 110 step 1725, resetting the comparison to a common
state. Both histories end at the exact clock (136594473667000, 0) s.
Run 110 uses f441d875. The trial uses 0ec8a1a7 with the chemistry
factor set to four. The previous offline replay ends at this study's
initial clock. Its final state is not an input here.

| Measurement | Run 110 | Trial |
| --- | ---: | ---: |
| Accepted steps | 906 | 606 |
| Mean physical step (s) | 7726 | 11551 |
| Timestep error rejections | 35 | 23 |
| H₂ transfers | 3803 | 2540 |
| Chemistry limited | 808 | 166 |
| Temperature limited | 95 | 431 |
| Velocity limited | 3 | 9 |
| Sum of absolute energy imbalances (erg) | 2.59e37 | 1.75e37 |

The [solver summary](summary.csv) includes both the held and escaping
H₂ integrals with stage quadrature verified against the energy ledger.
Escaping energy differs by 9.0e-10 relative to the reference.
The trial needs 33.1% fewer steps. [Temperature](limits.csv) now
governs most accepted steps. No assumption about per-step cost enters
these counts.

All 15 [shock transitions](shocks.csv) follow the same sequence of
faces from 3.349 to 8.826 solar radii. The smallest bracket overlap is
1393 s. Time brackets are elapsed seconds since the branch. These
are discrete changes in the detected face, not subcell shock positions.

The [endpoint comparison](state.csv) gives maximum absolute gaps of
0.286 K in temperature, 0.000654 km/s in velocity, 4.25e-5 in the
H₂ fraction and 1.55e4 erg cm⁻² s⁻¹ in IR flux. The maximum fractional
density gap is 3.46e-5. These comparisons support the experimental
controller in this interval. They cannot bound errors against a finer
mesh or a third timestep trajectory, or validate the early chemistry
at lower density.

## Reproduction

Use the archived parent directory for Run 110 step 1725 and the
same verified tables and one-thread setup as the
[controller check](../controller.md). Use absolute paths and fresh
trial and out directories. The trial stopped at the wall budget at
step 2050 and resumed to the target. Check status before resuming
on other machines.

```sh
d=docs/verification/graded-transfer/options/cloud209/branch/front/chemistry-clock/later
"$dev/bin/titan" branch "$parent" --out "$trial" --chemistry-rtol-factor 4 --existing-cache --h2-tables "$tables" --every 1 --snap 1 --steps 1000 --wall 28800 --until 136594473667000
"$dev/bin/titan" resume "$trial" --existing-cache --h2-tables "$tables" --every 1 --snap 1 --steps 700 --wall 28800 --until 136594473667000
PYTHONPATH=scripts python3 -B "$d/audit.py" "$run110" "$trial" 1725 2631 2331 "$out"
```
