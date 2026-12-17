# Temporal refinement at the first candidate surface

[Matched clocks](results.csv) · [Stage records and checkpoints](surface-time.tar.xz)

Start each replay at Run 92 step 190. Advance continuously to the
three original output times with one, two or four equal target
intervals per step. In the control the native controller selects
all durations. In the finer runs each target caps its proposal.
All 21 steps pass without retries. Each of the three control states
matches its original checkpoint, as do the conservation records and
the surface, face and group diagnostics. The cold restart at 190
uses six H₂ transfers on the first step compared with five in the
running process. Compilation dominates the first timing.

## What does the first sample measure?

The original interval is 32,791.59 s. The surface flag is already
present after 8,197.90 s on the finest schedule. That first sample
has central T = 6,819 K and xH₂ = 0.2424. Faces 19 and 20 delimit
the surface and shock candidates. The selected mass is 0.001161 M☉.
At the original step 191 clock all three schedules select faces
18 and 19, with mass near 0.000903 M☉. Comparing first flags alone
would mix time sampling with the movement of a discrete diagnostic.
The bracket uses the last unflagged and first flagged samples. No
interpolation across a face jump is assumed.

## Comparison at 86,098.68 s after step 190

| Quantity | Original | Half | Quarter |
| --- | ---: | ---: | ---: |
| Central T (K) | 9908.48 | 9873.23 | 9864.84 |
| Central ρ (g cm⁻³) | 0.00109609 | 0.00109894 | 0.00109979 |
| Central xH₂ | 0.105137 | 0.106840 | 0.107263 |
| Selected surface face | 17 | 17 | 17 |
| Mass inside face 18 (M☉) | 0.001278905 | 0.001278800 | 0.001278769 |
| Last interval mean inflow through 18 (M☉ yr⁻¹) | 0.240057 | 0.240120 | 0.240134 |
| Peak static force imbalance / weight in slow core | 5.94% | 6.21% | 6.34% |
| Total GMRES iterations | 198 | 322 | 588 |

The last halving reduces the central temperature difference by
a factor 4.20, the molecular fraction difference by 4.02 and
the density difference by 3.36. The static imbalance difference
shrinks by only 2.20. The imbalance persists in the finer runs.
The inner flow is evolving. A stable face label cannot establish
hydrostatic balance or spatial convergence.

Integrated H₂ escape is 1.63263627e41 erg for each schedule.
Sums of absolute step energy imbalances increase from 9.85e34 to
2.21e35 to 3.83e35 erg as more steps are taken. These are separate
energy diagnostics. All 42 H₂ stages pass the native coupling checks.

## Reproduce

Restore the [surface archive](../README.md) with its solver and
environment. Use Python with assertions enabled and h5diff on PATH.

```bash
t=docs/verification/pressure-precision/exchange/surface/time
(cd "$t" && shasum -a 256 -c archive.sha256)
tar -xf "$t/surface-time.tar.xz" -C "$work"
python3 -B test/test_native_surface_window.py
python3 -B test/check_native_surface_window.py "$work/surface" "$work/surface-time" 190 193 1 2 4 | cmp - "$t/results.csv"
julia --startup-file=no -t1 --compiled-modules=existing --project="$C" \
    test/native_surface_window.jl "$LIT" "$work/surface" "$work/new-time" 190 193 35 1 2 4
python3 -B test/check_native_surface_window.py "$work/surface" "$work/new-time" 190 193 1 2 4 | cmp - "$t/results.csv"
```
