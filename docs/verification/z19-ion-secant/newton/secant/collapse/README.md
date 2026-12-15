# Timestep retries in the accelerating molecular collapse

## Source of the first rejection

The [step-by-step trace](winners.csv) replays the complete states
of 242–244. It includes the discarded attempt at 244. All four
maxima come from central log density at full weight with relative
scale 0.005. The maximum is a normalized curvature indicator, not
a direct measurement of the physical error.

| Step | Attempted seconds | Indicator | Accepted |
|---|---:|---:|:---:|
| 242 | 8,949,681 | 1.03680 | yes |
| 243 | 7,760,820 | 1.15108 | yes |
| 244 | 6,511,502 | 1.21014 | no |
| 244 | 4,558,051 | 0.51730 | yes |

The solver accepts indicators up to 1.2. On these checkpoints
the [thermal and compression rules](limits.csv) of `5c940226` never
activate. Even the highest temperature at 243 is 2064 K, below
the 2800 K entry condition. At 243 and 248 the proposed Newton
growth limits leave the next factors unchanged for every compatible
[Cauchy and stage count](bounds.csv). At 253 the largest possible
reduction in the growth factor is 0.02513. A one-step survey holds
the intervening states fixed. It cannot evaluate a changed trajectory.

## A proposal using the local collapse time

For this experiment alone, if density increases and the central
unweighted term exactly matches the positive maximum e on a TR-BDF2
step, the next proposal has one additional upper bound

```text
max(dt_min, dt × sqrt(rho_before / rho_after) × 0.9 / sqrt(e)).
```

The first factor after dt updates the local free-fall timescale.
For a trial form ρ ∝ (t₀ − t)⁻², keeping the same fraction of
the remaining time preserves the dimensionless log-density
curvature. The second factor applies the solver's existing safety
factor and the quadratic small-step scaling of that curvature.
This ansatz can fail at a shock or as pressure becomes important.
It only limits a proposal. It never alters an accepted state,
controller memory, line closure, physics or acceptance threshold.
The match tests the value of the maximum, so ties qualify.

The replay reproduces the step 243 checkpoint exactly, then uses
only the two-part clock at 254 as its target. It excludes the
control from costs. The comparison includes all discarded work
in GMRES and transfers. Newton counts refer only to accepted
attempts. Step-size statistics start with the accepted duration
at 243 and omit any trial steps from the first target-limited
proposal onward. Reversals count changes of direction across
nonzero increments in the accepted durations.

## Same elapsed time, 31,053,249.0364 s

| [Measure](summary.csv) | Managed | Density predictor |
|---|---:|---:|
| Accepted steps including landing | 11 | 12 |
| Error rejections | 3 | 0 |
| Newton rejections | 0 | 0 |
| Reversals before landing | 6 | 0 |
| Largest downward fractional change before landing | 0.413 | 0.301 |
| Sum of absolute log step ratios before landing | 2.615 | 1.879 |
| Accepted Newton iterations | 217 | 223 |
| GMRES iterations | 3028 | 2452 |
| Line transfers | 129 | 104 |
| Elapsed wall seconds | 399.8 | 323.1 |
| Sum of absolute imbalances / escaped H₂ energy | 6.68 × 10⁻⁹ | 8.35 × 10⁻⁹ |

The predictor saves work by avoiding repeated attempts. Accepted
Newton work increases slightly. The first [proposal](collapse.csv)
is 5.4242 × 10⁶ s and passes with e = 0.777. The next ten
unconstrained-by-target [steps](sequence.csv) have estimates
between 0.766 and 0.847. A final short interval lands exactly on
the managed time. Costs include this interval. No step used backward
Euler. The reference and trial have different intermediate times.

The [final profiles](fields.csv) differ by at most 0.737 K and
1.702 × 10⁻⁴ in absolute H₂ fraction. The maximum pointwise density
difference is 0.279% or less. The escaped H₂ energies differ by
3.54 × 10⁻⁸ in relative terms. The absolute step imbalance relative
to escape increased. Neither trajectory is an accuracy reference.
The [quarter-step comparison](refinement/README.md) favors the
predictor for four endpoint fields but finds a remaining 2.46%
density discrepancy. Retain the original solver pending further
checks around pressure support, radiation and convection. This
test does not authorize applying a free-fall scaling in hydrostatic gas.

## Cold start and memory

The [cold control](cost.csv) took 400.6 s, including 367.6 s of
Julia compilation. Excluding this control, the 12 accepted steps
and all attempts allocated a cumulative 7.64 GB or 637 MB per
accepted step on average. Compilation over those steps amounted
to 0.423 s. Peak resident process memory reached 5.91 GiB during
the control and did not increase in this window. The cumulative
allocations measure the total volume of allocations over time.
An allocation profile is needed to distinguish the persistent
workspace from temporary arrays and compiler memory.

## Reproduction

Use the [solver and environment](../README.md) and fresh OUT.
The wall time includes effects of concurrent work and compilation.

```bash
p=docs/verification/z19-ion-secant/newton/secant/collapse
d="$OUT/through254"
e="$OUT/error244"
out="$OUT/collapse254"
python3 -B test/test_collapse_window.py
python3 -B test/check_projection_window.py
python3 -B scripts/cloud_prefix.py "$Y" 254 "$d" --extend
cmp "$d/prefix.sha256" "$p/prefix.sha256"
python3 -B scripts/cloud_step_limits.py "$Y" "$d" 231 254 > "$d/limits.csv"
cmp "$d/limits.csv" "$p/limits.csv"
python3 -B test/check_step_growth.py "$d" --bounds | cmp - "$p/bounds.csv"
"${j[@]}" scripts/cloud_error_trace.jl "$TABLES" "$Y" "$d/prefix.sha256" "$e" 242 243 244
python3 -B test/check_cloud_error.py "$Y" "$d" "$e" | cmp - "$p/winners.csv"
"${j[@]}" scripts/cloud_collapse_window.jl "$TABLES" "$Y" "$d/prefix.sha256" "$out" 243 254
python3 -B scripts/compare_projection_window.py "$Y" "$d" "$out" 243 254 "$out/check"
for name in sequence collapse radiation
do
  cmp "$out/$name.csv" "$p/$name.csv"
done
for name in fields matched samples
do
  cmp "$out/check/$name.csv" "$p/$name.csv"
done
```
