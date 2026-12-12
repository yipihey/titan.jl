# Timestep sensitivity at 226,380.26 yr

The two fixed 100-shell runs use a120310 with the same z = 19 gas,
boundary, gravity work, H₂ tables and mesh. Only the controller tolerance
changes. Use the first run's accepted step 42 as the elapsed time target.
Both endpoints have exactly 7.144017782260681e12 s. This comparison uses
the original numerical model including its first-group continuum,
last-cell reservoir and original energy accounting.

| Quantity | Reference | Tighter tolerance | Relative change |
|---|---:|---:|---:|
| Controller tolerance | 0.02 | 0.005 | −75% |
| Accepted steps | 42 | 59 | +40.5% |
| Central temperature (K) | 143.775 | 154.769 | +7.65% |
| Central density (g cm⁻³) | 2.88461e−21 | 3.33677e−21 | +15.67% |
| Escaped H₂ energy (erg) | 3.8509398e45 | 3.8509153e45 | −0.000636% |
| Final H₂ luminosity (erg/s) | 5.5311067e32 | 5.5311769e32 | +0.00127% |

The luminosity integral is insensitive to a substantial change at the
center. Two tolerances do not establish convergence or determine which
state is more accurate. The timestep controller estimates the curvature
of each step. It does not bound the accumulated error or the phase of the
central pulse. In both runs the center is too cold for the hot, thick
core weighting of the density and temperature errors.

See the [reference reduction](../step42/intervals.csv) and the tighter
run's [solver history](solver.csv), [central history](diagnostics.csv),
[H₂ stage budgets](h2_stages.csv), [energy ledger](conservation.csv)
and [file hashes](z19-time-quarter.sha256).

## Reproduction

Use the [pinned environment and worker](../README.md) from the original
trial. Run the reference with a 42-step budget and its original target to
retain the original steps and exports. For the tighter run use the exact
elapsed time below. Use new output directories. Run the comparison script
from this analysis revision. It checks all other controls, the boundary,
step-zero state, final mesh and physical time before writing results.

```sh
PATH="$worker_dir:$PATH" bin/titan run z19 --nz 100 --compatible-gravity-work --h2-tables "$T" --every 1 --snap 1 --steps 42 --until 35239384443425.62 --out "$D/z19-freefall-100"
PATH="$worker_dir:$PATH" bin/titan run z19 --nz 100 --rtol 0.005 --compatible-gravity-work --h2-tables "$T" --every 1 --snap 1 --steps 256 --until 7144017782260.681 --out "$D/z19-time-quarter"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. scripts/compare_clouds.jl --refine-time "$D/quarter-check" "$D/z19-freefall-100" "$D/z19-time-quarter"
```

The [matched profiles](differences.csv) differ by up to 11.64 K and
0.06771 km/s. The normalized sum of absolute temperature differences
weighted by the tighter solution's mass is only 5.30e−6. The analogous
volume sums are 1.75e−5 for density and 5.95e−5 for net H₂ cooling.
The last quantity uses the Float32 explorer profiles. The remaining
state comparisons use the checkpoints. The [energy reduction](intervals.csv)
and [individual steps](increments.csv) use high precision for the sums
of stored energies. The tighter integration took 670.17 s in steps
2–59 compared with 461.23 s in steps 2–42 for the reference.

## Third tolerance

The [three matched runs](fine/intervals.csv) now include a fresh z = 19
integration at 0.00125. It took 98 accepted steps to reach the exact
same time, with 1,082.24 s of measured step time after the first step.
Comparing it to the 0.005 run gives a smaller difference than the
previous refinement but still a 5.04% change in central density.

| Quantity | 0.00125 result | Change from 0.005 |
|---|---:|---:|
| Central temperature (K) | 159.210 | +2.87% |
| Central density (g cm⁻³) | 3.50497e−21 | +5.04% |
| Escaped H₂ energy (erg) | 3.8509098e45 | −0.000144% |
| Final H₂ luminosity (erg/s) | 5.5311778e32 | +0.0000163% |

The [two tighter profiles](fine/from-quarter.csv) differ by at most
4.829 K and 0.02191 km/s. Against the [original reference](fine/differences.csv)
the changes reach 16.39 K and 0.08828 km/s. The small discrepancy in
integrated line emission does not establish local accuracy. A change
in controller tolerance does not prescribe a uniform step ratio, so
the sequence does not support a formal order estimate.

The fine run includes [hashes](fine/z19-time-sixteenth.sha256),
[controller history](fine/solver.csv), [diagnostics](fine/diagnostics.csv),
[H₂ power](fine/h2_stages.csv), [energy history](fine/conservation.csv)
and [independent energy differences](fine/increments.csv).

```sh
PATH="$worker_dir:$PATH" bin/titan run z19 --nz 100 --rtol 0.00125 --compatible-gravity-work --h2-tables "$T" --every 1 --snap 1 --steps 256 --until 7144017782260.681 --out "$D/z19-time-sixteenth"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. scripts/compare_clouds.jl --refine-time "$D/sixteenth-check" "$D/z19-freefall-100" "$D/z19-time-quarter" "$D/z19-time-sixteenth"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. scripts/compare_clouds.jl --refine-time "$D/quarter-v-sixteenth" "$D/z19-time-quarter" "$D/z19-time-sixteenth"
```
