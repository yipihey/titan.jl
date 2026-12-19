# The step-261 central H₂ budget

The [instantaneous rates](../README.md) suggest strong cancellation.
Now integrate over the full 31.13 years between first-law checkpoints
260 and 261. The innermost shell begins with x = 0.00871369417,
where x is twice the molecular number density divided by the number
density of hydrogen nuclei. All replays start at 260 and end at the same
clock, 136940315998362.83 s. The original step reproduced the entire
step-261 checkpoint state exactly before subdivision.

## First halving

| Quantity | Original step | Two half steps |
|---|---:|---:|
| Chemical contribution to Δx | −0.17819148 | −0.17865709 |
| Turbulent mixing | +0.17468585 | +0.17511829 |
| Advection | +0.00034258 | +0.00032806 |
| Observed Δx | −0.00316305 | −0.00321074 |
| Final x | 0.00555065 | 0.00550295 |
| Final central temperature (K) | 2460.04 | 2461.42 |
| Heat from convective flux (erg) | +1.41252e25 | +1.40512e25 |
| Escaped H₂ energy, whole cloud (erg) | 9.80191e43 | 9.80171e43 |
| Signed energy imbalance, whole cloud (erg) | −2.55428e39 | −3.46034e39 |

The [tracer budget](transport.csv) integrates the [two evaluations](convection.csv)
of each accepted TR-BDF2 step with weights 1/√2 and 1 − 1/√2.
It tracks the conservative variable m x. Subtracting the initial
abundance times the gas mass increase removes dilution. Dividing by
the final mass converts the three integrals to contributions to Δx.
The difference from the measured change is below 2e−15 in x. Multiple
cycles of supply and destruction allow the separate integrals to be
larger than the initial abundance.

Mixing offsets 98.03% of the chemical destruction over the original
step and 98.02% after halving. The net loss grows by 1.51%. The
[largest absolute abundance difference](fields-2.csv) is in shell one,
where the final fraction decreases by 0.859%. The largest fractional
temperature difference is 0.0563%, also at the centre. Escaped energy
changes by only −20.6 parts per million, while the magnitude of the
energy imbalance increases. One halving cannot establish convergence.

The original TR-BDF2 error estimate was 0.580 for a requested
relative scale of 0.005. The [central H₂ indicator](curvature.csv)
uses log(x + 0.05) and gives 0.223. The same expression without the
offset gives 0.640. This comparison holds the stages fixed. Neither
value bounds the change in final x. The calculation kept its original
error controls.

The original [warm step](../../../adiabat/solver.csv) took 53.62 s
and 664 GMRES iterations. The [two half steps](cost.csv) used 110.38 s,
1,389 GMRES iterations and 3.22 GB of cumulative allocation. There
were no rejections. Neither the allocation sum nor the cold replay
time measures resident memory. The original step replay included
compilation and pauses for analysis. Exclude it from timing comparisons.

## Four and eight output intervals

| Intervals | Accepted steps | Newton retries | GMRES iterations | Final x | Final T (K) | Closure error in x |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 0 | 664 | 0.00555065 | 2460.04 | −5.37e−16 |
| 2 | 2 | 0 | 1389 | 0.00550295 | 2461.42 | −1.93e−15 |
| 4 | 24 | 6 | 13223 | 0.00544657 | 2463.05 | +1.97e−7 |
| 8 | 8 | 0 | 5684 | 0.00545327 | 2462.84 | −3.37e−18 |

[Eight intervals versus one](fields-1.csv) increases the net loss of
central H₂ by 3.08%. Final x is 1.75% smaller and T is 0.114% higher.
The total escaped energy falls by only 22.8 parts per million. Agreement
in the integrated luminosity can therefore hide a local transport error.

The adaptive solver took 1, 2, 4 and 17 steps in the four successive
quarters. Durations ranged from 5.82e6 to 2.46e8 s. All six retries
were nonlinear failures. No step failed the time error test. The
[four and eight interval endpoints](fields-4.csv) differ by 0.210 K
and 6.70e−6 in central x. The unequal internal sampling precludes
inferring an order of convergence from those differences.

The four-interval calculation leaves 1.20e6 g in the gas mass balance
and 1.97e7 g in the balance of m x. In accepted-step order, steps 2
and 12 account for 8.47e6 and 6.08e6 g of the tracer error. Both
follow a Newton rejection. The accumulated closure error in x is
2.94% of the four versus eight difference. We retain that discrepancy
as a solver diagnostic. No endpoint has been adjusted. Cumulative
allocations are 36.69 and 12.77 GB respectively. Both replays include
pauses for other diagnostics, so exclude their wall times too.

## Reproduce

Use solver 341bbab in ADIABAT, the original first-law TRIAL and TABLES
as absolute paths, Julia 1.12.6 with one thread including BLAS, Python
3.12 and h5dump. OUT is a fresh absolute path and HERE is this directory.
These are independent local tests of the same step.

```sh
set -e
python3 -B scripts/cloud_prefix.py --at-least "$TRIAL" 261 "$HERE/../../../adiabat"
(cd "$ADIABAT" && julia --startup-file=no --compiled-modules=existing -O2 -t1 --project=. \
  scripts/refine_cloud_step.jl "$TABLES" "$TRIAL" "$OUT" 261 1 2 4 8 --convection)
python3 -B scripts/refinement_cost.py "$TRIAL" "$OUT" > "$OUT/cost.csv"
python3 -B scripts/cloud_curvature.py "$TRIAL" "$OUT" > "$OUT/curvature.csv"
python3 -B test/check_cloud_convection.py "$OUT" --run "$TRIAL" > "$OUT/transport.csv"
python3 -B scripts/compare_cloud_states.py "$OUT/bins-1.h5" "$OUT/bins-2.h5" > "$OUT/fields-2.csv"
for n in 1 4
do
  python3 -B scripts/compare_cloud_states.py "$OUT/bins-$n.h5" "$OUT/bins-8.h5" > "$OUT/fields-$n.csv"
done
PYTHONPATH=test python3 -B - "$OUT/convection.csv" <<'END'
import csv, sys
from check_cloud_convection import tracer_balance
with open(sys.argv[1]) as file:
    for i, row in enumerate((r for r in csv.DictReader(file) if r["bins"] == "4"), 1):
        print(i, tracer_balance([row])["tracer_gap_g"])
END
(cd "$OUT" && shasum -a 256 bins-*.h5) > "$OUT/bins.sha256"
```

The [digests](bins.sha256) identify the archived replay checkpoints.
Compare the physical fields independently of file metadata. The
[solver records](substeps.csv) retain actual timings, proposals and
caps. The [endpoints](resolution.csv) give the temperatures, densities,
abundances and integrated energies.
