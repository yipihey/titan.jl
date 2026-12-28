# Run 110 dissociation front in shell 117

The molecular fraction sets the largest accepted curvature score at
every step from 4464 through 4476. In the longer [window](window.csv)
4377–4476, 61 peaks are optical energy, 38 are H₂ and one is H⁺.
These are accuracy measurements on the accepted trajectory. They
do not measure the fraction of CPU time spent calculating each rate.

## Reaction and transport balance

The one-step replay at 4476 reproduces the archived state exactly.
[Stage rates](rates.csv) use each implicit evaluation state. T is in K,
rho in g cm⁻³, g is shell mass in grams and x counts the fraction of
hydrogen nuclei in H₂. Tracer sources in g/s use shell mass times
2/nH_tot times the molecular rate per volume. Positive forward and
reverse columns are magnitudes. Neutral is their signed difference.
The HD column is the contribution to H₂ from neutral and charged
exchange. The hd3 column tracks a separate HD reaction in the same
units for comparison only. It must not be added to the H₂ ledger.

For the unrefined step, [integrating both stages](fraction.csv) gives
the following contributions to the change in x.

| Term | Contribution |
|---|---:|
| Three-body formation | +150375.42716 |
| Reverse collisions | −150362.79083 |
| Net of that neutral pair | +12.636335 |
| HD exchange | −12.873614 |
| All chemistry combined | −0.21708628 |
| Advection including changing shell mass | +0.21609559 |
| Mixing | +0.00009439 |
| Observed change | −0.00089630 |

Each term is normalized by final shell mass. For subdivided steps
that denominator changes after each substep. Use x1 minus x0 for the
total change. The closure discrepancy is 1.38e-9 on the full step.
Large opposing rates indicate rapid molecular turnover. They are
not separate heating terms. The state at the second stage has
T = 3992.74 K and Q = n(HD)n(H)/(n(D)n(H₂)) = 4.903. The modeled
neutral exchange equilibrium is 4.916, but the two three-body
equilibria require 1.110. The [previous cycle audit](../../../../../../../graded-start/cycle.md)
explains the incompatible ratios. This calculation establishes that
the discrepancy is present at the moving front. It cannot determine
the correct reaction model.

At the identical compensated endpoint, one versus four substeps
differ by 1.19e-7 in shell 117 H₂ and 0.00637 K in its temperature.
The [maximum H₂ change](resolution.csv) anywhere drops from 2.65e-7
for one versus two steps to 6.95e-8 for two versus four. The small
time error does not validate the equilibrium constants.

## Can the timestep grow?

Start at step 4463 and advance 413000 s, or 1.148e-8 initial free-fall
times. Only the offline score for all chemical fractions is divided
by four. The saved configuration does not encode that runtime override.
Both runs reproduce the final step on restart. Omit the first common
step and the duplicated restart when comparing warm wall time.

| Chemistry multiplier | Accepted steps | H₂ transfers | Newton iterations | Warm seconds |
|---|---:|---:|---:|---:|
| [1](factor1/steps.csv) | 13 | 53 | 129 | 947.6 |
| [4](factor4/steps.csv) | 10 | 41 | 99 | 719.4 |

[Maximum endpoint differences](end.csv) include 0.01724 K, 2.19 cm/s,
7.65e-7 in H₂ fraction and 8.83e-6 relative to the radiation flux peak.
The escaped H₂ energy changes by 2.83e-8 fractionally. This short test
does not justify relaxing the production controller. The reference
solver f441d875 is essential here. Later solvers take a different
integration path immediately after the starting checkpoint.

## Reproduce

Set d to this directory, QT to f441d875 with its original Julia 1.12.6
environment, B to Run 110, LIT to verified tables and OUT to an empty
directory. Execute from the integration checkout with one Julia and
one BLAS thread. The initial state hash is checked in clock.jl and
the other two hashes are in inputs.sha256.

```sh
python3 -B "$d/window.py" "$B" > "$OUT/window.csv"
julia --startup-file=no --compiled-modules=existing --project="$QT" \
  "$d/rates.jl" "$LIT" "$B" "$OUT/rates" 4476 117
for factor in 1 4; do
    julia --startup-file=no --compiled-modules=existing --project="$QT" \
      "$d/clock.jl" "$LIT" "$B" "$OUT/factor$factor" "$factor"
done
python3 -B scripts/compare_cloud_states.py "$OUT/factor1/step-4476.h5" \
  "$OUT/factor4/step-4473.h5" > "$OUT/end.csv"
```
