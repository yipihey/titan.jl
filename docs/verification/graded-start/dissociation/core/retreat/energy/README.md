# Full step 640 in Run 108 shell 62

An offline TR-BDF2 replay from checkpoint 639 reproduced the entire
saved state at 640 by Julia `isequal`. Both original residual vectors
were reproduced exactly with the line field held during each solve.
The [solver history](solver.csv) and [conservation record](conservation.csv)
agree with the [replay](substeps.csv) on the clocks, timestep, controller
estimate, total energy change, escaped H₂ energy and imbalance. The
[resolution row](resolution.csv) records the unrefined control only.
Treat no timing here as a warm benchmark.

## How the molecular fraction rose

Over 1222.80 s the fraction of hydrogen nuclei in H₂ rose from
0.094330 to 0.098573 (+4.50%). Shell mass fell 4.67%, so the conservative
tracer M x fell 0.38%. This tracer uses total gas mass as its weight.
It cannot be read directly as grams of H₂.

The [inventory](inventory.csv) uses the actual intermediate state.
For every conservative term integrate the first rate with weight
γ(1+B) Δt and the second with C₂ Δt, using the [stage coefficients](../README.md).
Divide by final gas mass. Subtract the initial fraction times net gas
inflow from the advective term at both stages to recover a fraction budget.

| Contribution | Fraction change |
|---|---:|
| Advection after dilution | +0.02725564 |
| Mixing | −0.00002504 |
| Conditional chemistry | −0.02298776 |
| Total | +0.00424284 |

The high precision solve varies only H₂ with the neutral complement,
holding other species, temperature, transport, radiation and shielding
at the replay inputs. It carries the adjusted intermediate inventory
into the final history. At 128 and 256 bits both increments round to
the same Float64 values. The raw rates evaluated at the two stored
stage compositions instead give −0.01549929, or 67.4% of the conditional
destruction. The 27.5% in the [endpoint audit](../README.md) describes
only the second stage. The original endpoint H₂ residual agrees with
the combined defect from that independent reconstruction within one
spacing of the stored fraction.

## What the energy check establishes

In the archived solver 682e39d6, NonLTE.jl includes the molecular
binding term in gas energy. ResidualAssembly.jl uses that internal
energy in storage and advection. The species rate enters the tracer
row. The line loss has its own term. Adding a separate heat source
proportional to the raw net chemical rate would count the binding
change again.

One Float64 scalar correction per stage reproduces the high precision
integrated chemical increment to within 8.1e−16 in fraction units.
Replacing the two H₂ fractions in copies and rebuilding the second
stage history gives the following [held-field results](energy.csv).
Peak is the maximum absolute gas residual times stage duration divided
by local mass times squared sound speed. The gas and continuum terms
are separated even for a combined temperature row.

| Stage | Original peak | Trial peak | Original HD residual | Trial HD residual |
|---|---:|---:|---:|---:|
| First | 5.51e−14 | 1.49e−9 | −0.000645 | −0.005697 |
| Final | 6.32e−14 | 3.03e−9 | −0.004793 | −0.017632 |

The gas peaks pass the original 1e−6 condition. The individual energy
terms change appreciably and nearly cancel. For example the final
trial gas and continuum defects are about −4.02e32 and +4.02e32 erg.
HD residuals, scaled by stage duration divided by local evaluation
mass, worsen in both stages. Raw tracer residuals are sensitive to
cancellation. They are not measured abundance changes. Even the
intermediate scalar correction moves the rounded fraction in the
opposite direction from the high precision reference despite agreement
on integrated destruction. Keep this procedure offline.

Temperature and radiation were held fixed during the perturbation.
There is no bound here on their change in a new coupled trajectory.
These results cannot establish consistency of the reaction network
or closure in the [other dense shells](../../feedback.md).

## Reproduction

Use the original solver project, matching package image and Manifest,
Julia 1.12.6, original tables, Run 108 and a fresh output directory.
The scripts intercept Julia methods for inspection in a separate process.
Hashes for checkpoints 639 and 640 are in [endpoint.csv](../endpoint.csv).
Exclude Run 107 step 1036 from throughput comparisons. Its slot was
used for 285 s during this experiment.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
julia --project="$solver" --startup-file=no --compiled-modules=existing -t1 scripts/graded_shell_energy.jl "$tables" "$run108" "$out" 640 62 1
python3 -B -m unittest test.test_graded_shell_energy test.test_graded_endpoint test.test_graded_feedback test.test_graded_increment
```
