# Can a thin first sweep reduce Run 108 transfer time?

The [column study](../README.md) measures which rays look thin at the
archived solution. This CPU-only replay makes the decision during the
**first** population iteration. It starts from LTE and computes each
line's peak absolute depth plus the absolute continuum depth along
both legs. The trial cut of 10⁻⁴ is the middle point of the original
sensitivity study. It is a predictor parameter only.

For selected line and ray pairs, take unit escape in the population
equations and propagate the frequency-flat continuum through the
annulus with its actual emissivity, extinction and incident CMB. Use
the path mean in each shell. Retain the line in statistical equilibrium.
All other pairs use Titan's original line kernel. Every subsequent
iteration uses full transfer for all pairs. If the predictor would
advance straight to diagnostics, restart the transfer without prediction.
Only a full iteration can satisfy the population tolerance of 10⁻¹².
The final luminosity and continuum exchange always use the full sweep.

## Fixed gas states

[Transfer samples](work.csv) use two warmups followed by control,
trial, trial, control. These are means of two warm measurements with
no measured compilation. Both include the full diagnostic sweep.

| Checkpoint | Pairs screened of 48,279 | Control s | Trial s | Saving |
|---:|---:|---:|---:|---:|
| 1 | 48,279 | 2.533 | 2.234 | 11.8% |
| 250 | 42,479 | 4.153 | 3.830 | 7.8% |
| 399 | 13,751 | 6.612 | 6.607 | unresolved |

Two full population sweeps after prediction replaced three full
sweeps in all trials. The largest absolute level fraction difference
was 2.78e−17. The emergent powers matched the archived Float64 values.
Net gas and continuum columns report maximum absolute volumetric
rate differences in erg cm⁻³ s⁻¹. The trial allocated about 0.40 MB
more per transfer. Pairs have unequal costs. At 399 the measured
difference is smaller than timing variation.

## Coupled interval

Starting at [checkpoint 1](inputs.csv), the control reproduced saved
states 2–4 exactly. Output was scheduled midway through archived
step 5. Both [runs](steps.csv) advanced 19,312,500 s using identical
steps, 25 Newton iterations, 26 GMRES iterations and 13 transfers.
The trial label `both` denotes the screened path on both stages.
It uses the original secant coupling. The [call records](calls.csv)
show 26 full population sweeps after 13 predictions, compared to 39
full sweeps. Every call also performs full energy diagnostics.

The three warm steps took 50.011 s for the control and 47.808 s for
the trial, a 4.4% reduction. The first steps were excluded because
the control compiled for 72.26 s and neither path had a cached
starting field. These measurements are one ordered pair on a shared
machine. The shorter interval and timing variation limit precision.
Exclude Run 107 steps 1007–1008 from timing because it yielded a core.

The [final profiles](profiles.csv) agree in density, velocity, temperature
and H₂ abundance. The maximum absolute population difference is
1.39e−17. Both integrated escape energies were 1.4876158697596535e40
erg and both signed energy imbalances were −7.994e34 erg. Peak line
closure was below 1.24e−13. Reloading trial step 3 reproduced both
subsequent states exactly. The standalone checks cover mixed lines,
continuum gain, emission and forced premature convergence.

Keep all 231 lines in production. At checkpoint 399 the measured
difference was only 5 ms in 6.6 s. By checkpoint 600 even the
population-dependent screen identified just 3.43% of active bins
at the same depth cut. The early timing pair alone cannot establish
a sustained speedup.

The offline column driver selects the `column` comparison in
`graded_line_interval.jl`. Both sides retain the archived secant
iteration so the only intervention is the first sweep. The ordinary
`adaptive` comparison changes iteration settings and answers a
different question.

## Reproduction

Use the solver, inputs and thread limits in the [parent study](../README.md).
The offline scripts install a Julia method in the current process. Run
each separately. Never include them in a worker or the general test suite.

```sh
julia --project="$solver" --startup-file=no --compiled-modules=existing -t1 scripts/check_column_predictor.jl "$tables"
julia --project="$solver" --startup-file=no --compiled-modules=existing -t1 scripts/graded_column_predictor.jl "$tables" "$run108" "$new_samples" 1 250 399
julia --project="$solver" --startup-file=no --compiled-modules=existing -t1 scripts/graded_column_interval.jl "$tables" "$run108" "$new_interval" 1 4
python3 -B -m unittest discover -s test -p 'test_graded_columns.py'
```
