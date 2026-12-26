# Can H₂ column density screen the formal transfer?

The [CPU predictor replay](predictor/README.md) measures the full
transfer cost and coupled early timesteps after this screen.

The [Run 108 screen](screen.csv) is an offline measurement at frozen
checkpoint populations. All 231 lines remain in production. A single
column across the entire cloud is useful early but loses selectivity
as the core becomes opaque. Evaluate separate complete chords so the
test can still identify rays which miss the core.

For each annulus use both legs and the solver's path lengths. The
column in cm⁻² is the maximum of Σ n₂ ds over the quadrature rays.
For a given transition bound its optical depth at **any** observer
velocity by summing the absolute integrated extinction times ds
divided by √π times the local thermal width. This uses the Gaussian
peak in every shell, regardless of Doppler shift. The absolute value
prevents cancellations from hiding gain. The population-dependent
bound uses the actual |pₗ Bₗᵤ − pᵤ Bᵤₗ|. Replacing that factor with
max(Bₗᵤ, Bᵤₗ) bounds it for any normalized nonnegative populations.
The latter needs only one thermally weighted column per ray at a
given gas state. Recompute after density, geometry, H₂ or temperature
changes. The tighter estimate changes during population iteration.

The two line counts use maximum line depth over all rays. The bin
counts apply the test per ray and include the absolute continuum
depth at each transition. Work counts active observer bins across
both legs of one population sweep, including continuum wings.
At the illustrative depth 10⁻⁴ the candidate fractions are

| Step | Max H₂ column | Column bins | Population bins | Frozen error with population screen |
|---|---:|---:|---:|---:|
| 1 | 5.07e18 | 93.57% | 100% | 5.26e−8 |
| 250 | 4.85e22 | 6.39% | 86.09% | 1.19e−6 |
| 399 | 3.26e27 | 1.71% | 12.53% | 3.66e−8 |
| 494 | 2.28e29 | 1.46% | 4.16% | 3.37e−8 |
| 526 | 9.14e29 | 1.40% | 3.99% | 3.37e−8 |
| 600 | 7.05e30 | 1.20% | 3.43% | 3.37e−8 |

The three cuts span four decades to measure sensitivity. None is
an adopted accuracy criterion. Candidate fractions cannot predict
wall time. Bin costs vary, and a full final sweep would still be needed.

For each selected ray, shell and line compare full gas power to the
optically thin expression with the CMB, including stimulated emission
and absorption. Sum the absolute differences in erg/s (column_error
and population_error) and divide by the sum of absolute shell net
gas powers (absolute_gas). The last two CSV fields instead apply
cooling alone or the CMB expression to every line, summing rays
before taking absolute differences per line and shell. At step 1
these errors are 5.77e−4 and 5.26e−8 respectively. Recombining
independent annuli recovers the full sweep to within 9e−16 relative
in these snapshots. Gas loss equals escaping power plus continuum
absorption within a 1e−12 summation check. No continuum energy is
added a second time to the IR group.

Small global errors can hide a large local heating error or a change
in a weakly populated level. A candidate fast path should predict
intermediate populations, preserve continuum pumping and always
recheck full transfer for population convergence and the energy
ledger. It needs coupled timestep, restart and speed measurements.
The dense regime offers little benefit from whole-line removal.

## Reproduce

Use solver aae10932 with its original Manifest, Julia 1.12.6, one
BLAS thread and the verified tables. Choose fresh output paths.
Exclude Run 107 steps 1004 and 1005 from timing comparisons because
the worker yielded its CPU slot.

```sh
julia --project="$solver" --startup-file=no --compiled-modules=existing -t1 scripts/graded_line_columns.jl "$tables" "$run108" "$out" 1 250 399 494 526 600
python3 -B scripts/graded_column_report.py "$run108" "$out" "$summary"
python3 -B -m unittest discover -s test -p 'test_graded_columns.py'
```
