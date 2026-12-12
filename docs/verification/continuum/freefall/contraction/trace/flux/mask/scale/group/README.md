# Testing group-local radiation scaling

Experiment ec83276 starts from the [mask experiment](../../README.md).
It removes scaling by total radiation energy. In each group the energy
reference is the larger of its own energy and 10⁻³⁵ erg cm⁻³. The flux
reference is the largest of |F|, c times the face energy and c times
that absolute scale. The absolute scale is inherited from the original
flux column and ABN02 initialization. It only normalizes corrections.
No state was floored to that value. The remaining 1D equations and
tolerances were unchanged. The experiment passed 216 smoke checks.
The workflow, solver and production suites were not run on this trial.

On proposal 166 three [trapezoidal attempts](start.csv) failed after
25 Newton iterations each. The [final residuals](finish.csv) were
4.6062, 4.6062 and 0.001042. The first two solves had small final
corrections despite large residuals. A backward Euler fallback accepted
one quarter of the original proposal, using [2,161 GMRES iterations](summary.csv)
including retries. With the mask alone, TR-BDF2 accepted the full
proposal with 277 GMRES iterations. That pair ends at different times.

The historical a120310 control did use the same backward Euler interval
as this trial. At [identical time](compare.csv), the largest fractional
temperature difference was 1.84e−13 and density difference 1.52e−14.
The [maximum group 3 energy difference](equal-166.csv) was 99.6% of the
control peak. The [interior flux screen](group-faces.csv) found no
group 3 values above both neighbouring cE values in the trial.
Neither solution is established as a reference for this band.

The original batch requested 166, 148, 200, 195 and 115 in that order.
The trial was interrupted deliberately during 148 after 166 showed
the cost and fallback. Only 166 has an accepted endpoint. The last
start in the table has no finish. The first wall time includes cold
compilation and a roughly ten-second suspension for browser tests.
Use the following shorter command to reproduce the completed case.
See the [trial hash](trials.sha256). Use one thread including BLAS.

```sh
julia -O2 --compiled-modules=existing --project=. --startup-file=no \
  scripts/trace_cloud.jl "$TABLES" "$OUT" "$ORIGINAL" 166 --compare
python3 scripts/compare_cloud_states.py "$ORIGINAL/ck/ck_000000166.h5" "$OUT/trial-166.h5"
python3 scripts/radiation_faces.py "$OUT/trial-166.h5"
```
