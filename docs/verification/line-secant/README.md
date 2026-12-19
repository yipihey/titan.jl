# Experimental H₂ iteration on science-line-secant

Solver 5d4b1b2d starts from 900a318f. The [run options](../../RUNS.md)
describe enabling secant prediction. Both iterations solve the same
coupled equations with the same transfer quadrature and tolerances.
The additional coefficients live only within one attempted stage.
A failed or invalid extrapolation of the material coefficients falls
back to the fresh formal field. A failed nonlinear gas solve still
goes through normal timestep rejection.

## Measurements

See science-red-verification, `docs/verification/z19-density/iteration`
for the original checkpoint hashes, replay scripts, energies and
stage closure tests. The control reproduces the full state exactly
at steps 156 and 170. The secant trials use the same two-part clocks.
At step 156 the sweep count stays at 12. At 170 it falls from 33
to 20, with wall time falling from 177 to 111 seconds. The maximum
temperature difference is 0.000305 K. The energy imbalance increases
slightly. This test does not establish a universal speedup.

The step 156 secant checkpoint reproduced exactly in a separate
process. Reloading it with fresh workspaces and continuing to
157 gave the same complete state and stage results as retaining
the workspaces. The explorer returned the same 133 radial fields
and 48 scalars in both evaluations at the restart boundary.

## Regression checks

Use Julia 1.12.6, the original Manifest, one Julia thread, one GC
thread, single-threaded BLAS and a fresh CLI output path. Use existing
compiled modules and -O0 for the first group. Set TABLES to the
directory holding the literature tables.

```sh
bin/titan list-problems
bin/titan test smoke
bin/titan test h2
julia --startup-file=no --project=. test/test_h2_reuse.jl "$TABLES"
python3 -B test/test_supervisor.py
bin/titan test solver
bin/titan test workflow
bin/titan run eulerian --out "$CLI" --nz 12 --steps 2 --h2-tables "$TABLES" --h2-iteration secant
bin/titan status "$CLI"
```

All passed, including 44 table-dependent reuse and predictor checks,
14 supervisor tests, 12,316 solver checks and 61 workflow checks.
The two-step run saved the secant setting and used zero predictions.
The dense checkpoint trials above exercise actual extrapolations.

At -O2 `bin/titan test production` passes 396 of 399 checks, as on
900a318f. The cloud E₁ error is 1.5835e−6 against 1e−6 and the F₄
error is 1.1004e−4 against 1e−4. The ionization-front thermal row
without convection gives 6.5130e−9 and 1.4223e−8 against 2e−9 and
1e−8. The corresponding derivative measurements agree with the
control. No tolerance was changed.
