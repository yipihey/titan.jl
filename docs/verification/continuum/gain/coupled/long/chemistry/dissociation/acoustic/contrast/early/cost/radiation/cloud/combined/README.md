# Coupled transport experiment

This experiment starts a new 100-shell z = 19 cloud at
`c1c4becead27560a4f85cabddeedf413ca627c9f`. The comparison run is
the [reconstructed energy cloud](../face/target/) at af78d1e.
Both use the reconstructed energy face for thin radiation pressure
work. The coupled experiment also evaluates convective transport at
the gas stage speed and mass and uses a common power transfer between
adjacent turbulent energy reservoirs. It records local radiation
residuals and retains the low parts of sums and products in the
global energy balance. Multiple changes prevent attributing any later
difference to a single term.

The [central mesh test](core/) repeats this calculation with four
radial cells inside the original first sphere.

## Checks before launch

Use the Julia 1.12.6 environment from the [cloud protocol](../) and
a clean checkout at the experimental revision. The tests used a Julia
wrapper with `--compiled-modules=existing -O0 -t1`. The cloud uses
`-O2`. Use a fresh CHECK directory.

```sh
set -e
bin/titan list-problems
bin/titan test smoke
bin/titan run eulerian --out "$CHECK" --nz 12 --steps 2
bin/titan status "$CHECK"
for suite in workflow integration solver production gravity h2 unit
do
  bin/titan test "$suite"
done
```

All commands passed. The driver reached step 2 at 5.0e6 s with
relative energy imbalance 3.08e−13 on that step. Selected test sets
are listed below. The sets are not totals across all suites.

| Test set | Passed | Total |
|---|---:|---:|
| Solver, performance, EOS and diagnostics | 12,309 | 12,309 |
| Production D1–D4 | 347 | 347 |
| Eulerian gravity work | 162 | 162 |
| H₂ levels and line transfer with continuum | 180 | 180 |
| Rate tables, atomic models and implicit coupling | 262 | 262 |

Run the cloud command in the [parent directory](../) with a fresh
output directory. The first target is the same physical time as the
reference. Passing the tests alone cannot establish convergence or
predict whether the central heating recurs.

## Initial conditions

The archived revision and all 86 file hashes in the launch record
matched the clean checkout. The configuration, boundary data and
Julia manifest matched the reconstructed energy trial byte for byte.
HDF5 comparison found no differences in the initial checkpoints. The
[field comparison](initial.csv) includes all 6,300 H₂ level populations.
The central temperature at initialization is 174.824 K. The first
profile in the public explorer matched all 49,600 bytes of the local
export. These checks only cover initialization.

## First twenty steps

At 13297026920.318604 s, both calculations have accepted twenty
steps. The [largest fractional differences](step20.csv) from the
reconstructed trial are 6.56e−12 in density and 5.86e−7 in temperature.
The largest temperature difference is in shell 83. Across the
[accepted continuum budgets](history/radiation_budget.csv), the
largest local residual divided by shell radiation energy is 5.04e−16
at step 12. This is an equation check, not a bound on the solution
error. Central heating at high density remains untested by this sample.

From the analysis checkout, set FACE and RUN to the two run directories,
HERE to this directory and OUT to a new directory.

```sh
set -e
mkdir "$OUT"
for file in Manifest.toml config.toml boundary.toml
do
  cmp "$FACE/$file" "$RUN/$file"
done
h5diff "$FACE/ck/ck_000000000.h5" "$RUN/ck/ck_000000000.h5"
python3 -B scripts/compare_cloud_states.py "$FACE/ck/ck_000000000.h5" \
  "$RUN/ck/ck_000000000.h5" > "$OUT/initial.csv"
cmp "$HERE/initial.csv" "$OUT/initial.csv"
python3 -B scripts/cloud_prefix.py --at-least "$RUN" 20 "$HERE/history"
python3 -B scripts/compare_cloud_states.py "$FACE/ck/ck_000000020.h5" \
  "$RUN/ck/ck_000000020.h5" > "$OUT/step20.csv"
cmp "$HERE/step20.csv" "$OUT/step20.csv"
```
