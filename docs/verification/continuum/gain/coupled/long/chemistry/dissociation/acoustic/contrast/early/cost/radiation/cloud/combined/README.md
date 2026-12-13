# Coupled transport experiment

The [accelerated H₂ solver replay](sweep/) reproduces steps 242
and 320 from their original preceding checkpoints.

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

## Clock failure and late energy error

Run 34 reached the shared output time at step 242, then resumed with
unchanged physics and solver c1c4bec. The [last checkpoint](stop/latest.toml)
is step 320 at 136928441189475.81 s. The [failure record](stop/status.toml)
reports a proposed 0.00468093988287957 s step. Float64 timestamps
there are 0.015625 s apart. Adding the attempted step reproduces the
same timestamp. The driver stopped before advancing the state. At
9955 K and 1.535e−15 g/cm³ the central temperature was rising rapidly
and no protostar had been identified. The physical outcome is unresolved.

The [energy reconstruction](stop/intervals.csv) accumulates the
checkpoint components in extended precision. It uses the original
machine precision material energies, source and boundary terms.
Compare the signed energy mismatch with the escaped H₂ energy.

| Accepted steps | Mismatch (erg) | Escaped H₂ (erg) | Ratio |
|---|---:|---:|---:|
| 1–320 | +3.519e43 | 2.985e47 | 0.000118 |
| 301–320 | +2.047e35 | 4.644e35 | 0.441 |
| 320 | +6.612e32 | 1.022e33 | 0.647 |

Sum the [per-step mismatches](stop/increments.csv) and
[line energies](history/conservation.csv) before dividing. This
normalization gives a reference energy scale. It does not attribute
the discrepancy to the line solver. The sum of the absolute differences
between the reconstructed and reported changes in total energy is
1.19e22 erg over the last 20 steps. Summation error at this level
cannot explain the late discrepancy. The whole-run ratio obscures it.

The [last 20 accepted steps](history/solver.csv) took 378.25 s of
wall time and 972 GMRES iterations to advance 4.252818 s of accepted
durations. The stored clock advanced 4.265625 s. The resumed process
reported 6.42 GB peak resident memory including compilation.
Increasing timestamp precision alone cannot address the energy
or [parcel response](core/) problems.

After reproducing the initial target, resume the fresh run from
the c1c4bec solver checkout. The original command exits with a
failure. Preserve the stop and confirm the failure mode before replay.

```sh
bin/titan resume "$RUN" --h2-tables "$TABLES" --every 1 --snap 1 --steps 128 --wall 10800
```

To check the original archive, use the analysis checkout with HERE
set to this directory. RUN points to the archived run
`z19-spectral-coupled-audit`. The solver for
the independent reconstruction was 27876c9. Its source changes from
the control affect only initialization. Use an empty destination
path LEDGER and the same thread and manifest settings as the cloud.

```sh
set -e
grep 'failure_mode = "time_resolution"' "$RUN/status.toml"
python3 -B scripts/cloud_prefix.py --at-least "$RUN" 320 "$HERE/history"
julia --compiled-modules=existing -O0 -t1 --startup-file=no --project="$SOLVER" \
  scripts/h2_interval.jl "$LEDGER" "$RUN"
cmp "$HERE/stop/increments.csv" "$LEDGER/increments.csv"
```

The prefix verifier checks the original archived bytes. For a fresh
machine run, compare physical fields separately from wall times,
machine metadata and HDF5 file hashes.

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

## Same elapsed time with two transport discretizations

At 136853835481474.06 s Run 34 reached step 242. The
[reconstructed radiation trial](../face/target/) reached that time
at step 235. The two [density maxima](target/states.csv) lie in
shell 42. Run 34 has a 10.23% lower peak and a 4.31% cooler
centre. This is well beyond the discrepancy at step 20. The trials
change several terms together and sample the same physical time
at different stages of contraction.

| Quantity | Run 33 | Run 34 |
|---|---:|---:|
| Peak density (10⁻¹⁵ g/cm³) | 2.051 | 1.841 |
| Central temperature (K) | 1,199 | 1,147 |
| Central 2 n(H₂) / n_H | 0.01037 | 0.00950 |
| Central convective heating / H₂ line cooling | 1.038 | 1.012 |
| H₂ luminosity at outer face (10³⁴ erg/s) | 4.876 | 4.629 |
| Pressure moment / absolute gravity moment through shell 65 | 0.944 | 0.937 |
| Net moment / absolute gravity moment through shell 65 | −0.202 | −0.188 |
| Solver seconds after the first step | 3,207 | 3,352 |

Compare the [shell rates](target/lines.csv), [powers](target/powers.csv)
and [force moments](target/regions.csv). The central ratio compares
two instantaneous terms. Other powers also enter the energy budget.
In Run 34 the largest recorded local radiation residual relative to
the energy of all groups in the same shell was 4.77e−7, at step
112 in shell 30, group 1. The [cost](target/cost.csv) includes
32 steps with retries after step one. All 243 profile frames matched
the local export through the public Explorer (12,052,800 bytes).

Use the variables below with a separate unused TARGET directory.

```sh
set -e
python3 -B scripts/cloud_prefix.py --at-least "$RUN" 242 "$HERE/history"
python3 -B scripts/compare_line_profiles.py "$FACE" 235 "$RUN" 242 --report "$TARGET"
python3 -B scripts/cloud_cost.py "$HERE/history" 1 242 > "$TARGET/cost.csv"
python3 -B scripts/cloud_density.py "$RUN" --window 241 242 --shell 65 > "$TARGET/final.csv"
for f in states lines forces regions powers cost final
do
  cmp "$HERE/target/$f.csv" "$TARGET/$f.csv"
done
```

## Reproduce the initial comparison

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
