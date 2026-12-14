# Preserving small changes in infrared energy

Compare [weighted streaming](../weighted/README.md) at `20b3d127`
with `87d96896` on `science-ir-increments`. The latter carries the
[scalar changes](files.sha256) in two parts. Its solver documentation
is under `docs/verification/ir-increments`. Keep the [Run 56
inputs](../README.md#repeat), clock, six radiation groups, angular
closure, line solver, material physics and tolerances fixed.

These are four independent experiments. Each starts from the original
Run 56 checkpoint immediately preceding the target step. They use
the high part on disk with zero initial remainder, preserving any
accumulated error. They cannot establish the long-term behavior of
a cloud evolved with the new solver.

## Results

The control reproduces the archived weighted resolution records.
Every trial reached both components of its control clock. Both
solvers rejected one attempted step at 244 and took two accepted
substeps there. All other intervals took a single step. The largest
central temperature difference between matched endpoints was
1.64e−11 K. No velocities or thermodynamic variables were damped.

| Target | Control imbalance (erg) | Trial imbalance (erg) | Trial temporal gravity term (erg) |
|---:|---:|---:|---:|
| 229 | +6.339e38 | +1.08589e39 | +1.08592e39 |
| 240 | −1.301e38 | +9.309e36 | +9.253e36 |
| 244 | −9.699e37 | +8.968e35 | +9.372e35 |
| 251 | −4.304e37 | +1.752e33 | −4.914e34 |

The signed total worsens at 229 because two large errors previously
canceled. At 251 other terms are significant relative to the small
gravity term. The [original ledger](../ledger/README.md) explains
the decomposition. The temporal term here is measured on each
replay's own mass history, which differs from that of Run 56.

* In shell 96 at 240, the control stores zero change and the trial
  stores +2.44219881770e37 erg, compared with +2.44219881761e37 erg
  from the trial's independent angular sum. The trial high part gains
  2.59645e37 erg and the low part loses 1.54255e36 erg.
* The [19 unchanged shells](../ledger/frozen.csv) are selected on
  original Run 56 data before either replay. Summing the absolute
  angular minus scalar changes over these shells and accepted
  substeps gives 5.234e38 erg in the control and 1.917e29 erg in the
  trial. The angular calculation uses high and low intensity differences
  along each ray. It is independent of the scalar storage calculation
  but shares the coupled source terms.
* Across all 500 shell and substep pairs the same sum falls from
  7.380e38 to 4.171e29 erg. The absolute integrated IR equation
  residual, summed separately at both stages before any cancellation,
  falls from 7.870e38 to 1.167e33 erg. These sums quantify the
  experiments together. The intervals are disjoint.

## Records

The [summary](summary.csv) includes signed and absolute IR residuals,
signed and absolute angular minus scalar storage differences, and
the angular change, scalar change and absolute difference on the
previously unchanged subset. All energy columns are in erg. Central
T and rho use K and g/cm³. Face velocities u1 and u13 are in cm/s,
positive outward.

[Control](control/ir.csv) and [trial](trial/ir.csv) IR rows give
physical shell increments in erg for every accepted substep. High
and low are the changes in the two scalar parts multiplied by shell
volume. Change differences the parts before volume weighting. Angular
uses the independent ray sum. The last four columns give integrated
stage residuals and their storage terms. The [control](control/energy.csv)
and [trial](trial/energy.csv) budgets include all groups in drad.
Subdirectories hold endpoint profiles summarized against the original
Run 56 reference and the separate substep records.

Both solvers took 12, 12, 8, 16 and 15 Newton iterations in the
order below. The first solve includes compilation (377 s versus
376 s). The remaining four took 85.7 s versus 88.8 s and allocated
1.304 versus 1.297 GB cumulatively. This is a single comparison on
a shared machine. Allocation counts are not peak memory.

## Repeat

Start in the verification checkout with the [surface variables and
pinned prefix](../README.md#repeat). Set CONTROL and TRIAL to the
two solver checkouts named above with the original Julia 1.12.6
environment. Limit Julia and numerical libraries to one thread. Use
new output paths. Keep timing and allocation columns out of byte
comparisons.

```sh
i="$s/increments"
hashes="$PWD/$i/files.sha256"
(cd "$TRIAL" && shasum -a 256 -c "$hashes")
for m in control trial
do
  project="$CONTROL"
  if [ "$m" = trial ]; then project="$TRIAL"; fi
  julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$project" \
    scripts/cloud_increment_trial.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$tmp/$m"
  for f in ir.csv energy.csv 240/resolution.csv 244/resolution.csv 229/resolution.csv 251/resolution.csv
  do
    cmp "$tmp/$m/$f" "$i/$m/$f"
  done
done
python3 -B test/check_increment_trial.py "$tmp" "$s" "$RUN" | cmp - "$i/summary.csv"
python3 -B test/check_increment_trial.py "$i" "$s" | cmp - "$i/summary.csv"
```

The first Python check independently reconstructs every integrated
scalar change from the reference and final HDF5 files with h5dump.
The second runs on the published CSV files alone.
