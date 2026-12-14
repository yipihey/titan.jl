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

The [derivative checks](derivatives/README.md) concern three
unresolved production test failures. They are separate from these
transient IR experiments.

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

## Timestep convergence

The [refinement](refinement/summary.csv) repeats the two free
intervals used in the [original gravity test](../ledger/refinement/README.md).
The first solve must match the new trial's checkpoint exactly.
Restart each subdivision level at the original Run 56 input and
match both parts of the target time. All 30 steps advanced without
retries. The [per-step table](refinement/gravity.csv) separates the
full gravitational work discrepancy from the quadratic temporal
term. The latter retains second-order convergence in both cases.

| Step | Subdivisions | Temporal gravity (erg) | Imbalance (erg) | Imbalance / outward work |
|---|---:|---:|---:|---:|
| 229 | 1 | +1.086e39 | +1.086e39 | 1.303% |
| 229 | 2 | +2.633e38 | +2.634e38 | 0.316% |
| 229 | 4 | +6.476e37 | +6.507e37 | 0.0781% |
| 229 | 8 | +1.605e37 | +1.653e37 | 0.0198% |
| 240 | 1 | +9.253e36 | +9.309e36 | 0.0902% |
| 240 | 2 | +2.263e36 | +2.334e36 | 0.0226% |
| 240 | 4 | +5.599e35 | +6.607e35 | 0.00640% |
| 240 | 8 | +1.392e35 | +6.979e35 | 0.00676% |

At 229 the signed imbalance now decreases through all four levels.
At 240 it rises slightly from four to eight subdivisions despite
continued reduction of the temporal gravity term. At eight subdivisions
the full gravity contribution is +1.573e35 erg. The remaining
+5.406e35 erg is dominated by [outer gas energy residuals and
the storage gap](refinement/balance/README.md). The signed scalar versus
angular storage difference has magnitude 1.98e28 erg, far too small
to account for this residual. Maximum relative temperature changes
between four and eight subdivisions are reported in the
[229](refinement/229/resolution.csv) and [240](refinement/240/resolution.csv)
tables. These intervals cannot establish convergence over the full
collapse.

## Real cloud restart and observation

At 240 replay the free step from the archived initial state and
require exact agreement with the new trial checkpoint. Generate a
frame using the existing H₂ workspace, advance with the controller,
then reload the trial with fresh solver and transfer workspaces and
repeat that advance. The [restart record](restart.csv) compares
the approach against the trial and the fresh continuation against
the uninterrupted one. Step 241 advanced 4,011.424 s. Entire states
and returned stage results were identical, including low parts,
controller history and line budgets. This is a continuation of the
trial. Its time differs from the original step 241.

Recomputing the checkpoint frame with fresh workspaces reproduced
all 133 radial fields and 48 scalars exactly. Both frame calculations
left their input states unchanged. This checks frame construction
before reduction to display precision, not browser rendering.
[File digests](checkpoints.sha256) identify the local trial outputs
under `titan-line-checks/radiation-work/red-sweep/pressure-work/red-check/z19/increments`.
The replay checks deserialized physical data independently of HDF5
file metadata.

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
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$TRIAL" \
  scripts/check_cloud_restart.jl "$TABLES" "$RUN" "$p/prefix.sha256" 240 \
  "$tmp/restart" "$tmp/trial/240/bins-1.h5"
cmp "$tmp/restart/restart.csv" "$i/restart.csv"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$TRIAL" \
  scripts/cloud_gravity_refinement.jl "$TABLES" "$RUN" "$p/prefix.sha256" \
  "$tmp/refinement" 229 240 --trial="$tmp/trial"
for f in gravity.csv 229/resolution.csv 240/resolution.csv
do
  cmp "$tmp/refinement/$f" "$i/refinement/$f"
done
python3 -B test/check_gravity_refinement.py "$tmp/refinement" "$s/ledger" "$i" \
  | cmp - "$i/refinement/summary.csv"
```

The first Python check independently reconstructs every integrated
scalar change from the reference and final HDF5 files with h5dump.
The second runs on the published CSV files alone.
