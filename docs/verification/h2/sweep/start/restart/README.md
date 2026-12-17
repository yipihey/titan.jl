# Replaying the integrated H₂ population start

Solver `bc567392535353c03669f6046700d7652b246d4e` adds
`--h2-local-start` for fresh fixed-grid Eulerian TR-BDF2 clouds with
verified H₂ tables. The default stays off. The test also selects
`--h2-iteration midpoint_secant`. It does not change any radiation,
chemistry, population or error threshold. This offline replay starts
from Run 97 checkpoint 346. The live calculation remains independent.

## Restart and explorer

The integrated method reached both original two-part clocks in
two accepted steps without retries. The caps equal the native proposals.
The step to 348 took 70,215,822.92533673 s of simulation time. From
checkpoint 347 a fresh solver workspace reproduced the entire state,
including the controller, angular history and low energy words. The
step used 26 Newton and 143 linear iterations in both cases. With the
live cache one of 12 transfer requests was a hit. On restart all
12 needed fresh ray solutions. [Energy and work](restart.csv) include
compilation for the first step. Allocations are cumulative bytes,
distinct from peak resident memory in the archived cost files.

An independent explorer reconstruction reproduced the population
matrix at each endpoint. All 133 radial profiles and 48 scalars at
348 agreed exactly after restart. The public explorer was also
checked against the actual Runs 97 and 98 over checkpoints 346–348
using `scripts/explorer/verify.py`. Those checks covered 455 and 356
frames respectively at the time of retrieval. The live explorer does
not show these offline branches.

Against the [original trajectory](trajectory.csv), maximum absolute
differences at step 348 were 0.000338 K in temperature and
1.36 × 10⁻⁹ in molecular fraction. This comparison includes
both accelerations and a change to the radiation solver. Two steps
do not establish long-term accuracy or a production speedup.

## Separating solver changes

The initial comparison failed because the integrated calculation
did not reproduce every bit of the earlier [prototype](../README.md).
Run 97 used `82909445`. The parent of the integrated solver,
`c65077b5`, also included transient IR energy in the opt-in
thermal correction. Run 97 enabled thermal correction for groups above the IR band.

At step 347 the [differences](cross_build.csv) between the earlier
prototype and the same prototype executed with the newer correction
reach 6.91 × 10⁻¹¹ K in temperature, 6.66 × 10⁻¹⁶ in H₂ fraction
and 1.11 × 10⁻¹² in the controller's previous error. The table
uses the earlier prototype as the reference. The radiation history
is flattened in HDF5 order.

The test runs the integrated calculation first. It then installs
the archived prototype methods only in this process and repeats
the same physical step. Both calculations use the same thermal
correction. The prototype records 35 formal ray sweeps across
12 transfers. HDF5 state, metadata and controller groups agree
exactly with the integrated solver. The configuration records the
explicit flag only for the integrated method.

In an intermediate version the explorer callback assigned to a
captured variable, replacing the step 347 comparison object with
step 348. The HDF5 outputs agreed at equal steps. The corrected
test uses a separate local snapshot and asserts step identity.
The checker verifies the preserved outputs of both attempts against
the rerun.

Restoring just the two archived thermal methods reproduced the
newer result exactly. The test that expected restoration of the
older **build** failed. A separate replay with the precompiled
parent `c65077b5` and its newer thermal recovery reproduced the
earlier precompiled `82909445` prototype exactly. Thus the change
in thermal recovery had no measurable effect here. The different
solver builds still differ slightly. Compilation mode and changes
to solver types were not isolated. The archived comparison checks
thermal recovery within each build and reports the remaining
differences across builds. The final comparison was rerun separately
on the saved files in Julia and independently verified with HDF5.

## Validation scope

The supervisor suite passed 20 tests. The line transfer, verified
table reuse (64), managed workflow (63), solver (12,718) and
production (518) suites passed. These Julia suites ran sequentially
in isolated modules of one single-threaded process. The separate
cold replay used a peak of 6.63 GB including compilation. Step 348
took 29.47 s with reuse and 31.25 s after restart, allocating
751 and 755 MB cumulatively. The ratio of absolute energy imbalance
to escaped line energy was 1.10 × 10⁻⁸ for both.

The initial fresh baseline package build was interrupted before
the solve to bound compilation memory. The identical parent with
its existing cache passed the 12-zone, two-step Eulerian check.
The full repository suite was not run. The previously reported
stellar contraction discrepancies remain open.

## How to reproduce the checks

Use the verification checkout, Python 3.11 or newer and HDF5 tools.
The [incremental archive](restart.tar.xz) supplements the parent
[experiment](../README.md) with checkpoint 348, the archived thermal
mechanism, the two unsuccessful comparisons and the new replays.
The source snapshots under `r97/source` are inputs to the
process-local comparisons. Each Julia method is checked against
the SHA-256 of its file before use. The solver checkout is read only.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/h2/sweep/start
w=$(mktemp -d)
(cd "$p" && shasum -a 256 -c inputs.sha256)
(cd "$p/restart" && shasum -a 256 -c inputs.sha256)
tar -xJf "$p/trials.tar.xz" -C "$w"
tar -xJf "$p/restart/restart.tar.xz" -C "$w"
python3 -B test/check_line_population_restart.py "$w" "$w/check"
for f in restart cross_build trajectory; do cmp "$w/check/$f.csv" "$p/restart/$f.csv"; done
```

For fresh solves set A to the solver checkout above and LIT to the
verified molecular tables. Use Julia 1.12.6 with the archived manifest
in a dedicated solver checkout. Set J to the precompiled parent
`c65077b5`. Run from the verification checkout in the same shell.
The integrated replay used existing dependency caches and no Titan
package image. Compiled code or hardware differences can prevent
exact comparisons to the archive.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export OMP_NUM_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
(cd "$A" && shasum -a 256 -c "$w/environment/solver.sha256")
julia --project="$A" --startup-file=no --compiled-modules=existing -t1 \
  test/line_population_compare.jl "$w/confirmed" "$w/paired/both/trial-347.h5"
mv "$w/cached" "$w/cached-old"
julia --project="$J" --startup-file=no --compiled-modules=existing -t1 \
  test/line_population_trial.jl "$LIT" "$w/r97" "$w/cached" 347 both
mv "$w/confirmed" "$w/archive"
julia --project="$A" --startup-file=no --compiled-modules=existing -t1 \
  test/line_population_restart.jl "$LIT" "$w/r97" \
  "$w/paired/both/trial-347.h5" "$w/confirmed"
python3 -B test/check_line_population_restart.py "$w" "$w/repeat"
cmp "$w/check/cross_build.csv" "$w/repeat/cross_build.csv"
h5diff -q "$w/archive/straight/trial-348.h5" "$w/confirmed/straight/trial-348.h5"
```

Wall time, compilation and cumulative allocation can vary.
