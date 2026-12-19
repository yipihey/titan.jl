# Managed continuation across the H₂ sweep change

The optimized solver B reproduced the first two steps of Run 104
from its parent, Run 103 at step 1862. A second execution of B
stopped after one step, then resumed in a fresh Julia process.
The [work comparison](work.csv) shows one extra H₂ solve at 1864.
The restarted solver made six transfers and had no cache hit. The
direct solver made five transfers and reused one field. The experiments occupy separate directories and are
excluded from the continuous cloud history.

## What matched

The direct branch and the original solver D used the same parent,
committed checkpoint, configuration, boundary, manifest, Julia version
and thread count. At each of 1862, 1863 and 1864 the comparison checked
HDF5 headers and data, including the two clock words, radiation histories,
chemical populations and controller state. It also checked the seven
per-step ledgers, including the locations and values of the maximum
error estimates. The solver and Explorer performance comparisons omit
wall time. The Explorer profile values, field definitions and scalar
histories agreed. The reference run was still advancing, so we read only
its committed prefix.

Step 1863 used 11 accepted Newton iterations and 89 GMRES iterations.
Step 1864 used 11 and 97. In the restart comparison the work check allows
one additional H₂ computation in place of a cache hit on the first
resumed step. The test ends at that resumed step. Longer restarts remain to be checked. As a negative control,
the same reference comparison rejected the earlier
[modified Lyman–Werner arithmetic](../../../photosphere/transport/lw/compiled/README.md)
at the conservation ledger.

For B the workflow, two-step Eulerian run and status check passed, as
did 12,778 solver checks, 518 production checks and 64 exact reuse checks.
The [single-step timings](../README.md) and a [longer interval](../../upstream/stages/README.md)
test other parts of the accretion regime. They provide no guarantee
about performance or accuracy in later stellar phases.

## Reproduce

Use the [parent environment](../README.md) with solver B at
`90b34bd95d21c8233e516d23824f4ca0f993616b` and the original D at
`fd831f992e68da368b9c986de41b22e928c1544f`. Use the same Run 103
directory referenced by Run 104. The checker compares provenance
including the parent path. Set LIT to the verified input tables and
start in the verification checkout.

```sh
set -eu
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1 PYTHONPATH=test:scripts
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/accretion/precision/overlap/front/bins/restart
w=$(mktemp -d)
test "$(git -C "$B" rev-parse HEAD)" = 90b34bd95d21c8233e516d23824f4ca0f993616b
test -z "$(git -C "$B" status --porcelain)"
(
  cd "$B"
  bin/titan run eulerian --out "$w/small" --nz 12 --steps 2 --existing-cache
  bin/titan status "$w/small"
  bin/titan test workflow
  bin/titan test solver
  bin/titan test production
  julia --startup-file=no --compiled-modules=existing --project="$B" -O2 -t1 test/test_h2_reuse.jl "$LIT"
  set -- --wall 3600 --h2-tables "$LIT" --existing-cache --every 1 --snap 1 --until 3.15576e14
  bin/titan branch "$RUN103" --out "$w/direct" --steps 2 "$@"
  bin/titan branch "$RUN103" --out "$w/split" --steps 1 "$@"
  bin/titan resume "$w/split" --steps 1 "$@"
)
python3 -B -m unittest test_cloud_resume
python3 -B scripts/check_cloud_resume.py "$w/direct" "$w/split" --reference "$RUN104" > "$w/work.csv"
cmp "$w/work.csv" "$d/work.csv"
```
