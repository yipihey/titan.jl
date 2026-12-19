# Compiled Lyman–Werner arithmetic and restart check

The opt-in MG6 change on `science-lw-precision`, commit
`512aef7300611d197c08b244e9d91ac8f3d2a985`, reproduced the
[isolated experiment](../README.md) at the accretion shock. The live
lineage through step 2060 uses the earlier solver. These checks are
separate experiments.

At two and eight subdivisions of the interval ending at 1948, all 20
stage checkpoints had matching HDF5 schemas and values. Nine CSV ledgers
per subdivision agreed byte for byte. The [schedule](schedule.csv)
also matched after excluding wall time, allocation and peak RSS. The
independent residual analysis reproduced every table. The strong
improvement in local radiation balance therefore survives compilation.

For a managed branch from Run 103 at 1862 we compared two accepted
steps with one step followed by a fresh process for the second.
The [work table](work.csv) records an extra H₂ transfer in place of
one cache reuse at 1864. Both executions gave equal checkpoint data,
step estimates including the peak locations, conservation ledgers,
explorer profiles, accepted timesteps and iterative solver counts.

This agreement is between executions of the **same revision**.
The two steps used 190 GMRES iterations versus 186 in Run 104.
The second timestep changed by about 5.87 × 10⁻⁸ s. There is no
demonstrated speedup or test of irradiation by an ionizing star here.
For the same reason, keep the original solver revision when resuming
the live run.

## Reproduce

Use Julia 1.12.6, one thread, the pinned Manifest, a clean K checkout
of the commit above, and the verification checkout for the comparison
scripts. Set LIT to the original H₂ tables, R103 to the managed run
ending at 1862 and w to a fresh workspace. Restore input and held from
[the parent archive](../../README.md) and full and measure from the
[isolated experiment](../README.md) under w. Use the original
archive digests there. The workflow check, two-step Eulerian run
with status inspection, 12,784 solver assertions and 518 production
assertions passed before the comparisons.

```sh
set -eu
export PYTHONPATH=test:scripts
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/accretion/precision/overlap/photosphere/transport/lw/compiled
test "$(git -C "$K" rev-parse HEAD)" = 512aef7300611d197c08b244e9d91ac8f3d2a985
test -z "$(git -C "$K" status --porcelain)"
(
  cd "$K"
  bin/titan test workflow
  bin/titan run eulerian --out "$w/eulerian" --nz 12 --steps 2 --existing-cache
  bin/titan status "$w/eulerian"
  bin/titan test solver
  bin/titan test production
)
julia --startup-file=no --compiled-modules=existing --project="$K" -O2 -t1 - \
  "$LIT" "$w/input" "$w/candidate" <<'JL'
include("test/shock_transport_window.jl")
@assert Titan.ModelAtom.COMPENSATED_LINE_GROUPS==1:3
observe_lines()
Base.invokelatest(refine_window,ARGS...,1947,1948,32,[2,8];control=false,radiation_budget=true,observe_step=capture)
JL
python3 -B test/check_stage_replay.py "$w/full" "$w/candidate" "$w/schedule.csv" 1947 2 8
cmp "$d/schedule.csv" "$w/schedule.csv"
python3 -B test/check_lw_compensation.py "$w/input" "$w/held" "$w/candidate" "$w/rebuilt" 2 8
diff -r "$w/measure" "$w/rebuilt"
(
  cd "$K"
  set -- --wall 3600 --h2-tables "$LIT" --existing-cache --every 1 --snap 1 --until 3.15576e14
  bin/titan branch "$R103" --out "$w/direct" --steps 2 "$@"
  bin/titan branch "$R103" --out "$w/split" --steps 1 "$@"
  bin/titan resume "$w/split" --steps 1 "$@"
)
python3 -B scripts/check_cloud_resume.py "$w/direct" "$w/split" > "$w/work.csv"
cmp "$d/work.csv" "$w/work.csv"
```

The restored local supplement `compiled-1948.tar.xz` contains candidate
and rebuilt. Its 3,552,836 bytes have SHA-256
`0b766cc4f1be455ffb70125e134f6c5ad9ddf3b059f7eaf8112ae57507b673f6`.
The extracted files were compared with the originals and the schedule
check was rerun on the extracted stages.
