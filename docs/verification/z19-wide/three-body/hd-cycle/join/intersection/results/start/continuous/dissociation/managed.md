# Explicit H₂ spectrum replay

The [thermodynamic test](README.md) used an isolated table substitution
in the older solver. Solver `82909445` can select the 302-level spectrum
from the verified input manifest for a fresh calculation. Run 96 still
uses its original 258 levels. Both use the same 63-level transport subset.
These tests leave the continuous calculation intact.

The [replay](../../../../../../../../../../../test/check_spectrum_replay.jl)
starts from the same step 495 primitives in both cases. It compares every
field and both clock words against independent step 496 trials. On the
normal compiled build, both states agree exactly, including the native
replay following the alternative in one process. Each saved state and
its own configuration also reload exactly. The parent solver `2c52f4c4`
passes the native comparison. This checks implementation equivalence.
The original [limitations](README.md) on interpreting the altered initial
energy and the HD model still apply.

| Input | Central temperature (K) | Normalized time error | Linear iterations |
|---|---:|---:|---:|
| RACPPK | 2629.4164290011495 | 0.8310616643018739 | 148 |
| Dunham | 2630.1571898806615 | 0.8305276218385921 | 138 |

A development preview without the production image failed exact equality
in both states despite matching the above scalars. One displayed component
differed near 1.26 × 10⁻³³. The preview also used different source, so
these data cannot establish the cause of the discrepancies. Never infer
restart identity across builds from the central values alone.

To reproduce, set B to the `82909445` solver checkout with its original
Julia 1.12.6 environment. Set LIT to the same verified input directory
as for the [independent runs](README.md). Run from the verification
checkout.

```bash
set -eo pipefail
p=docs/verification/z19-wide/three-body/hd-cycle/join/intersection/results/start/continuous/dissociation
w=$(mktemp -d)
(cd "$p" && shasum -a 256 -c inputs.sha256)
tar -xJf "$p/cases.tar.xz" -C "$w"
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
(cd "$B" && bin/titan test workflow && julia --startup-file=no --project=. -t1 test/test_h2_spectrum.jl "$LIT")
julia --startup-file=no --compiled-modules=existing --project="$B" -t1 -e \
  'using Titan; @assert Base.isprecompiled(Base.PkgId(Titan));include("test/check_spectrum_replay.jl")' \
  "$LIT" "$w" "$w/check"
```
