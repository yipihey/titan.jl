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

## Verified continuation from the cloud

[Checkpoints and ledgers](continuation.tar.xz) · [Digest](continuation.sha256)

The first three checkpoints of the independent Run 97 comparison
(`third` in this archive) match both an uninterrupted two-step run
and a run stopped after one step and resumed in a fresh Julia process.
The initial state starts at time zero on 101 shells. Accepted durations
are 2 and 3 million seconds. Both clocks, the controller, fields,
chemistry, line populations and angular history agree exactly. The
radiation and line budgets, diagnostics and conservation ledgers
match byte for byte between the two short runs. The second step uses
three transfers and one cache reuse in the uninterrupted calculation
and four transfers in the restarted one. Exclude those two counts
and wall time when comparing the solver ledgers. The cold process
spent 91.3 s on step 1 including compilation and 6.88 s on step 2.
Peak resident memory for the uninterrupted process was 3.39 GB.
This is a startup check only.

The solver build passed all 12,691 solver checks, 63 workflow
checks, 28 level and derivative checks and 19 supervisor checks. At
reduced optimization without the package image, six allocation tests
reported 128 bytes instead of zero. All six passed at normal optimization.
Use one Julia thread with single-threaded libraries as above.

```bash
(cd "$p" && shasum -a 256 -c continuation.sha256)
v=$(mktemp -d)
tar -xJf "$p/continuation.tar.xz" -C "$v"
for name in split142 third; do
    cmp "$v/two142/config.toml" "$v/$name/config.toml"
    for n in 0 1 2; do
        file="ck/ck_00000000$n.h5"
        h5diff -q "$v/two142/$file" "$v/$name/$file"
    done
done
for f in diagnostics conservation h2_stages radiation_budget radiation_midpoints; do
    cmp "$v/two142/$f.csv" "$v/split142/$f.csv"
done
cut -d, -f1-10,14 "$v/two142/solver.csv" > "$v/control.csv"
cut -d, -f1-10,14 "$v/split142/solver.csv" | cmp - "$v/control.csv"
```

To repeat the short runs in the clean solver checkout use the full
argument lists from each `provenance.json`. Substitute local directories
for `--out` and `--h2-tables`. After the one-step run use

```bash
bin/titan resume "$SPLIT" --existing-cache --steps 1 --every 1 --snap 1 \
  --until 3.15576e14 --h2-tables "$LIT"
```

Run 97 uses the same cloud settings as Run 96 with `--h2-spectrum racppk`
on the later solver build. Its provenance records that build and every
input. The full thermodynamic spectrum is set before initialization.
No checkpoint from a different physical model was used.
