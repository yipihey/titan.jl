# Managed restart across an expensive accretion step

The four-step branch and its independent two-step plus two-step
continuation agreed **at every checkpoint**, including a restart just
before step 1775. Both used the same Julia package image. A separate
control started from the same parent while that image was being built.
It already differed at step 1773, before any restart.

[Accepted work](work.csv) · [Starting checkpoint and ledgers](records.tar.xz) ·
[Checksums](checksums.sha256) · [Original branch](../README.md)

## What was compared

Both branches use solver `7c9555731060fcfd8f68859959f830eacdd18114`
with compensated atomic lines enabled. The original step 1772 is from
Run 102. Its input file checksum starts with `1d61ef25ea9a9387`.
The numerical option changes the serialized configuration. The initial
state, controller and metadata groups in the HDF5 file agreed exactly
with the source, including the two clock words and the next proposal.

For the matched test the verifier checked five HDF5 schemas, datasets
and attributes, solver and stage ledgers, radiation budgets and midpoint
tests, both clock words and the explorer files. On step 1775 a fresh
transfer replaced one cache hit. The total number of field requests
and all numerical iteration counts agreed. The verifier excludes wall
times. It requires identical physical snapshots and CSV values.

| Step | GMRES from source | GMRES with image | GMRES split with image | Newton with image |
|---|---:|---:|---:|---:|
| 1773 | 80 | 80 | 80 | 11 |
| 1774 | 89 | 75 | 75 | 12 |
| 1775 | 72 | 77 | 77 | 12 |
| 1776 | 116 | 100 | 100 | 14 |

The archived `full` run started before the image was ready. The
`warm` and `split` workers loaded the same Titan dynamic library,
checked in each running process. All used Julia 1.12.6 and one thread,
including BLAS. The source and image runs agreed on the initial HDF5
contents. At 1773 they differed in radiation energy, flux and low
density words. At 1774 they still had equal clocks. The maximum absolute
temperature difference was 4.37 × 10⁻¹¹ K or less. At 1775 and 1776
the image run's clocks differed from the source run's by −129.33 and
+22.52 ns. Those later states cannot be compared as simultaneous.
The comparison bounds neither the accumulated trajectory difference
nor sensitivity to other build environments.

At 1775 the original Run 102 used 21 Newton iterations at the midpoint
and nine at the endpoint. The controller limited the next proposal
to 16/21 of the accepted duration. Both precision runs needed six
iterations at each stage. Their next duration was about 47,158 s
compared with 33,868 s originally. The solver can therefore change
its time sampling even when local state differences are small. These
are independent numerical trials. They are separate from the continuous
Run 102 results.

## Reproduce

Use the verification checkout, a separate solver checkout `$P` at the
revision above, the matching Julia environment, external molecular data
under `$LIT`, Python 3.12 and HDF5 command-line tools. The archive
contains the actual parent and raw tables for all three calculations.
The larger output checkpoints are generated during the test.

```sh
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/accretion/restart
w=$(mktemp -d)
(cd "$d" && shasum -a 256 -c checksums.sha256)
tar -xJf "$d/records.tar.xz" -C "$w"
cmp "$P/Manifest.toml" "$w/original/Manifest.toml"
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export JULIA_IMAGE_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
julia --project="$P" --startup-file=no -t1 -e 'using Titan'
run_titan_check() {
    "$P/bin/titan" "$@" --existing-cache --h2-tables "$LIT" \
      --snap 1 --every 1 --until 3.15576e14
}
run_titan_check branch "$w/original" --out "$w/continuous" --compensated-atomic-lines --steps 4
run_titan_check branch "$w/original" --out "$w/restarted" --compensated-atomic-lines --steps 2
run_titan_check resume "$w/restarted" --steps 2
python3 -B scripts/check_cloud_resume.py "$w/continuous" "$w/restarted" > "$w/work.csv"
cmp "$w/work.csv" "$d/work.csv"
```

The first test compares the two new runs on the current machine. The
last command additionally compares the recorded iteration counts and
durations against this particular build. Keep compilation and library
settings fixed. The option `--existing-cache` alone permits either
loading mode. Later versions of the supervisor record the mode for
exact continuation. The original launcher is part of the provenance
of these runs.
