#!/bin/bash
# Verify the saved refinement. Optionally regenerate it from native states.
set -euo pipefail
[[ $# == 1 || $# == 3 ]] || { echo 'Expected NEW_OUT [IV SERIES]' >&2; exit 2; }
export PYTHONPATH=test:scripts
export JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_NUM_GC_THREADS=1
export JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=$1
d=docs/verification/primordial-cell/stages
digest=d7a9aae2bd3c7c44d13e7ce7fc285eb8dae32b34a91de0a3add8151fd6d0a731
echo "$digest  $d/refinement/trials.tar.xz" | shasum -a 256 -c -
mkdir "$out"
tar -xJf "$d/trials.tar.xz" -C "$out" candidate
gzip -dc "$d/cells.csv.gz" > "$out/cells.csv"
tar -xJf "$d/refinement/trials.tar.xz" -C "$out"
if [[ $# == 3 ]]; then
    j=(julia --startup-file=no --compiled-modules=existing -t1 -O2 --project="$2")
    "${j[@]}" test/ion_refine.jl "$3" "$out/cells.csv" "$out/new"
    diff -r "$out/refined2" "$out/new"
    "${j[@]}" test/ion_substeps.jl "$3" "$out/fine"
    diff -r "$out/refstep" "$out/fine"
fi
python3 -B test/check_ion_refine.py "$out/candidate" "$out/cells.csv" \
    "$out/refined2" "$out/refstep" "$out/results"
for name in summary steps; do
    cmp "$d/refinement/$name.csv" "$out/results/$name.csv"
done
