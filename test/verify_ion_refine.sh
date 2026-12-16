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
digest=86358a3d24a3cfe2459547fcfd4179abfd99c59182f173cc4486621896907c86
echo "$digest  $d/refinement/trials.tar.gz" | shasum -a 256 -c -
mkdir "$out"
tar -xzf "$d/trials.tar.gz" -C "$out" candidate
gzip -dc "$d/cells.csv.gz" > "$out/cells.csv"
tar -xzf "$d/refinement/trials.tar.gz" -C "$out"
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
