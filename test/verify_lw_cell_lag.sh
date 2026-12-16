#!/bin/bash
# With a molecular-inventory checkout, recompute all local solutions.
set -euo pipefail
[[ $# == 2 || $# == 3 ]] || { echo 'Expected SERIES NEW_OUT [IV]' >&2; exit 2; }
export PYTHONPATH=test:scripts
export JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_NUM_GC_THREADS=1
export JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=$2
d=docs/verification/lw-predictor/cell-lag
digest=b319fc882eca1c4c7ca8e6bb8f36a31a7e7fe2551612489e4b621a45cef5357e
echo "$digest  $d/trials.tar.gz" | shasum -a 256 -c -
mkdir "$out"
mkdir "$out/recorded"
tar -xzf "$d/trials.tar.gz" -C "$out/recorded"
if [[ $# == 3 ]]; then
    julia --startup-file=no --compiled-modules=existing -t1 -O2 --project="$3" \
        test/lw_cell_lag.jl "$1" "$out/fresh"
    diff -r "$out/recorded" "$out/fresh"
fi
python3 -B test/check_lw_cell_lag.py "$1" "$out/recorded" "$out/summary.csv"
cmp "$d/summary.csv" "$out/summary.csv"
