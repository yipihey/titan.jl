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
digest=9e2c1cc9f1009edfda850e8e4d81b32fdea398fa21f168858df9d02a0a5a8920
echo "$digest  $d/trials.tar.xz" | shasum -a 256 -c -
mkdir "$out"
mkdir "$out/recorded"
tar -xJf "$d/trials.tar.xz" -C "$out/recorded"
if [[ $# == 3 ]]; then
    julia --startup-file=no --compiled-modules=existing -t1 -O2 --project="$3" \
        test/lw_cell_lag.jl "$1" "$out/fresh"
    diff -r "$out/recorded" "$out/fresh"
fi
python3 -B test/check_lw_cell_lag.py "$1" "$out/recorded" "$out/summary.csv"
cmp "$d/summary.csv" "$out/summary.csv"
