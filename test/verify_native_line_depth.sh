#!/bin/bash
# Recheck recorded states with Python, or generate three new integrations
# on the typed solver with independent one-thread Julia processes.
set -euo pipefail
[[ $# == 1 || $# == 5 ]] || { echo "Expected NEW_OUT [DIRECTIONS TABLES RUN PIN]" >&2; exit 2; }
export PYTHONPATH=test:scripts
export JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_NUM_GC_THREADS=1
export JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=$1
d=docs/verification/lw-predictor/stage/lines/native
mkdir "$out"
if [[ $# == 5 ]]
then
    j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$2"
       test/native_line_depth.jl "$3" "$4" "$5")
    cp "$4/ck/ck_00000021"{4,5}.h5 "$out"
    "${j[@]}" "$out/direct"
    "${j[@]}" "$out/tight1" secant 10
    "${j[@]}" "$out/tight2" secant2 10
else
    tar -xzf "$d/steps.tar.gz" -C "$out"
fi
python3 -B test/check_native_line_depth.py "$out" "$out/results"
for name in profiles energy
do
    cmp "$d/$name.csv" "$out/results/$name.csv"
done
