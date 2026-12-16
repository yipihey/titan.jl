#!/bin/bash
# Recheck existing stage logs or rebuild from verified native cloud states.
set -euo pipefail
[[ $# == 2 || $# == 3 ]] || { echo 'Expected NEW_OUT RAW or NEW_OUT IV SERIES' >&2; exit 2; }
export PYTHONPATH=test:scripts
export JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_NUM_GC_THREADS=1
export JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=$1
d="$PWD/docs/verification/primordial-cell/stages/refinement/adaptive"
mkdir "$out"
bash test/verify_ion_refine.sh "$out/parent"
if [[ $# == 3 ]]; then
    raw="$out/raw"
    mkdir "$raw"
    j=(julia --startup-file=no --compiled-modules=existing -t1 -O2 --project="$2")
    "${j[@]}" "$2/test/test_local_substeps.jl"
    "${j[@]}" test/ion_adaptive.jl "$3" "$raw/adapt"
    "${j[@]}" test/ion_adaptive.jl --graded "$3" "$raw/quadratic"
    "${j[@]}" test/ion_adaptive.jl --relative "$3" "$raw/relative"
else
    raw=$2
fi
(cd "$raw" && shasum -a 256 -c "$d/raw.sha256")
python3 -B test/check_ion_adaptive.py "$out/parent" "$raw/adapt" "$raw/quadratic" "$raw/relative" "$out/results"
cmp "$raw/quadratic/rejected.csv" "$d/rejected.csv"
for name in summary differences; do
    cmp "$d/$name.csv" "$out/results/$name.csv"
done
