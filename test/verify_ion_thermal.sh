#!/bin/bash
# With IV and SERIES regenerate the fixed-energy experiments.
set -euo pipefail
[[ $# == 1 || $# == 3 ]] || { echo 'Expected NEW_OUT [IV SERIES]' >&2; exit 2; }
export PYTHONPATH=test:scripts
export JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_NUM_GC_THREADS=1
export JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=$1
d=docs/verification/primordial-cell/stages/energy
mkdir "$out"
bash test/verify_ion_refine.sh "$out/parent"
mkdir "$out/recorded"
(cd "$d" && shasum -a 256 -c archive.sha256)
tar -xJf "$d/trials.tar.xz" -C "$out/recorded"
if [[ $# == 3 ]]; then
    j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$2")
    fresh="$out/fresh"
    mkdir "$fresh"
    "${j[@]}" "$2/test/test_local_energy.jl"
    "${j[@]}" test/ion_thermal.jl "$3" "$fresh/energy"
    "${j[@]}" test/ion_thermal.jl --internal "$3" "$fresh/inside"
    "${j[@]}" test/ion_midpoint_energy.jl "$3" "$fresh/arithmetic"
    "${j[@]}" test/ion_internal_scan.jl "$3" "$fresh/scan"
    diff -r "$out/recorded" "$fresh"
fi
python3 -B test/check_ion_thermal.py "$out/parent" "$out/recorded" "$out/results"
for name in cool states forces scan; do
    cmp "$d/$name.csv" "$out/results/$name.csv"
done
