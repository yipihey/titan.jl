#!/bin/bash
# Recheck all recorded trajectories and optionally regenerate them.
set -euo pipefail
[[ $# == 3 || $# == 4 ]] || { echo 'Expected SERIES ROOT NEW_OUT [IV]' >&2; exit 2; }
export PYTHONPATH=test:scripts JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=$3
d=docs/verification/primordial-cell/stages/motion
mkdir "$out"
bash test/verify_ion_thermal.sh "$out/parent"
mkdir "$out/recorded"
(cd "$d" && shasum -a 256 -c archive.sha256)
xz -dc -T1 "$d/trials.tar.xz" | tar -xf - -C "$out/recorded"
if [[ $# == 4 ]]; then
    j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$4")
    "${j[@]}" "$4/test/test_reacting_shells.jl"
    mkdir "$out/fresh"
    for mode in hermite linear spline; do
        "${j[@]}" test/ion_motion.jl "$1" "$2" "$out/fresh/shell-$mode" "$mode" \
            1 2 4 8 16 32 64 128 256 512 1024
    done
    diff -r "$out/recorded" "$out/fresh"
fi
python3 -B test/check_ion_motion.py "$1" "$2" "$out/parent/recorded" "$out/recorded" "$out/results"
python3 -B test/plot_ion_motion.py "$out/recorded" "$out/results/velocity.svg"
for file in endpoints.csv summary.csv turns.csv velocity.svg; do
    cmp "$d/$file" "$out/results/$file"
done
