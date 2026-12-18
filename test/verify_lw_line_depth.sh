#!/bin/bash
# Replay both recorded histories or integrate the same two cloud windows.
set -euo pipefail
[[ $# == 1 || $# == 6 ]] || { echo "Expected NEW_OUT [LW TABLES RUN PIN SCHEDULE]" >&2; exit 2; }
export PYTHONPATH=test:scripts
export JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_NUM_GC_THREADS=1
export JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=$1
stage=docs/verification/lw-predictor/stage
d="$stage/lines"
mkdir "$out"
tar -xJf "$stage/integrated/steps.tar.xz" -C "$out" whole
if [[ $# == 6 ]]
then
    parent=docs/verification/z19-ion-secant/characteristics/coupled/restart/through200
    origin="$parent/checkpoint-199"
    sha=29991aa17f8c98eafa421bc21e0d72b45bae635536b65f90809e5704ead8bd26
    for n in 1 2
    do
        julia --startup-file=no --compiled-modules=existing -t1 -O2 --project="$2" \
            -L scripts/lw_line_depth.jl scripts/cloud_lw_native.jl "$3" "$4" "$5" "$6" \
            "$parent" "$out/d$n" 200 202 "$origin" "$sha" "$n" > "$out/d$n.log"
    done
else
    tar -xJf "$d/pair.tar.xz" -C "$out"
fi
python3 -B test/check_lw_line_depth.py "$out/whole" "$out" "$out/results"
python3 -B test/plot_lw_line_depth.py "$out" "$out/results/convergence.svg"
cmp "$d/convergence.svg" "$out/results/convergence.svg"
for name in stages profiles
do
    cmp "$d/$name.csv" "$out/results/$name.csv"
done
if [[ $# == 1 ]]
then
    cmp "$d/work.csv" "$out/results/work.csv"
fi
