#!/bin/bash
# Compare stored live solves, or repeat the integrations in two processes.
set -euo pipefail
[[ $# == 1 || $# == 6 ]] || { echo "Expected NEW_OUT [LW TABLES RUN PIN SCHEDULE]" >&2; exit 2; }
export PYTHONPATH=test:scripts
export JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_NUM_GC_THREADS=1
export JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=$1
d=docs/verification/lw-predictor/stage
mkdir "$out"
tar -xJf "$d/live.tar.xz" -C "$out" warm
if [[ $# == 6 ]]
then
    parent=docs/verification/z19-ion-secant/characteristics/coupled/restart/through200
    origin="$parent/checkpoint-199"
    sha=29991aa17f8c98eafa421bc21e0d72b45bae635536b65f90809e5704ead8bd26
    j=(julia --startup-file=no --compiled-modules=existing -t1 -O2 --project="$2"
       -L scripts/lw_budget_restart.jl scripts/cloud_lw_native.jl "$3" "$4" "$5" "$6")
    "${j[@]}" "$parent" "$out/whole" 200 202 "$origin" "$sha" > "$out/whole.log"
    cp "$out/whole/checkpoint-200/sha256" "$out/parent.sha256"
    "${j[@]}" "$out/whole" "$out/resume" 201 202 "$origin" "$(cat "$out/parent.sha256")" > "$out/resume.log"
else
    tar -xJf "$d/integrated/steps.tar.xz" -C "$out"
fi
python3 -B test/check_integrated_lw.py "$out/warm" "$out" 202
cmp "$d/integrated/confirmed.csv" "$out/confirmed-202.csv"
