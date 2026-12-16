#!/bin/bash
set -euo pipefail
[[ $# == 6 ]] || { echo "Expected LW TABLES RUN PIN SCHEDULE NEW_OUT" >&2; exit 2; }
export PYTHONPATH=test:scripts
export JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_NUM_GC_THREADS=1
export JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
j=(julia --startup-file=no --compiled-modules=existing -t1 -O2 --project="$1")
inputs=("$2" "$3" "$4" "$5")
out=$6
d=docs/verification/lw-predictor/stage
start=docs/verification/z19-ion-secant/characteristics/coupled/restart/through200
origin="$start/checkpoint-199"
mkdir "$out"
tar -xzf "$d/live.tar.gz" -C "$out" warm
replay_budget() {
    local parent=$1 first=$2 last=$3 dest=$4
    local sha
    sha=$(cat "$parent/checkpoint-$((first-1))/sha256")
    "${j[@]}" -L test/test_lw_budget_restart.jl scripts/cloud_lw_native.jl \
        "${inputs[@]}" "$parent" "$dest" "$first" "$last" "$origin" "$sha" "$out/warm"
}
replay_budget "$start" 200 202 "$out/all"
replay_budget "$start" 200 200 "$out/start"
replay_budget "$out/start" 201 201 "$out/second"
replay_budget "$out/second" 202 202 "$out/third"
python3 -B test/check_lw_budget_restart.py "$out/warm" "$out"
cmp "$d/budget.csv" "$out/all/budget.csv"
