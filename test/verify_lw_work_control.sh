#!/bin/bash
# Verify the archived step-control trials or repeat them in fresh processes.
set -euo pipefail
[[ $# == 1 || $# == 2 || $# == 7 ]] || {
    echo 'Expected NEW_DIR [DIRECTIONS [LW TABLES RUN PIN SCHEDULE]]' >&2
    exit 2
}
export PYTHONPATH=test:scripts
export JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_NUM_GC_THREADS=1
export JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=$1
span="$out/span"
d=docs/verification/lw-predictor/stage/lines/span/control
j=(julia --startup-file=no --compiled-modules=existing -t1 -O2)
mkdir "$out"
bash test/verify_lw_span.sh "$span"
if [[ $# == 7 ]]
then
    origin=docs/verification/z19-ion-secant/characteristics/coupled/restart/through200/checkpoint-199
    # Define the binding before the instrumented method is installed.
    # This avoids a Julia 1.12 warning without editing the archived driver.
    echo 'function work_window end' > "$out/declare.jl"
    for name in sum peak half early
    do
        first=213 last=216 mode=$name parent="$span/d1"
        if [[ $name == early ]]
        then
            first=203 last=213 mode=peak parent="$span/parent/d1"
        fi
        sha=$(cat "$parent/checkpoint-$((first-1))/sha256")
        "${j[@]}" --project="$3" -L "$out/declare.jl" -L scripts/lw_work_control.jl \
            scripts/cloud_lw_native.jl "$4" "$5" "$6" "$7" "$parent" "$out/$name" \
            "$first" "$last" "$origin" "$sha" 1 "$mode" "$span/d1/steps.csv" > "$out/$name.log"
    done
else
    tar -xzf "$d/trials.tar.gz" -C "$out"
fi
results="$out/results"
python3 -B test/check_lw_work_control.py "$span" "$out" "$results"
for name in stages profiles allowances infrared centre controller exposure prediction guard attempts
do
    cmp "$d/$name.csv" "$results/$name.csv"
done
if [[ $# != 7 ]]
then
    cmp "$d/work.csv" "$results/work.csv"
    cmp "$d/summary.csv" "$results/summary.csv"
fi
if [[ $# -ge 2 ]]
then
    for name in sum peak half early
    do
        parent="$span/d1" prior=212
        if [[ $name == early ]]
        then
            parent="$span/parent/d1" prior=202
        fi
        last=$(tail -1 "$out/$name/steps.csv" | cut -d, -f1)
        "${j[@]}" --project="$2" test/check_typed_rays.jl "$parent" "$out/$name" \
            "$prior" "$last" "$results/$name.csv"
        cmp "$d/$name.csv" "$results/$name.csv"
    done
fi
