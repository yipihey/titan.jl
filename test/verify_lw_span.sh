#!/bin/bash
# Rebuild the results from the saved runs. Optionally repeat the
# two integrations in sequence and verify against the same tables.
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
r=docs/verification/z19-ion-secant/characteristics/coupled/restart
d=docs/verification/lw-predictor/stage/lines
s="$d/span"
j=(julia --startup-file=no --compiled-modules=existing -t1 -O2)
mkdir "$out"
bash test/verify_lw_line_depth.sh "$out/parent"
if [[ $# == 7 ]]
then
    origin="$r/through200/checkpoint-199"
    for n in 1 2
    do
        prior="$out/parent/d$n"
        sha=$(cat "$prior/checkpoint-202/sha256")
        "${j[@]}" --project="$3" -L scripts/lw_line_depth.jl scripts/cloud_lw_native.jl \
            "$4" "$5" "$6" "$7" "$prior" "$out/d$n" 203 216 "$origin" "$sha" "$n" > "$out/d$n.log"
    done
else
    tar -xJf "$s/pair.tar.xz" -C "$out"
fi
results="$out/results"
python3 -B test/check_lw_line_span.py "$out/parent" "$out" "$results"
for name in stages profiles allowances infrared centre turnover controller
do
    cmp "$s/$name.csv" "$results/$name.csv"
done
if [[ $# != 7 ]]
then
    cmp "$s/work.csv" "$results/work.csv"
    cmp "$s/summary.csv" "$results/summary.csv"
fi
if [[ $# -ge 2 ]]
then
    for n in 1 2
    do
        "${j[@]}" --project="$2" test/check_typed_rays.jl \
            "$r/through200" "$out/parent/d$n" 199 202 "$results/early$n.csv"
        "${j[@]}" --project="$2" test/check_typed_rays.jl \
            "$out/parent/d$n" "$out/d$n" 202 216 "$results/rays$n.csv"
        for name in early rays
        do
            cmp "$s/$name$n.csv" "$results/$name$n.csv"
        done
    done
fi
