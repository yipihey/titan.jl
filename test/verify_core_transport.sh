#!/usr/bin/env bash
# Recheck archived full cloud calculations or repeat them against the
# same pinned checkpoint. A fresh benchmark has different timings.
set -euo pipefail
[[ $# == 2 || $# == 7 ]] || { echo 'Expected SOLVER NEW_OUT [RAY_SOLVER TABLES CLOUD_ROOT PIN SCHEDULE]' >&2; exit 2; }
export PYTHONPATH=test:scripts JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$1")
v=docs/verification/z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292
d="$v/turn/mass"
out=$2
original="$out/original"
trial="$out/trial"
mkdir "$out"
mkdir "$original" "$trial"
(cd "$d" && shasum -a 256 -c archive.sha256)
xz -dc -T1 "$d/trials.tar.xz" | tar -xf - -C "$original" ref x8 x32
"${j[@]}" test/test_ir_piece_storage.jl
if [[ $# == 7 ]]; then
    line_pairs="$out/lines"
    julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$3" \
        test/bench_core_lines.jl "$5" "$1" "$4" "$line_pairs" 4 \
        "$v/leg" 291 "$original/x8" 299 "$original/x32" 323
    for n in 8 32; do
        "${j[@]}" test/bench_core_transport.jl "$v/leg" "$original/x$n" 291 "$((291+n))" "$trial/bench$n.csv"
    done
    mkdir "$trial/packed"
    for dir in "$trial" "$trial/packed"; do
        cp -R "$original/ref" "$dir/ref"
        opts=(-L scripts/ir_refine_restart.jl -L scripts/mixed_energy_observer.jl -L scripts/observe_hot_stages.jl)
        if [[ "$dir" == "$trial/packed" ]]; then opts+=(-L scripts/ir_storage_trial.jl); fi
        "${j[@]}" "${opts[@]}" -L test/profile_core_transport.jl scripts/ir_mixed_trial.jl \
            "$dir/ref/steps.csv" 8 "${@:4}" "$v/leg/checkpoint-291" 299 "$dir/x8"
    done
else
    line_pairs="$d/transport/lines"
    (cd "$d/transport" && shasum -a 256 -c archive.sha256)
    xz -dc -T1 "$d/transport/trials.tar.xz" | tar -xf - -C "$trial"
fi
python3 -B test/check_core_transport.py "$original" "$trial" "$line_pairs" "$out/results"
for dir in "$trial" "$trial/packed"; do
    "${j[@]}" test/check_ir_mixed_history.jl "$v/leg" "$dir/x8" 291 299 "$dir/history.csv"
done
cmp "$trial/history.csv" "$trial/packed/history.csv"
if [[ $# == 2 ]]; then
    diff -r "$d/transport/results" "$out/results"
fi
