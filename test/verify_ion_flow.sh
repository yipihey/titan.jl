#!/bin/bash
# Archive check, optionally with a complete one-thread rebuild.
set -euo pipefail
[[ $# == 1 || $# == 2 ]] || { echo 'Expected NEW_OUT [IV]' >&2; exit 2; }
export PYTHONPATH=test:scripts JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=$1
d=docs/verification/primordial-cell/stages/flow
cloud=docs/verification/z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/turn/mass/transport/coupled
mkdir "$out"
mkdir "$out/trials"
(cd "$cloud" && shasum -a 256 -c archive.sha256)
(cd "$d" && shasum -a 256 -c archive.sha256)
xz -T1 -dc "$cloud/pairs.tar.xz" | tar -xf - -C "$out" original profiles
xz -T1 -dc "$d/trials.tar.xz" | tar -xf - -C "$out/trials"
xz -T1 -dc "$d/fixed.tar.xz" | tar -xf - -C "$out/trials"
if [[ $# == 2 ]]; then
    j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$2")
    fresh="$out/fresh"
    mkdir "$fresh"
    "${j[@]}" "$2/test/test_reacting_flow.jl"
    levels=(1 2 4 8 16)
    "${j[@]}" test/ion_flow.jl "$out/original" "$fresh" control "${levels[@]}"
    "${j[@]}" test/ion_flow.jl "$out/original" "$fresh" fixed1 fixed4 fixed16
    "${j[@]}" test/ion_flow_balance.jl "$out/original" "$fresh" "$fresh/charges.csv" "${levels[@]}"
    diff -r "$out/trials" "$fresh"
    for mode in save resume; do
        "${j[@]}" test/ion_flow_restart.jl "$out/original" "$out/split" "$mode"
    done
    cmp "$out/split/transport.toml" "$d/checkpoint-295/transport.toml"
    for table in states work; do
        { cat "$out/split/first/$table.csv"; tail -n +2 "$out/split/last/$table.csv"; } |
            cmp - "$fresh/4/$table.csv"
    done
fi
python3 -B test/check_ion_flow.py "$out/original" "$out/trials" "$out/results"
python3 -B test/plot_ion_flow.py "$out/results"
diff -r "$d/results" "$out/results"
