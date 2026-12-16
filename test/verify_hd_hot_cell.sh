#!/bin/bash
# Check archived cells. With IV, rebuild each rate policy in a fresh process.
set -euo pipefail
[[ $# == 1 || $# == 2 ]] || { echo 'Expected NEW_OUT [IV]' >&2; exit 2; }
export PYTHONPATH=test:scripts
export JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_NUM_GC_THREADS=1
export JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=$1
d=docs/verification/primordial-cell/stages/hd
cloud=docs/verification/z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/turn/mass/transport/coupled
mkdir "$out"
mkdir "$out/trials"
(cd "$cloud" && shasum -a 256 -c archive.sha256)
(cd "$d" && shasum -a 256 -c archive.sha256)
xz -T1 -dc "$cloud/pairs.tar.xz" | tar -xf - -C "$out" original profiles
xz -T1 -dc "$d/trials.tar.xz" | tar -xf - -C "$out/trials"
if [[ $# == 2 ]]; then
    mkdir "$out/fresh"
    for mode in native keep_forward keep_reverse; do
        julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$2" \
            test/hd_hot_cell.jl "$mode" "$out/original" "$out/fresh/$mode"
    done
    diff -r "$out/trials" "$out/fresh"
fi
python3 -B test/check_hd_hot_cell.py "$out" "$out/trials" "$out/results"
diff -r "$d/results" "$out/results"
