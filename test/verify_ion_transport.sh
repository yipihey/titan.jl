#!/bin/bash
# Audit archived six-group cloud states or reproduce all comparisons.
set -euo pipefail
[[ $# == 1 || $# == 3 ]] || { echo 'Expected NEW_OUT [IV TABLES]' >&2; exit 2; }
export PYTHONPATH=test:scripts JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=$1
d=docs/verification/primordial-cell/stages/transport
cloud=docs/verification/z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/turn/mass/transport/coupled
mkdir "$out"
mkdir "$out/trials"
(cd "$cloud" && shasum -a 256 -c archive.sha256)
(cd "$d" && shasum -a 256 -c archive.sha256)
xz -T1 -dc "$cloud/pairs.tar.xz" | tar -xf - -C "$out" original
xz -T1 -dc "$d/trials.tar.xz" | tar -xf - -C "$out/trials"
python3 -B test/check_ion_transport.py "$out/original" "$out/trials" "$out/results"
diff -r "$d/results" "$out/results"
if [[ $# == 3 ]]; then
    j=(julia --startup-file=no --compiled-modules=existing -O1 -t1 --project="$2")
    mkdir "$out/fresh"
    "${j[@]}" "$2/test/test_ion_lw_budget.jl"
    "${j[@]}" "$2/test/test_ion_transport.jl"
    for n in 254 260 292; do
        "${j[@]}" test/ion_transport.jl "$out/original" "$d/../dynamics" "$3" "$out/fresh" "$n"
    done
    diff -r "$out/trials" "$out/fresh"
fi
