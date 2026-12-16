#!/bin/bash
# Reconstruct the line and continuum tests from linked Run 69 checkpoints.
set -euo pipefail
[[ $# == 1 || $# == 3 ]] || { echo 'Expected NEW_OUT [IV TABLES]' >&2; exit 2; }
export PYTHONPATH=test:scripts JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=$1
d=docs/verification/primordial-cell/stages/transport/lines
boundary="$d/../../dynamics"
cloud=docs/verification/z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/turn/mass/transport/coupled
mkdir "$out"
(cd "$cloud" && shasum -a 256 -c archive.sha256)
(cd "$d" && shasum -a 256 -c archive.sha256)
xz -T1 -dc "$cloud/pairs.tar.xz" | tar -xf - -C "$out" original
xz -T1 -dc "$d/trials.tar.xz" | tar -xf - -C "$out"
python3 -B test/check_ion_line_transport.py "$out/original" "$out/solves" "$out/controls" "$out/results"
diff -r "$d/results" "$out/results"
if [[ $# == 3 ]]; then
    j=(julia --startup-file=no --compiled-modules=existing -O1 -t1 --project="$2")
    f="$out/fresh"
    mkdir "$f" "$f/solves" "$f/controls"
    "${j[@]}" "$2/test/test_ion_line_transport.jl"
    for n in 254 260 292; do
        "${j[@]}" test/ion_line_matrix.jl "$out/original" "$boundary" "$3" "$f/solves" "$n" true
        "${j[@]}" test/ion_line_matrix.jl "$out/original" "$boundary" "$3" "$f/controls" "$n" false
    done
    "${j[@]}" test/ion_line_precision.jl "$out/original" "$boundary" "$3" "$f/precision"
    for n in 254 260 292; do
        diff -r "$f/precision/one$n" "$f/solves/one$n"
    done
    cp "$f/precision/levels.csv" "$f/solves/"
    diff -r "$out/solves" "$f/solves"
    diff -r "$out/controls" "$f/controls"
fi
