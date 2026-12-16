#!/bin/bash
# Replay the experiment and optionally regenerate the moving cloud calculations.
set -euo pipefail
[[ $# == 1 || $# == 3 ]] || { echo 'Expected NEW_OUT [IV TABLES]' >&2; exit 2; }
export PYTHONPATH=test:scripts JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=$1
d=docs/verification/primordial-cell/stages/transport/lines/moving
boundary="$d/../../../dynamics"
cloud=docs/verification/z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/turn/mass/transport/coupled
mkdir "$out"
(cd "$cloud" && shasum -a 256 -c archive.sha256)
(cd "$d" && shasum -a 256 -c archive.sha256)
xz -T1 -dc "$cloud/pairs.tar.xz" | tar -xf - -C "$out" original
xz -T1 -dc "$d/trials.tar.xz" | tar -xf - -C "$out"
python3 -B test/check_ion_radhydro.py "$out/original" "$boundary/boundary.toml" "$out/runs" "$out/results"
diff -r "$d/results" "$out/results"
if [[ $# == 3 ]]; then
    j=(julia --startup-file=no --compiled-modules=existing -O1 -t1 --project="$2")
    f="$out/fresh"
    mkdir "$f" "$out/bench"
    "${j[@]}" "$2/test/test_ion_motion.jl"
    job=("${j[@]}" test/ion_radhydro.jl "$out/original" "$boundary" "$3")
    for n in 254 260 292; do
        "${job[@]}" "$f" "$n"
        "${job[@]}" "$f" "$n" reuse
    done
    "${job[@]}" "$f/strict-292-8" 292 8 8 0
    "${job[@]}" "$f/reuse-292-8" 292 8 8 0 reuse
    diff -r "$out/runs" "$f"
    "${job[@]}" "$out/bench" time
    for tag in strict guard reuse; do
        for n in 254 260 292; do
            diff -r "$f/$tag-$n-1" "$out/bench/$tag-$n-1"
        done
    done
fi
