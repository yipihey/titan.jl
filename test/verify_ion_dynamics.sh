#!/bin/bash
# Verify saved shell states and optionally regenerate every Julia solution.
set -euo pipefail
[[ $# == 1 || $# == 3 ]] || { echo 'Expected NEW_OUT [IV TABLES]' >&2; exit 2; }
export PYTHONPATH=test:scripts JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=$1
d=docs/verification/primordial-cell/stages/dynamics
cloud=docs/verification/z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/turn/mass/transport/coupled
mkdir "$out"
mkdir "$out/trials"
(cd "$cloud" && shasum -a 256 -c archive.sha256)
(cd "$d" && shasum -a 256 -c archive.sha256)
xz -T1 -dc "$cloud/pairs.tar.xz" | tar -xf - -C "$out" original
xz -T1 -dc "$d/trials.tar.xz" | tar -xf - -C "$out/trials"
levels=(1 2 4 8 16 32 64)
if [[ $# == 3 ]]; then
    j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$2")
    fresh="$out/fresh"
    mkdir "$fresh"
    "${j[@]}" "$2/test/test_reacting_dynamics.jl"
    "${j[@]}" test/ion_dynamics.jl "$out/original" "$d" "$fresh" 303 "${levels[@]}"
    "${j[@]}" test/ion_dynamics_lines.jl "$out/original" "$d" "$3" "$fresh/lines32" 32 8
    "${j[@]}" test/ion_dynamics_lines.jl "$out/original" "$d" "$3" "$fresh/lines4" 4 44
    diff -r "$out/trials" "$fresh"
    for mode in save resume; do
        "${j[@]}" test/ion_line_restart.jl "$out/original" "$d" "$3" "$out/split" "$mode"
    done
    cmp "$out/split/transport.toml" "$d/checkpoint/transport.toml"
    for table in profile power iterations; do
        { cat "$out/split/first/$table.csv"; tail -n +2 "$out/split/last/$table.csv"; } |
            cmp - "$fresh/lines32/$table.csv"
    done
fi
python3 -B test/check_ion_dynamics.py "$out/original" "$d" "$out/trials" "$out/results" "${levels[@]}"
python3 -B test/check_ion_lines.py "$out/original" "$d" "$out/trials" "$out/results"
python3 -B test/plot_ion_dynamics.py "$out/results"
diff -r "$d/results" "$out/results"
