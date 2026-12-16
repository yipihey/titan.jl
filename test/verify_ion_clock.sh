#!/bin/bash
# Audit the saved autonomous clocks or reproduce all four Julia integrations.
set -euo pipefail
[[ $# == 1 || $# == 3 ]] || { echo 'Expected NEW_OUT [IV TABLES]' >&2; exit 2; }
export PYTHONPATH=test:scripts JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=$1
d=docs/verification/primordial-cell/stages/transport/lines/moving/turn/approach/paired/crossing/refined/clock
base=docs/verification/primordial-cell/stages
boundary="$base/dynamics"
seed=docs/verification/z19-ion-secant/characteristics/coupled/restart/transition/mixed/early260/leg
mkdir "$out"
python3 -B test/test_clock_diagnostics.py
(cd "$d" && shasum -a 256 -c archive.sha256)
for name in level1 level2 level3 restart; do
    xz -T1 -dc "$d/$name.tar.xz" | tar -xf - -C "$out"
done
# Check the entire suffix from a fresh process, including the clock's low word.
for n in 124 125 126 127; do
    diff -r "$out/level1/step-$n" "$out/restart/step-$n"
done
python3 -B test/report_ion_clock.py "$out" "$seed" "$boundary/boundary.toml" "$out/results" "$out/view"
diff -r "$d/results" "$out/results"
if [[ $# == 3 ]]; then
    project="$out/solver"
    driver="$out/driver"
    fresh="$out/fresh"
    mkdir "$project" "$driver" "$fresh"
    git -C "$2" archive 4a8c9a7465c686ae4c55ff2f96e6086aad7564af -- src scripts test Project.toml data configs | tar -xf - -C "$project"
    cp docs/verification/abn02-manifest.toml "$project/Manifest.toml"
    git archive ec79dabbb7b39dbcac8495360f4a6b548ec5659c -- test scripts | tar -xf - -C "$driver"
    ln -s "$PWD/docs" "$driver/docs"
    j=(julia --startup-file=no --compiled-modules=existing -O1 -t1 --project="$project")
    "${j[@]}" "$project/test/test_ion_clock.jl"
    # These read existing checkpoints only. Compare numeric results separately
    # from the new timing and allocation samples.
    for diagnostic in response chord feedback; do
        args=("$seed" "$boundary" "$3" "$out" "$out/$diagnostic.csv")
        if [[ $diagnostic != response ]]; then
            args+=("$out/${diagnostic}_perf.csv")
        fi
        "${j[@]}" "$driver/test/ion_clock_$diagnostic.jl" "${args[@]}"
        diff "$d/$diagnostic.csv" "$out/$diagnostic.csv"
    done
    job=("${j[@]}" "$driver/test/ion_clock.jl" "$seed" "$boundary" "$3")
    limits=(0.2 0.1 0.05)
    target=280078.94998916204
    for i in 1 2 3; do
        "${job[@]}" "$fresh/level$i" 260 "${limits[i-1]}" "$target"
        diff -r "$out/level$i" "$fresh/level$i"
    done
    "${job[@]}" "$fresh/restart" 260 0.2 "$target" "$fresh/level1/step-123/checkpoint"
    diff -r "$out/restart" "$fresh/restart"
fi
