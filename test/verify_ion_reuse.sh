#!/bin/bash
# Reconstruct both radiation-tangent experiments and the LW flash from
# archived, accepted states. Optionally repeat them in fresh processes.
set -euo pipefail
[[ $# == 1 || $# == 3 ]] || { echo 'Expected NEW_OUT [REUSE_REPO TABLES]' >&2; exit 2; }
export PYTHONPATH=test:scripts JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=$1
clock=docs/verification/primordial-cell/stages/transport/lines/moving/turn/approach/paired/crossing/refined/clock
d="$clock/reuse"
seed=docs/verification/z19-ion-secant/characteristics/coupled/restart/transition/mixed/early260/leg
boundary=docs/verification/primordial-cell/stages/dynamics
mkdir "$out"
(cd "$clock" && grep '  level1.tar.xz$' archive.sha256 | shasum -a 256 -c -)
(cd "$d" && shasum -a 256 -c archive.sha256)
for archive in "$clock/level1.tar.xz" "$d/initial.tar.xz" "$d/guarded.tar.xz"; do
    xz -T1 -dc "$archive" | tar -xf - -C "$out"
done
for n in 124 125 126 127; do
    diff -r "$out/guarded/step-$n" "$out/resume/step-$n"
done
# For this weak field the guard never changes any of these records.
# latest.toml differs because it pins the source of the solver.
for ((n=1; n<=127; n++)); do
    for field in checkpoint/state.toml linear.csv clock.csv newton.csv; do
        cmp "$out/adaptive/step-$n/$field" "$out/guarded/step-$n/$field"
    done
done
python3 -B test/check_ion_reuse.py "$out/level1" "$out/adaptive" "$seed" "$boundary/boundary.toml" "$out/compare"
python3 -B test/check_ion_reuse.py "$out/level1" "$out/guarded" "$seed" "$boundary/boundary.toml" "$out/final" --nearby
python3 -B test/check_ion_reuse_lw.py "$out" "$seed" "$boundary/boundary.toml" "$out/level1" "$out/compare-flash"
python3 -B test/check_ion_reuse_timing.py "$d" "$out/performance.csv"
mkdir "$out/repeat"
python3 -B test/check_ion_reuse_timing.py "$d/repeat" "$out/repeat/performance.csv"
diff "$d/comparison.csv" "$d/repeat/comparison.csv"
diff "$d/repeat/performance.csv" "$out/repeat/performance.csv"
python3 -B test/ion_reuse_rows.py "$out" "$out/rows.csv"
for item in compare final compare-flash performance.csv rows.csv; do
    diff -r "$d/$item" "$out/$item"
done
if [[ $# == 3 ]]; then
    driver="$out/driver"
    fresh="$out/fresh"
    mkdir "$driver" "$fresh"
    git archive 39b5708837c4d6f2b6373091ba0c2db763777aab -- test scripts | tar -xf - -C "$driver"
    ln -s "$PWD/docs" "$driver/docs"
    for name in adaptive guarded; do
        project="$out/$name-solver"
        mkdir "$project"
        rev=cb9fad90732abd28e34a05db66babd5295309385
        if [[ $name == guarded ]]; then rev=f67d231b5ace23d44c1ddf13fe3c221515099485; fi
        git -C "$2" archive "$rev" -- src scripts test Project.toml data configs benchmarks | tar -xf - -C "$project"
        cp docs/verification/abn02-manifest.toml "$project/Manifest.toml"
        j=(julia --startup-file=no --compiled-modules=existing -O1 -t1 --project="$project")
        "${j[@]}" "$project/test/test_ion_clock.jl"
        job=("$driver/test/ion_reuse.jl" "$seed" "$boundary" "$3")
        "${j[@]}" "${job[@]}" "$fresh/$name" 0.2 280078.94998916204 true
        diff -r "$out/$name" "$fresh/$name"
        if [[ $name == guarded ]]; then
            "${j[@]}" "${job[@]}" "$fresh/resume" 0.2 280078.94998916204 true "$fresh/guarded/step-123/checkpoint"
            diff -r "$out/resume" "$fresh/resume"
            cases=("near true 0.1" "near-dark true 0")
        else
            cases=("dark false 0" "bright false 0.1" "held true 0.1")
        fi
        for item in "${cases[@]}"; do
            read -r label mode exposure <<< "$item"
            "${j[@]}" "$driver/test/ion_reuse_lw.jl" "$seed" "$boundary" "$3" "$fresh/$label" "$mode" "$exposure"
            diff -r "$out/$label" "$fresh/$label"
        done
    done
    "${j[@]}" "$driver/test/ion_reuse_perf.jl" "$seed" "$boundary" "$3" "$out/level1" "$fresh/bright" \
        "$fresh/comparison.csv" "$fresh/times.csv"
    diff "$d/comparison.csv" "$fresh/comparison.csv"
    python3 -B test/check_ion_reuse_timing.py "$fresh" "$fresh/performance.csv"
fi
