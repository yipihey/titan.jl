#!/bin/bash
set -euo pipefail
export PYTHONPATH=test:scripts OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_CPU_THREADS=1
[[ $# == 1 || $# == 3 ]] || { echo 'Expected NEW_OUT [SOLVER_REPO TABLES]' >&2; exit 2; }
out=$1
mesh=docs/verification/primordial-cell/stages/transport/lines/moving/turn/approach/paired/crossing/refined/clock/mesh
seed=docs/verification/z19-ion-secant/characteristics/coupled/restart/transition/mixed/early260/leg
boundary=docs/verification/primordial-cell/stages/dynamics
d="$mesh/work/wave"
mkdir "$out"
for file in "$mesh/../level2" "$mesh/early" "$mesh/limiter/early" "$mesh/work/start"; do
    (cd "$(dirname "$file")" && grep -F "  $(basename "$file").tar.xz" archive.sha256 | shasum -a 256 -c -)
    xz -T1 -dc "$file.tar.xz" | tar -xkf - -C "$out"
done
(cd "$d" && shasum -a 256 -c archive.sha256)
xz -T1 -dc "$d/wave.tar.xz" | tar -xkf - -C "$out"
python3 -B test/ion_inner_wave.py "$out" "$seed" "$boundary/boundary.toml" "$out/wave" 80000 base t2 t4 v2 v4 t8
mkdir "$out/half"
xz -T1 -dc "$d/half/trial.tar.xz" | tar -xkf - -C "$out/half"
ln -s ../level2 "$out/half/level2"
cmp "$out/t2/step-1/start.csv" "$out/half/t2/step-1/start.csv"
python3 -B test/ion_inner_wave.py "$out/half" "$seed" "$boundary/boundary.toml" "$out/half/wave" 80000 t2 --limit .05
for file in history peaks attempts; do
    diff "$d/$file.csv" "$out/wave/$file.csv"
    diff "$d/half/$file.csv" "$out/half/wave/$file.csv"
done
if [[ $# == 3 ]]; then
    project="$out/solver"
    driver="$out/t8-driver"
    mkdir "$project" "$driver"
    git -C "$2" archive 4a8c9a7465c686ae4c55ff2f96e6086aad7564af -- src scripts test Project.toml data configs | tar -xf - -C "$project"
    cp docs/verification/abn02-manifest.toml "$project/Manifest.toml"
    git archive 7c0d9ec4b09e6421d128b5966337624e9c6068df -- test scripts | tar -xf - -C "$driver"
    ln -s "$PWD/docs" "$driver/docs"
    j=(julia --startup-file=no --compiled-modules=existing -O1 -t1 --project="$project")
    "${j[@]}" test/test_ion_mesh.jl "$driver" t8 "$seed" "$boundary" "$3" "$out"
    "${j[@]}" test/test_ion_mesh.jl "$driver" t2 "$seed" "$boundary" "$3" "$out/half"
    "${j[@]}" test/test_ion_mesh_grade.jl "$seed" "$boundary" "$3" "$out/t8"
fi
