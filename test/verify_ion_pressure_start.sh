#!/bin/bash
# Compare the first impulse at a shared time and the two inner transitions.
set -euo pipefail
export PYTHONPATH=test:scripts OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_CPU_THREADS=1
[[ $# == 1 || $# == 3 ]] || { echo 'Expected NEW_OUT [SOLVER_REPO TABLES]' >&2; exit 2; }
out=$1
mesh=docs/verification/primordial-cell/stages/transport/lines/moving/turn/approach/paired/crossing/refined/clock/mesh
seed=docs/verification/z19-ion-secant/characteristics/coupled/restart/transition/mixed/early260/leg
boundary=docs/verification/primordial-cell/stages/dynamics
wave="$mesh/work/wave"
d="$wave/reconstruction"
mkdir "$out"
for file in "$mesh/../level2" "$mesh/density/endpoint/arrival/first" "$mesh/early" "$mesh/limiter/early" "$mesh/work/start" "$wave/wave"; do
    (cd "$(dirname "$file")" && grep -F "  $(basename "$file").tar.xz" archive.sha256 | shasum -a 256 -c -)
    xz -T1 -dc "$file.tar.xz" | tar -xkf - -C "$out"
done
(cd "$d" && shasum -a 256 -c archive.sha256)
xz -T1 -dc "$d/impulse.tar.xz" | tar -xkf - -C "$out/first"
xz -T1 -dc "$d/partition.tar.xz" | tar -xkf - -C "$out/first"
xz -T1 -dc "$d/fine.tar.xz" | tar -xkf - -C "$out"
xz -T1 -dc "$d/graded.tar.xz" | tar -xkf - -C "$out"
xz -T1 -dc "$d/early.tar.xz" | tar -xkf - -C "$out"
for field in start bath; do
    cmp "$out/m8/step-1/$field.csv" "$out/first/m8/step-1/$field.csv"
done
inputs=("$out/level2" "$seed" "$boundary/boundary.toml")
python3 -B test/ion_mesh_support.py "$out/first" "${inputs[@]}" "$out/support" --parabolic
python3 -B test/report_ion_mesh.py "$out" "${inputs[@]}" "$out/early" 25000 --t8 "$out/t8" --g8 "$out/g8" --m8 "$out/m8"
python3 -B test/report_ion_mesh.py "$out" "${inputs[@]}" "$out/front" 100000 "$out" --t8 "$out/t8"
python3 -B test/ion_inner_wave.py "$out" "$seed" "$boundary/boundary.toml" "$out/transition" 80000 t8 g8
for folder in support early front transition; do
    diff -r "$d/$folder" "$out/$folder"
done
if [[ $# == 3 ]]; then
    project="$out/solver"
    mkdir "$project"
    git -C "$2" archive 4a8c9a7465c686ae4c55ff2f96e6086aad7564af -- src scripts test Project.toml data configs | tar -xf - -C "$project"
    cp docs/verification/abn02-manifest.toml "$project/Manifest.toml"
    j=(julia --startup-file=no --compiled-modules=existing -O1 -t1 --project="$project")
    "${j[@]}" test/test_ion_mesh_parabolic.jl "$seed" "$boundary" "$3" "$out/first" "$out/starts"
    for name in m8 g8; do
        driver="$out/$name-driver"
        rev=9ac84b106fa93c733bf6c64598fd10e9751200f8
        source="$out/first"
        if [[ $name == g8 ]]; then
            rev=7eaba3394c3f1aaabbe4e97df6f859bd609865d9
            source="$out"
        fi
        mkdir "$driver"
        git archive "$rev" -- test scripts | tar -xf - -C "$driver"
        ln -s "$PWD/docs" "$driver/docs"
        "${j[@]}" test/test_ion_mesh.jl "$driver" "$name" "$seed" "$boundary" "$3" "$source"
    done
fi
