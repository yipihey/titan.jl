#!/bin/bash
set -euo pipefail
export PYTHONPATH=test:scripts OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_CPU_THREADS=1
[[ $# == 1 || $# == 3 ]] || { echo 'Expected NEW_OUT [SOLVER_REPO TABLES]' >&2; exit 2; }
out=$1
mesh=docs/verification/primordial-cell/stages/transport/lines/moving/turn/approach/paired/crossing/refined/clock/mesh
seed=docs/verification/z19-ion-secant/characteristics/coupled/restart/transition/mixed/early260/leg
boundary=docs/verification/primordial-cell/stages/dynamics
d="$mesh/work"
fine="$mesh/density/endpoint/fine"
bash test/verify_ion_mesh_budget.sh "$out"
(cd "$fine" && grep '  t4.tar.xz$' archive.sha256 | shasum -a 256 -c -)
(cd "$mesh/limiter" && grep '  early.tar.xz$' archive.sha256 | shasum -a 256 -c -)
(cd "$d" && shasum -a 256 -c archive.sha256)
for file in "$fine/t4" "$mesh/limiter/early" "$d/continuation" "$d/start"; do
    xz -T1 -dc "$file.tar.xz" | tar -xkf - -C "$out"
done
args=("$out" "$out/level2" "$seed" "$boundary/boundary.toml")
python3 -B test/report_ion_mesh.py "${args[@]}" "$out/quarter" 25000 --t8 "$out/t8"
python3 -B test/report_ion_mesh.py "${args[@]}" "$out/middle" 200000 "$out"
python3 -B test/ion_mesh_work.py "${args[@]}" "$out/energy" 280078.94998916204 base flat t2 t4
python3 -B test/ion_mesh_work.py "${args[@]}" "$out/harmonic" 200000 v2 v4
for name in quarter middle energy harmonic; do
    diff -r "$d/$name" "$out/$name"
done
for prior in "$mesh/limiter" "$fine"; do
    (cd "$prior" && grep -E '  results/(heating|summary)\.csv$' archive.sha256 | shasum -a 256 -c -)
done
python3 -B test/ion_mesh_deposition.py "$out/deposition.csv" "$out/quarter" "$mesh/limiter/results" "$out/middle" "$fine/results"
diff "$d/deposition.csv" "$out/deposition.csv"
if [[ $# == 3 ]]; then
    project="$out/solver"
    mkdir "$project"
    git -C "$2" archive 4a8c9a7465c686ae4c55ff2f96e6086aad7564af -- src scripts test Project.toml data configs | tar -xf - -C "$project"
    cp docs/verification/abn02-manifest.toml "$project/Manifest.toml"
    for kind in t8 vanleer; do
        driver="$out/$kind-driver"
        rev=7c0d9ec4b09e6421d128b5966337624e9c6068df
        if [[ $kind == vanleer ]]; then rev=2bd73498f3dd443b77f45a738c0055adb5573d02; fi
        mkdir "$driver"
        git archive "$rev" -- test scripts | tar -xf - -C "$driver"
        ln -s "$PWD/docs" "$driver/docs"
        julia --startup-file=no --compiled-modules=existing -O1 -t1 --project="$project" \
            test/test_ion_mesh.jl "$driver" "$kind" "$seed" "$boundary" "$3" "$out"
    done
fi
