#!/bin/bash
set -euo pipefail
export PYTHONPATH=test:scripts OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_CPU_THREADS=1
[[ $# == 1 || $# == 3 ]] || { echo 'Expected NEW_OUT [SOLVER_REPO TABLES]' >&2; exit 2; }
out=$1
mesh=docs/verification/primordial-cell/stages/transport/lines/moving/turn/approach/paired/crossing/refined/clock/mesh
seed=docs/verification/z19-ion-secant/characteristics/coupled/restart/transition/mixed/early260/leg
boundary=docs/verification/primordial-cell/stages/dynamics
d="$mesh/limiter"
bash test/verify_ion_mesh.sh "$out"
(cd "$d" && shasum -a 256 -c archive.sha256)
xz -T1 -dc "$d/early.tar.xz" | tar -xkf - -C "$out"
python3 -B test/report_ion_mesh.py "$out" "$out/level2" "$seed" "$boundary/boundary.toml" "$out/limiter" 100000 "$out"
diff -r "$d/results" "$out/limiter"
if [[ $# == 3 ]]; then
    project="$out/solver"
    driver="$out/driver"
    mkdir "$project" "$driver"
    git -C "$2" archive 4a8c9a7465c686ae4c55ff2f96e6086aad7564af -- src scripts test Project.toml data configs | tar -xf - -C "$project"
    cp docs/verification/abn02-manifest.toml "$project/Manifest.toml"
    git archive 2bd73498f3dd443b77f45a738c0055adb5573d02 -- test scripts | tar -xf - -C "$driver"
    ln -s "$PWD/docs" "$driver/docs"
    julia --startup-file=no --compiled-modules=existing -O1 -t1 --project="$project" \
        test/test_ion_mesh.jl "$driver" vanleer "$seed" "$boundary" "$3" "$out"
fi
