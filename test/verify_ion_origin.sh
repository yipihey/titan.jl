#!/bin/bash
# Rebuild the finite-inventory z=19 startup and the guarded LW comparisons.
set -euo pipefail
[[ $# == 1 || $# == 3 ]] || { echo 'Expected NEW_OUT [SOLVER_REPO TABLES]' >&2; exit 2; }
export PYTHONPATH=test:scripts OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_CPU_THREADS=1
out=$1
d=docs/verification/lw-predictor/origin
mkdir "$out"
(cd "$d" && shasum -a 256 -c archive.sha256)
xz -T1 -dc "$d/startup.tar.xz" | tar -xkf - -C "$out"
python3 -B test/check_ion_origin.py "$out/initial" "$out" "$out/results"
diff -r "$d/results" "$out/results"
if [[ $# == 3 ]]; then
    project="$out/solver"
    mkdir "$project"
    git -C "$2" archive e3a5612ab5e9f108b232c66cacbccd03a2edb0d3 -- src scripts test Project.toml data configs | tar -xf - -C "$project"
    cp docs/verification/abn02-manifest.toml "$project/Manifest.toml"
    j=(julia --startup-file=no --compiled-modules=existing -O1 -t1 --project="$project")
    "${j[@]}" test/test_ion_origin.jl "$out/initial" "$3" "$out/balance-check"
    diff -r "$out/balance" "$out/balance-check"
    pair="$out/pairs/guarded-2"
    "${j[@]}" test/ion_origin_pair.jl "$out/initial" "$3" "$out/cold" 2 true "$pair/step-1/checkpoint"
    diff -r "$pair/step-2" "$out/cold/step-2"
fi
