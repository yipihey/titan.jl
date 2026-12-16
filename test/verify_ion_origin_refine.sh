#!/bin/bash
# Audit saved refinements, and optionally repeat a cold step on the corrected solver.
set -euo pipefail
[[ $# == 1 || $# == 3 ]] || { echo 'Expected NEW_OUT [SOLVER_REPO TABLES]' >&2; exit 2; }
export PYTHONPATH=test:scripts OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_CPU_THREADS=1
out=$1
d=docs/verification/lw-predictor/origin/refine
mkdir "$out"
bash test/verify_ion_origin.sh "$out/base"
(cd "$d" && shasum -a 256 -c archive.sha256)
xz -T1 -dc "$d/refine.tar.xz" | tar -xkf - -C "$out"
python3 -B test/check_ion_origin_refine.py "$out/base" "$out" "$out/results"
diff -r "$d/results" "$out/results"
if [[ $# == 3 ]]; then
    project="$out/solver"
    mkdir "$project"
    git -C "$2" archive 11f27233095e4660c8ba2e4dc31d9659df74d47d -- src scripts test Project.toml data configs | tar -xf - -C "$project"
    cp docs/verification/abn02-manifest.toml "$project/Manifest.toml"
    j=(julia --startup-file=no --compiled-modules=existing -O1 -t1 --project="$project")
    "${j[@]}" test/ion_origin_refine.jl "$out/base/initial" "$3" "$out/cold" 2 \
        4.288875429798951e10 6.862200687678322e11 "$out/ir2/step-3/checkpoint"
    diff -r "$out/ir2/step-4" "$out/cold/step-4"
fi
