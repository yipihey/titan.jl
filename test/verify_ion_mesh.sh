#!/bin/bash
# Check the archived 100,000 s brackets. With the solver and tables,
# also evaluate the EOS and repeat the step across the requested time.
set -euo pipefail
[[ $# == 1 || $# == 3 ]] || { echo 'Expected NEW_OUT [IV TABLES]' >&2; exit 2; }
export PYTHONPATH=test:scripts JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=$1
d=docs/verification/primordial-cell/stages/transport/lines/moving/turn/approach/paired/crossing/refined/clock
boundary=docs/verification/primordial-cell/stages/dynamics
seed=docs/verification/z19-ion-secant/characteristics/coupled/restart/transition/mixed/early260/leg
mkdir "$out"
(cd "$d" && grep '  level2.tar.xz$' archive.sha256 | shasum -a 256 -c -)
(cd "$d/mesh" && shasum -a 256 -c archive.sha256)
for archive in "$d/level2.tar.xz" "$d/mesh/early.tar.xz"; do
    xz -T1 -dc "$archive" | tar -xf - -C "$out"
done
python3 -B test/report_ion_mesh.py "$out" "$out/level2" "$seed" "$boundary/boundary.toml" "$out/results" 100000
diff -r "$d/mesh/results" "$out/results"
python3 -B test/publish_ion_mesh.py "$out" "$out/level2" "$seed" "$boundary/boundary.toml" "$out/view"
if [[ $# == 3 ]]; then
    project="$out/solver"
    mkdir "$project"
    git -C "$2" archive 4a8c9a7465c686ae4c55ff2f96e6086aad7564af -- src scripts test Project.toml data configs | tar -xf - -C "$project"
    cp docs/verification/abn02-manifest.toml "$project/Manifest.toml"
    j=(julia --startup-file=no --compiled-modules=existing -O1 -t1 --project="$project")
    for kind in flat thermal; do
        driver="$out/$kind-driver"
        mkdir "$driver"
        rev=7c0d9ec4b09e6421d128b5966337624e9c6068df
        if [[ $kind == flat ]]; then rev=4dbdc7c2675267d3540d593e2fc4ce0322578ed3; fi
        git archive "$rev" -- test scripts | tar -xf - -C "$driver"
        ln -s "$PWD/docs" "$driver/docs"
        "${j[@]}" test/test_ion_mesh.jl "$driver" "$kind" "$seed" "$boundary" "$3" "$out"
    done
fi
