#!/bin/bash
set -euo pipefail
export PYTHONPATH=test:scripts OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_CPU_THREADS=1
[[ $# == 1 || $# == 3 ]] || { echo 'Expected NEW_OUT [SOLVER_REPO TABLES]' >&2; exit 2; }
out=$1
mesh=docs/verification/primordial-cell/stages/transport/lines/moving/turn/approach/paired/crossing/refined/clock/mesh
seed=docs/verification/z19-ion-secant/characteristics/coupled/restart/transition/mixed/early260/leg
boundary=docs/verification/primordial-cell/stages/dynamics
d="$mesh/density/endpoint/fine"
bash test/verify_ion_mesh_budget.sh "$out"
(cd "$d" && shasum -a 256 -c archive.sha256)
xz -T1 -dc "$d/t4.tar.xz" | tar -xkf - -C "$out"
args=("$out" "$out/level2" "$seed" "$boundary/boundary.toml")
python3 -B test/report_ion_mesh.py "${args[@]}" "$out/results" 280078.94998916204
diff -r "$d/results" "$out/results"
python3 -B test/publish_ion_mesh.py "${args[@]}" "$out/view"
python3 -B test/ion_mesh_phase.py "$out/view" "$out/results" "$out/at-density.csv"
diff "$d/at-density.csv" "$out/at-density.csv"
python3 -B test/ion_mesh_phase.py "$out/view" "$out/results" "$out/reverse.csv" --reverse
diff "$d/reverse.csv" "$out/reverse.csv"
if [[ $# == 3 ]]; then
    # The rejected Newton proposals use the guarded solver's proposal
    # routine. No tangent is reused in this first-pass diagnostic.
    clock="$mesh/.."
    (cd "$clock" && grep '  level1.tar.xz$' archive.sha256 | shasum -a 256 -c -)
    (cd "$clock/reuse" && grep '  initial.tar.xz$' archive.sha256 | shasum -a 256 -c -)
    for archive in "$clock/level1.tar.xz" "$clock/reuse/initial.tar.xz"; do
        xz -T1 -dc "$archive" | tar -xkf - -C "$out"
    done
    project="$out/solver"
    mkdir "$project"
    git -C "$2" archive f67d231b5ace23d44c1ddf13fe3c221515099485 -- src scripts test Project.toml data configs | tar -xf - -C "$project"
    cp docs/verification/abn02-manifest.toml "$project/Manifest.toml"
    julia --startup-file=no --compiled-modules=existing -O1 -t1 --project="$project" \
        test/ion_search_helium.jl "$seed" "$boundary" "$3" "$out/level1" "$out/bright" "$out" \
        "$out/search.csv" "$out/helium.csv"
    diff "$d/search.csv" "$out/search.csv"
    diff "$d/helium.csv" "$out/helium.csv"
fi
