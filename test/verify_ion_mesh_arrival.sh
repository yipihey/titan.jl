#!/bin/bash
# Rebuild the accepted equal-time impulses and the complete 115-shell chemical ledgers.
set -euo pipefail
[[ $# == 1 || $# == 3 ]] || { echo 'Expected NEW_OUT [SOLVER_REPO TABLES]' >&2; exit 2; }
export PYTHONPATH=test:scripts OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_CPU_THREADS=1
out=$1
d=docs/verification/primordial-cell/stages/transport/lines/moving/turn/approach/paired/crossing/refined/clock/mesh/density/endpoint/arrival
seed=docs/verification/z19-ion-secant/characteristics/coupled/restart/transition/mixed/early260/leg
boundary=docs/verification/primordial-cell/stages/dynamics
bash test/verify_ion_mesh_budget.sh "$out"
(cd "$d" && shasum -a 256 -c archive.sha256)
xz -T1 -dc "$d/first.tar.xz" | tar -xkf - -C "$out"
xz -T1 -dc "$d/reactions.tar.xz" | tar -xkf - -C "$out"
for item in start.csv checkpoint/state.toml faces.csv gas.csv; do
    cmp "$out/first/flat/step-1/$item" "$out/flat/step-1/$item"
done
for name in t2 t4; do
    cmp "$out/first/$name/step-1/start.csv" "$out/$name/step-1/start.csv"
done
python3 -B test/ion_mesh_support.py "$out/first" "$out/level2" "$seed" "$boundary/boundary.toml" "$out/support"
python3 -B test/ion_mesh_channels.py "$out" "$out/level2" "$seed" "$boundary/boundary.toml" "$out" "$out/channels"
for folder in channels support; do
    diff -r "$d/$folder" "$out/$folder"
done
if [[ $# == 3 ]]; then
    project="$out/project"
    mkdir "$project" "$out/fresh"
    git -C "$2" archive 4a8c9a7465c686ae4c55ff2f96e6086aad7564af -- src scripts test Project.toml data configs | tar -xf - -C "$project"
    cp docs/verification/abn02-manifest.toml "$project/Manifest.toml"
    j=(julia --startup-file=no --compiled-modules=existing -O1 -t1 --project="$project")
    for kind in flat thermal vanleer; do
        driver="$out/$kind-driver"
        mkdir "$driver"
        case "$kind" in
            flat) rev=4dbdc7c2675267d3540d593e2fc4ce0322578ed3; label=flat ;;
            thermal) rev=5e9f1badd1d6305b1d0fc16e3720453ca9550bdf; label=t2 ;;
            vanleer) rev=2bd73498f3dd443b77f45a738c0055adb5573d02 ;;
        esac
        git archive "$rev" -- test scripts | tar -xf - -C "$driver"
        ln -s "$PWD/docs" "$driver/docs"
        "${j[@]}" test/test_ion_mesh.jl "$driver" "$kind" "$seed" "$boundary" "$3" "$out/first"
        if [[ $kind != vanleer ]]; then
            cp test/ion_mesh_reactions.jl "$driver/test/"
            "${j[@]}" "$driver/test/ion_mesh_reactions.jl" "$seed" "$boundary" "$3" "$out/$label" "$out/fresh/$label.csv"
            cmp "$out/$label.csv" "$out/fresh/$label.csv"
        fi
    done
fi
