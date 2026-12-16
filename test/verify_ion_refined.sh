#!/bin/bash
# Rebuild the corrected cloud from 260 without any failed-tail exceptions.
set -euo pipefail
[[ $# == 1 || $# == 3 ]] || { echo 'Expected NEW_OUT [IV TABLES]' >&2; exit 2; }
export PYTHONPATH=test:scripts JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=$1
base=docs/verification/primordial-cell/stages
d="$base/transport/lines/moving/turn/approach/paired/crossing/refined"
boundary="$base/dynamics"
mkdir "$out"
old="$out/previous"
bash test/verify_ion_crossing.sh "$old"
series="$old/paired/original/previous/earlier/original"
(cd "$d" && shasum -a 256 -c archive.sha256)
xz -T1 -dc "$d/runs.tar.xz" | tar -xf - -C "$out"
python3 -B test/check_ion_crossing.py "$out/runs" "$series" "$boundary/boundary.toml" "$out/results"
diff -r "$d/results" "$out/results"
if [[ $# == 3 ]]; then
    project="$out/solver"
    driver="$out/driver"
    mkdir "$project" "$driver" "$out/fresh"
    git -C "$2" archive 22a621b32efc1f25ddc8bbd3b7518cdb19525018 -- src scripts test Project.toml data configs | tar -xf - -C "$project"
    cp docs/verification/abn02-manifest.toml "$project/Manifest.toml"
    git archive 8d28171f4eed54f038a0e51423939a1719fc0f3b -- test scripts | tar -xf - -C "$driver"
    ln -s "$PWD/docs" "$driver/docs"
    j=(julia --startup-file=no --compiled-modules=existing -O1 -t1 --project="$project")
    "${j[@]}" "$project/test/test_ion_motion.jl"
    "${j[@]}" test/check_ion_face_work.jl "$old/results/failures.csv"
    for i in 1 2 4; do
        "${j[@]}" "$driver/test/ion_approach.jl" "$series" "$boundary" "$3" "$out/fresh/260-$i" 260 "$i" 303
    done
    diff -r "$out/runs" "$out/fresh"
fi
