#!/bin/bash
# Check the archived Run 69 continuation and its full trajectory from 260.
set -euo pipefail
[[ $# == 1 || $# == 3 ]] || { echo 'Expected NEW_OUT [IV TABLES]' >&2; exit 2; }
export PYTHONPATH=test:scripts JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=$1
base=docs/verification/primordial-cell/stages
d="$base/transport/lines/moving/turn/approach/paired/crossing"
boundary="$base/dynamics"
mkdir "$out"
paired="$out/paired"
bash test/verify_ion_paired.sh "$paired" "${@:2}"
series="$paired/original/previous/earlier/original"
(cd "$d" && shasum -a 256 -c archive.sha256)
xz -T1 -dc "$d/continuation.tar.xz" | tar -xf - -C "$out"
python3 -B test/check_ion_crossing.py "$paired/runs" "$out/continuation" "$series" "$boundary/boundary.toml" "$out/results"
diff -r "$d/results" "$out/results"
if [[ $# == 3 ]]; then
    julia --startup-file=no --compiled-modules=existing -O1 -t1 --project="$paired/solver" \
        "$paired/driver/test/ion_approach.jl" "$series" "$boundary" "$3" \
        "$out/fresh" 260 4 303 "$paired/fresh/260-4/checkpoint-278"
    diff -r "$out/continuation" "$out/fresh"
    mkdir "$out/corrected"
    git -C "$2" archive 22a621b32efc1f25ddc8bbd3b7518cdb19525018 -- src scripts test Project.toml data configs | tar -xf - -C "$out/corrected"
    cp docs/verification/abn02-manifest.toml "$out/corrected/Manifest.toml"
    julia --startup-file=no --compiled-modules=existing -O1 -t1 --project="$out/corrected" \
        test/check_ion_face_work.jl "$out/results/failures.csv"
fi
