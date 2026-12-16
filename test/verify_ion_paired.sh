#!/bin/bash
# Check the original failures, independent high-precision reconstruction
# and restart. The two extra arguments request a full numerical rebuild.
set -euo pipefail
[[ $# == 1 || $# == 3 ]] || { echo 'Expected NEW_OUT [IV TABLES]' >&2; exit 2; }
export PYTHONPATH=test:scripts JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=$1
base=docs/verification/primordial-cell/stages
d="$base/transport/lines/moving/turn/approach/paired"
boundary="$base/dynamics"
mkdir "$out"
bash test/verify_ion_approach.sh "$out/original"
series="$out/original/previous/earlier/original"
(cd "$d" && shasum -a 256 -c archive.sha256)
xz -T1 -dc "$d/trials.tar.xz" | tar -xf - -C "$out"
python3 -B test/check_ion_paired.py "$out/runs" "$out/original/runs" "$series" "$boundary/boundary.toml" "$out/results"
diff -r "$d/results" "$out/results"
if [[ $# == 3 ]]; then
    project="$out/solver"
    driver="$out/driver"
    mkdir "$project" "$driver" "$out/fresh"
    git -C "$2" archive a7876962e0166fe72777eb43368b5070a26f4e2a -- src scripts test Project.toml data configs | tar -xf - -C "$project"
    cp docs/verification/abn02-manifest.toml "$project/Manifest.toml"
    git archive 8d28171f4eed54f038a0e51423939a1719fc0f3b -- test scripts | tar -xf - -C "$driver"
    ln -s "$PWD/docs" "$driver/docs"
    j=(julia --startup-file=no --compiled-modules=existing -O1 -t1 --project="$project")
    "${j[@]}" "$project/test/test_ion_motion.jl"
    job=("${j[@]}" "$driver/test/ion_approach.jl" "$series" "$boundary" "$3")
    f="$out/fresh"
    for start in 254 260; do
        for n in 1 2; do
            "${job[@]}" "$f/$start-$n" "$start" "$n" 303
        done
    done
    "${job[@]}" "$f/260-4" 260 4 278
    "${job[@]}" "$f/restart" 260 1 273 "$f/260-1/checkpoint-272"
    diff -r "$out/runs" "$f"
fi
