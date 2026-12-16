#!/bin/bash
# Replay the 159 accepted steps and both failed group checks. Optionally
# recover each original Julia project, including the pre-backtracking tests.
set -euo pipefail
[[ $# == 1 || $# == 3 ]] || { echo 'Expected NEW_OUT [IV TABLES]' >&2; exit 2; }
export PYTHONPATH=test:scripts JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=$1
base=docs/verification/primordial-cell/stages
d="$base/transport/lines/moving/turn/approach"
boundary="$base/dynamics"
mkdir "$out"
bash test/verify_ion_reversal.sh "$out/previous"
series="$out/previous/earlier/original"
(cd "$d" && shasum -a 256 -c archive.sha256)
xz -T1 -dc "$d/trials.tar.xz" | tar -xf - -C "$out"
python3 -B test/check_ion_approach.py "$out/runs" "$series" "$boundary/boundary.toml" "$out/results"
diff -r "$d/results" "$out/results"
if [[ $# == 3 ]]; then
    for revision in 63dfd7d1136e9ad3ec5811df609ccdf8bf54de81 89eedbbcb1930e2394423fa941e34275f614f272 72a606033af729d0810e8c294029a5b78bbd096a; do
        project="$out/${revision:0:8}"
        mkdir "$project"
        git -C "$2" archive "$revision" -- src scripts test Project.toml data configs | tar -xf - -C "$project"
        cp docs/verification/abn02-manifest.toml "$project/Manifest.toml"
    done
    j=(julia --startup-file=no --compiled-modules=existing -O1 -t1)
    latest=("${j[@]}" --project="$out/72a60603")
    "${latest[@]}" "$out/72a60603/test/test_ion_motion.jl"
    "${latest[@]}" test/ion_repeat.jl "$series" "$boundary" "$3" "$out/timing"
    job=(test/ion_approach.jl "$series" "$boundary" "$3")
    f="$out/fresh"
    mkdir "$f"
    "${latest[@]}" "${job[@]}" "$f/254-1" 254 1 303
    "${j[@]}" --project="$out/89eedbbc" "${job[@]}" "$f/260-1" 260 1 303
    "${j[@]}" --project="$out/89eedbbc" "${job[@]}" "$f/resume" 260 1 273 "$f/260-1/checkpoint-272"
    for start in 254 260; do
        "${j[@]}" --project="$out/63dfd7d1" "${job[@]}" "$f/$start-2" "$start" 2 274
    done
    diff -r "$out/runs" "$f"
fi
