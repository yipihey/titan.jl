#!/bin/bash
# Exercise the archived reversal and optionally rebuild from versioned solvers.
set -euo pipefail
[[ $# == 1 || $# == 3 ]] || { echo 'Expected NEW_OUT [IV TABLES]' >&2; exit 2; }
export PYTHONPATH=test:scripts JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=$1
d=docs/verification/primordial-cell/stages/transport/lines/moving/turn
boundary="$d/../../../../dynamics"
mkdir "$out"
bash test/verify_ion_radhydro.sh "$out/earlier"
(cd "$d" && shasum -a 256 -c archive.sha256)
xz -T1 -dc "$d/trials.tar.xz" | tar -xf - -C "$out"
series="$out/earlier/original"
python3 -B test/check_ion_reversal.py "$out/runs" "$out/earlier/runs" "$series" "$boundary/boundary.toml" "$out/results"
python3 -B test/ion_reversal_view.py "$out/runs" "$series" "$boundary/boundary.toml" "$out/results/replay.html"
diff -r "$d/results" "$out/results"
if [[ $# == 3 ]]; then
    # Each snapshot is isolated from changing source trees. The two solver
    # revisions differ only in the algebraic inventory check and its tests.
    for revision in 0046cb11a4a2cdc29b1fcd878033e3e247772bfa 2f1c075167d200a13ca2dd1608f9ddc89bc1ec08; do
        project="$out/${revision:0:8}"
        mkdir "$project"
        git -C "$2" archive "$revision" -- src scripts test Project.toml data configs | tar -xf - -C "$project"
        cp docs/verification/abn02-manifest.toml "$project/Manifest.toml"
    done
    j=(julia --startup-file=no --compiled-modules=existing -O1 -t1)
    base=("${j[@]}" --project="$out/0046cb11")
    checked=("${j[@]}" --project="$out/2f1c0751")
    f="$out/fresh"
    mkdir "$f"
    "${checked[@]}" "$out/2f1c0751/test/test_ion_motion.jl"
    "${base[@]}" test/ion_reversal_guard.jl "$out/runs/full8/checkpoint-1"
    # The checkpoint hashes the Julia drivers as well as the solver.
    # Use the originals even after later moving-shell refactors.
    driver="$out/driver"
    mkdir "$driver"
    git archive ae08729b1619d391ed6e0522b4b849ce6390751a -- test scripts | tar -xf - -C "$driver"
    ln -s "$PWD/docs" "$driver/docs"
    job=("${base[@]}" "$driver/test/ion_reversal.jl" "$series" "$boundary" "$3")
    "${job[@]}" "$f/full8" 8 48
    "${job[@]}" "$f/full16" 16 96
    "${job[@]}" "$f/split8" 8 8 "$f/full8/checkpoint-1"
    "${base[@]}" test/ion_radhydro.jl "$series" "$boundary" "$3" "$f/n32" 292 32 32 0 reuse
    "${base[@]}" test/ion_startup.jl "$series" "$boundary" "$3" "$out/unchecked" 8 8
    diff -r "$out/failed" "$out/unchecked"
    for pair in 8x8 16x4 8x16; do
        "${checked[@]}" test/ion_startup.jl "$series" "$boundary" "$3" "$f/checked$pair" "${pair%x*}" "${pair#*x}"
    done
    diff -r "$out/runs" "$f"
fi
