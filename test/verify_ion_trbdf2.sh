#!/bin/bash
# Use saved local stages by default. A solver checkout and input digest
# additionally regenerate each isolated experiment and compare all rows.
set -euo pipefail
[[ $# == 3 || $# == 5 ]] || { echo 'Expected RUN SERIES NEW_OUT [IV PIN]' >&2; exit 2; }
export PYTHONPATH=test:scripts
export JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_NUM_GC_THREADS=1
export JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=$3
d=docs/verification/primordial-cell/stages
mkdir "$out"
tar -xJf "$d/trials.tar.xz" -C "$out"
if [[ $# == 5 ]]
then
    j=(julia --startup-file=no --compiled-modules=existing -t1 -O2 --project="$4")
    for test in molecular_inventory hydrogen_inventory primordial_trbdf2
    do
        "${j[@]}" "$4/test/test_$test.jl"
    done
    fresh="$out/fresh"
    mkdir "$fresh"
    "${j[@]}" test/ion_trbdf2.jl "$fresh/tested"
    "${j[@]}" test/ion_tr_cloud.jl --ordinary "$1" "$5" "$2" "$fresh/control"
    "${j[@]}" test/ion_tr_cloud.jl "$1" "$5" "$2" "$fresh/candidate"
    failed="$fresh/candidate/retry-failures.csv"
    "${j[@]}" test/ion_retry_seed.jl "$2" "$failed" "$fresh/seed"
    "${j[@]}" test/ion_retry_seed.jl --chain "$2" "$failed" "$fresh/chain"
    for name in tested control candidate seed chain
    do
        diff -r "$out/$name" "$fresh/$name"
    done
fi
python3 -B test/check_ion_trbdf2.py "$1" "$2" "$out" "$out/results"
for name in seeds summary pulse
do
    cmp "$d/$name.csv" "$out/results/$name.csv"
done
gzip -dc "$d/cells.csv.gz" | cmp - "$out/results/cells.csv"
