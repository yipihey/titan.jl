#!/bin/bash
# Arguments follow docs/verification/primordial-cell/scvh/README.md.
set -euo pipefail
[[ $# == 7 ]] || { echo "Expected S IV TABLES RUN PIN SCHEDULE NEW_OUT" >&2; exit 2; }
S=$1 IV=$2 tables=$3 out=$7
export JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_NUM_GC_THREADS=1
export JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONPATH=test:scripts
p="$PWD/docs/verification/z19-ion-secant/characteristics/coupled/restart/transition/mixed"
d=docs/verification/primordial-cell/scvh
mkdir "$out"
mkdir "$out/series"
# Take each saved state once. The overlap with 279-280 on the next
# leg is independently checked against the archived thermodynamic rows.
first=235
for last in 254 260 264 280 292
do
    for ((n=first;n<=last;n++))
    do
        ln -s "$p/early$last/leg/checkpoint-$n" "$out/series/"
    done
    first=$((last+1))
done
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1)
"${j[@]}" --project="$S" test/ion_targets.jl "$tables" "$4" "$5" "$6" \
    "$out/series" "$out/targets.csv" 200 235 292
o="$out/results"
python3 -B test/scvh_core.py "$tables/SCVH95" "$o"
python3 -B test/scvh_energy.py "$tables/SCVH95" "$out/targets.csv" "$o"
python3 -B test/scvh_forces.py "$o"
"${j[@]}" --project="$IV" test/check_scvh_core.jl "$tables/SCVH95" "$o" >"$o/check.txt"
for file in "$o"/*
do
    cmp "$file" "$d/${file##*/}"
done
