#!/bin/bash
# Compare the thermodynamic response with two external reference datasets.
set -euo pipefail
[[ $# == 4 ]] || { echo "Expected IV TABLES PIMC_PDF NEW_OUT" >&2; exit 2; }
export JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_NUM_GC_THREADS=1
export JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONPATH=test:scripts
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$1")
tab=$2/SCVH95
out=$4
p=docs/verification/z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292
d=docs/verification/primordial-cell/scvh
mkdir "$out"
python3 -B test/pimc_reference.py "$3" "$out/ref.csv"
"${j[@]}" test/scvh_components.jl "$tab" "$p/ions/equilibrium/targets.csv" "$d/cells.csv" "$out/raw"
python3 -B test/check_scvh_components.py "$tab" "$out/raw" "$out/results"
"${j[@]}" test/scvh_nodes.jl "$tab" "$out/grid"
python3 -B test/check_scvh_nodes.py "$tab" "$out/grid" "$out/results/nodes.csv"
"${j[@]}" test/scvh_pimc.jl "$out/ref.csv" "$out/fixed.csv"
python3 -B test/check_scvh_pimc.py "$tab" "$out/fixed.csv" "$out/ref.csv" "$out/results"
for name in components acceleration nodes pimc changes
do
    gzip -dc "$d/components/$name.csv.gz" | cmp - "$out/results/$name.csv"
done
