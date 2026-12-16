#!/bin/bash
# Rebuild the benchmark without accessing a live simulation.
set -euo pipefail
[[ $# == 5 ]] || { echo "Expected IV LEVEL_DIR TABLE4 PIMC_PDF NEW_OUT" >&2; exit 2; }
export PYTHONPATH=test:scripts
export JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_NUM_GC_THREADS=1
export JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
j=(julia --startup-file=no --compiled-modules=existing -t1 -O2 --project="$1")
out=$5
d=docs/verification/primordial-cell/sound/coulomb
targets=docs/verification/z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/ions/equilibrium/targets.csv
mkdir "$out"
python3 -B test/pimc_reference.py "$4" "$out/ref.csv"
python3 -B test/ion_levels.py "$2" "$out/levels.csv"
inputs=("$out/levels.csv" "$3" "$targets")
"${j[@]}" test/ion_stiffness.jl "${inputs[@]}" "$out/split"
"${j[@]}" test/ion_coulomb.jl "${inputs[@]}" "$out/ref.csv" "$out/checks.csv"
"${j[@]}" test/check_ion_plasma.jl "$out/checks.csv" "$out/legacy.csv"
python3 -B test/check_ion_stiffness.py "$out/split" "$out/checks.csv" "$4" "$out/results"
for name in split/terms results/{response,comparison,forces} checks legacy
do
    gzip -dc "$d/${name##*/}.csv.gz" | cmp - "$out/$name.csv"
done
gzip -dc "$d/compression.csv.gz" | cmp - "$out/checks.csv.check"
