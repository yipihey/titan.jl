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
d=docs/verification/primordial-cell/sound
targets=docs/verification/z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/ions/equilibrium/targets.csv
mkdir "$out"
python3 -B test/pimc_reference.py "$4" "$out/ref.csv"
python3 -B test/ion_levels.py "$2" "$out/levels.csv"
inputs=("$out/ref.csv" "$out/levels.csv")
"${j[@]}" test/test_ion_equilibrium.jl "$targets" "$out/levels.csv"
"${j[@]}" test/pimc_ions.jl "${inputs[@]}" "$out/ions.csv"
"${j[@]}" test/ion_sound.jl "${inputs[@]}" "$targets" "$out/sound"
"${j[@]}" test/ion_minima.jl "${inputs[@]}" "$out/scan"
"${j[@]}" test/ion_published.jl "${inputs[@]}" "$targets" "$3" "$out/pub"
python3 -B test/check_ion_sound.py "$out/ref.csv" "$out/ions.csv" "$out/sound" "$out/results"
python3 -B test/check_ion_published.py "$3" "$out/scan" "$out/pub" "$out/results"
for name in results/{comparison,errors,moments,direct,faces} scan/{curve,stationary} sound/states pub/published
do
    gzip -dc "$d/${name##*/}.csv.gz" | cmp - "$out/$name.csv"
done
"${j[@]}" test/ion_isochores.jl "$out/levels.csv" "$3" "$out/isochores.csv"
python3 -B test/check_ion_isochores.py "$out/isochores.csv" "$out/response.svg"
gzip -dc "$d/isochores.csv.gz" | cmp - "$out/isochores.csv"
cmp "$d/response.svg" "$out/response.svg"
