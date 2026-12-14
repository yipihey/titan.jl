#!/usr/bin/env bash
# From the verification root. Only OUT is written. No advancing solve.
set -euo pipefail
: "${OUT:?Fresh absolute directory}" "${TABLES:?Registered inputs}" "${STAGES:?Red impulse replay stages}"
: "${PARENT:?Run 54}" "${RED:?Run 55}" "${RED_SOLVER:?0757d84e checkout}"
: "${FIT:?Run 49}" "${TIGHT:?Run 50}" "${NESTED:?Run 51}" "${DENSITY_SOLVER:?f88990ef checkout}"
check_solver() {
  test "$(git -C "$1" rev-parse HEAD)" = "$2"
  git -C "$1" diff --quiet HEAD -- src configs data Project.toml
  echo "00d00cb87ef634a7a500005b76792f62019a8056eb6aaf99eff20e27114d8878  $1/Manifest.toml" | shasum -a 256 -c -
}
check_solver "$RED_SOLVER" 0757d84eff4e53f2986aaeebe3f0e2b902129bc6
check_solver "$DENSITY_SOLVER" f88990ef899d7d68bc3b3cdea4d613c3a2f61d34
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1 UV_THREADPOOL_SIZE=1
mkdir "$OUT"
p=docs/verification/red/startup/pressure
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1)
"${j[@]}" --project="$RED_SOLVER" "$p/sample.jl" "$PARENT" "$RED" "$STAGES" "$OUT/source"
python3 -B "$p/pressure.py" "$OUT/source" "$STAGES" "$OUT/result"
"${j[@]}" --project="$RED_SOLVER" "$p/acoustic.jl" "$PARENT" "$RED" "$OUT/wave"
"${j[@]}" --project="$DENSITY_SOLVER" "$p/nested.jl" "$FIT" "$TIGHT" "$NESTED" "$OUT/nested"
"${j[@]}" --project="$RED_SOLVER" "$p/sampling.jl" "$PARENT" "$RED" "$TABLES" "$OUT/sampling"
for item in result/trace result/impulse wave/response wave/sources nested/nested sampling/initial sampling/trial
do
  cmp "$OUT/$item.csv" "$p/${item#*/}.csv"
done
