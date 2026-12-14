#!/usr/bin/env bash
# From the verification checkout root. Use absolute paths and a fresh OUT.
set -euo pipefail
: "${OUT:?New directory}" "${TABLES:?Table directory}" "${FINE:?Run 58}" "${RUN:?Run 57}"
: "${BASE:?2ac3f0ee checkout}" "${SOLVER:?a405154d checkout}"
: "${RED_SOLVER:?0757d84e checkout}" "${RED:?Run 55}" "${STAGES:?Red impulse stages}"
check_project() {
  [[ $(git -C "$1" rev-parse HEAD) == "$2" ]]
  git -C "$1" diff --quiet HEAD -- src test scripts benchmarks bin Project.toml
  echo "00d00cb87ef634a7a500005b76792f62019a8056eb6aaf99eff20e27114d8878  $1/Manifest.toml" | shasum -a 256 -c -
}
check_project "$BASE" 2ac3f0ee657227d3ec0dd5ed79012cb0ff04bd5f
check_project "$SOLVER" a405154dbba388f4fdc90e462087c70ffc474464
check_project "$RED_SOLVER" 0757d84eff4e53f2986aaeebe3f0e2b902129bc6
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1 UV_THREADPOOL_SIZE=1
d=docs/verification/z19-density
p="$d/eddy-exchange"
mkdir "$OUT"
# The managed CLI invokes julia from PATH. Use the same compiler flags as
# the standalone replays. The smoke tier overrides optimization to -O0.
export TITAN_JULIA_PATH="$(command -v julia)"
mkdir "$OUT/bin"
cat > "$OUT/bin/julia" <<'SH'
#!/bin/sh
exec "$TITAN_JULIA_PATH" --compiled-modules=existing -O2 -t1 "$@"
SH
chmod +x "$OUT/bin/julia"
export PATH="$OUT/bin:$PATH"
cat "$d"/{startup,continuation,crossing,origin,fallback,thermo,molecular,iteration,opaque,sequence,destruction,hd-cycle,pool,surface,surface/later}/prefix.sha256 > "$OUT/57.sha256"
j=(julia --startup-file=no)
"${j[@]}" --project="$SOLVER" "$SOLVER/test/test_tdc_exchange.jl"
"${j[@]}" --project="$SOLVER" "$SOLVER/benchmarks/turbulent_power.jl" > "$OUT/power.csv"
replay() {
  "$1/bin/titan" run eulerian --out "$OUT/$2" --nz 12 --steps 2 --snap 1 --every 1
  "$1/bin/titan" status "$OUT/$2"
  "${j[@]}" --project="$1" "$p/replay.jl" "$TABLES" "$FINE" "$RUN" "$OUT/57.sha256" "$OUT/$3"
}
replay "$BASE" control base
replay "$SOLVER" candidate stream
"${j[@]}" --project="$SOLVER" "$p/compare.jl" "$OUT"
python3 -B test/check_rounding_eulerian.py "$OUT/control" "$OUT/candidate" "$OUT/eulerian.csv"
cmp "$OUT/control/export/frames.f32" "$OUT/candidate/export/frames.f32"
cmp "$OUT/control/export/track.csv" "$OUT/candidate/export/track.csv"
redpin=docs/verification/continuum/angular/continued/prefix.sha256
"${j[@]}" --project="$RED_SOLVER" "$p/red.jl" "$TABLES" "$RED" "$redpin" "$STAGES" "$OUT/red"
python3 -B "$p/check.py" "$OUT/base" "$OUT/stream" "$OUT/red" "$STAGES" "$OUT/analysis"
cmp "$p/eulerian.csv" "$OUT/eulerian.csv"
for name in energy terms shells red-energy red-shells red-pressure
do
  cmp "$p/$name.csv" "$OUT/analysis/$name.csv"
done
if [[ ${1:-} == gates ]]; then
  for tier in smoke workflow solver production
  do
    "$SOLVER/bin/titan" test "$tier"
  done
fi
