#!/usr/bin/env bash
# Start in the verification checkout. All paths are absolute.
set -euo pipefail
: "${OUT:?Fresh output directory}" "${TABLES:?Table directory}" "${RUN:?Run 57}"
: "${PARENT:?Original solver checkout}" "${SOLVER:?Corrected solver checkout}"
check() {
    [[ $(git -C "$1" rev-parse HEAD) == "$2" ]]
    git -C "$1" diff --quiet HEAD -- src test scripts bin Project.toml
    echo "00d00cb87ef634a7a500005b76792f62019a8056eb6aaf99eff20e27114d8878  $1/Manifest.toml" | shasum -a 256 -c -
}
check "$PARENT" b91573356942a29e21d3690e5b57d1aa4498aa43
check "$SOLVER" f9eb08e31ea454edcf9b5a154db5689fe619a5a4
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1 UV_THREADPOOL_SIZE=1
mkdir "$OUT"
d=docs/verification/z19-density
ref="$d/surface/later/trace/window/midpoint"
p="$ref/gravity"
cat "$d/startup/prefix.sha256" "$d/surface/later/prefix.sha256" > "$OUT/prefix.sha256"
args=("$TABLES" "$RUN" "$OUT/prefix.sha256")
j=(julia --compiled-modules=existing -O2 -t1 --startup-file=no)
"${j[@]}" --project="$PARENT" scripts/midpoint_energy_window.jl "${args[@]}" "$ref/budgets.csv" "$OUT/raw"
"${j[@]}" --project="$PARENT" scripts/partition_midpoint_window.jl "${args[@]}" "$OUT/raw" "$OUT/terms"
"${j[@]}" --project="$SOLVER" scripts/cloud_retry_window.jl "${args[@]}" "$OUT/native" 259 263 0 --native
"${j[@]}" --project="$SOLVER" test/check_retry_restart.jl "${args[@]}" "$OUT/native" "$OUT/restart" 259 263 --native
"${j[@]}" --project="$SOLVER" scripts/midpoint_energy_window.jl "${args[@]}" "$ref/budgets.csv" "$OUT/split" "$OUT/raw"
"${j[@]}" --project="$SOLVER" scripts/partition_midpoint_window.jl "${args[@]}" "$OUT/split" "$OUT/corrected" "$OUT/raw"
python3 -B test/check_binding_window.py "$RUN" "$OUT" "$OUT/report" --split
for name in terms/terms terms/binding raw/budgets split/budgets native/sequence native/radiation \
            corrected/terms corrected/binding report/window report/endpoints report/stages \
            report/corrected-stages report/envelope report/resolution report/profiles; do
    cmp "$p/$name.csv" "$OUT/$name.csv"
done
if [[ ${1:-} == gates ]]; then
    export TITAN_JULIA_PATH="$(command -v julia)"
    mkdir "$OUT/bin"
    cat > "$OUT/bin/julia" <<'SH'
#!/bin/sh
exec "$TITAN_JULIA_PATH" --compiled-modules=existing -O2 -t1 "$@"
SH
    chmod +x "$OUT/bin/julia"
    export PATH="$OUT/bin:$PATH"
    cd "$SOLVER"
    bin/titan list-problems
    bin/titan test smoke
    julia --startup-file=no --project=. -O0 test/test_gravity_work.jl
    bin/titan run eulerian --out "$OUT/euler" --nz 12 --steps 2
    bin/titan status "$OUT/euler"
    "$PARENT/bin/titan" run eulerian --out "$OUT/euler-parent" --nz 12 --steps 2
    h5diff -q "$OUT/euler/ck/ck_000000002.h5" "$OUT/euler-parent/ck/ck_000000002.h5"
    cmp "$OUT/euler/export/frames.f32" "$OUT/euler-parent/export/frames.f32"
    cmp "$OUT/euler/conservation.csv" "$OUT/euler-parent/conservation.csv"
    for tier in solver workflow production; do
        bin/titan test "$tier"
    done
fi
