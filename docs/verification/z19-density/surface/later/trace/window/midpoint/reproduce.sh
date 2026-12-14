#!/usr/bin/env bash
# From the verification checkout. Use a fresh directory outside Run 57.
set -euo pipefail
: "${OUT:?New directory}" "${TABLES:?Table directory}" "${RUN:?Run 57}" "${SOLVER:?Solver checkout}"
: "${PARENT:?Solver parent checkout}"
[[ $(git -C "$PARENT" rev-parse HEAD) == a405154dbba388f4fdc90e462087c70ffc474464 ]]
git -C "$PARENT" diff --quiet HEAD -- src test scripts bin Project.toml
cmp "$PARENT/Manifest.toml" "$SOLVER/Manifest.toml"
[[ $(git -C "$SOLVER" rev-parse HEAD) == b91573356942a29e21d3690e5b57d1aa4498aa43 ]]
git -C "$SOLVER" diff --quiet HEAD -- src test scripts bin Project.toml
echo "00d00cb87ef634a7a500005b76792f62019a8056eb6aaf99eff20e27114d8878  $SOLVER/Manifest.toml" | shasum -a 256 -c -
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1 UV_THREADPOOL_SIZE=1
mkdir "$OUT"
d=docs/verification/z19-density
here="$d/surface/later/trace/window/midpoint"
cat "$d/startup/prefix.sha256" "$d/surface/later/prefix.sha256" > "$OUT/prefix.sha256"
julia --compiled-modules=existing -O2 -t1 --startup-file=no --project="$SOLVER" \
    scripts/check_midpoint_retry.jl "$TABLES" "$RUN" "$OUT/prefix.sha256" "$OUT/trial"
for name in checks steps budgets; do
    cmp "$here/$name.csv" "$OUT/trial/$name.csv"
done
julia --compiled-modules=existing -O2 -t1 --startup-file=no --project="$PARENT" \
    scripts/cloud_retry_window.jl "$TABLES" "$RUN" "$OUT/prefix.sha256" "$OUT/parent" 259 263 0 --native
for name in sequence radiation; do
    cmp "$here/parent/$name.csv" "$OUT/parent/$name.csv"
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
    julia --startup-file=no --project=. -O0 test/test_transient_ir.jl
    bin/titan run eulerian --out "$OUT/euler" --nz 12 --steps 2
    bin/titan status "$OUT/euler"
    "$PARENT/bin/titan" run eulerian --out "$OUT/euler-parent" --nz 12 --steps 2
    for f in ck_000000000.h5 ck_000000002.h5; do
        h5diff -q "$OUT/euler/ck/$f" "$OUT/euler-parent/ck/$f"
    done
    cmp "$OUT/euler/export/frames.f32" "$OUT/euler-parent/export/frames.f32"
    cmp "$OUT/euler/conservation.csv" "$OUT/euler-parent/conservation.csv"
    for tier in workflow solver production; do
        bin/titan test "$tier"
    done
fi
