#!/bin/bash
# Logs live beside the run so creation of the directory remains exclusive.
set -eu
out=${1:?usage: launch_production.sh OUT [MAX_STEPS WALL_H CK_EVERY SNAP_EVERY]}
mkdir -p "$(dirname "$out")"
root=$(cd "$(dirname "$0")/.." && pwd)
log=$(mktemp "${out%/}.run.XXXXXX")
echo "Logging to $log"
code=0
julia --startup-file=no -t "${JULIA_NUM_THREADS:-2}" --project="$root" "$root/scripts/run_production.jl" "$@" >"$log" 2>&1 || code=$?
echo "===== EXIT $code =====" >>"$log"
exit "$code"
