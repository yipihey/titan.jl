#!/bin/bash
# Check new or unarchived integrations. Never overwrite a prior audit.
set -euo pipefail
if [[ $# != 3 ]]; then
    echo 'Expected SOLVER_PROJECT RUNS NEW_DIRECTORY' >&2
    exit 2
fi
export JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH=test:scripts
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$1")
base=docs/verification/z19-ion-secant/characteristics/coupled/restart/transition/mixed/early260/leg
runs=$2
out=$3
python3 -B test/check_ir_workspace.py "$runs" "$out"
"${j[@]}" test/test_mixed_ir_workspace.jl
"${j[@]}" test/check_reuse_frozen_ir.jl "$runs/reference" "$runs/reuse" "$runs/resumed"
"${j[@]}" test/check_ir_mixed_history.jl "$base" "$runs/reuse" 256 259 "$out/history.csv"
"${j[@]}" test/check_ir_mixed_history.jl "$runs/reuse" "$runs/resumed" 257 259 "$out/restarted.csv"
{ head -1 "$out/history.csv"; tail -2 "$out/history.csv"; } | cmp - "$out/restarted.csv"
