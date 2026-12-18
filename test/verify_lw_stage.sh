#!/bin/bash
# Compare a fresh three-case run or unpack the archived live stages.
set -euo pipefail
[[ $# == 2 || $# == 3 ]] || { echo "Expected LW_PROJECT NEW_OUT [LIVE_RUNS]" >&2; exit 2; }
export PYTHONPATH=test:scripts
export JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_NUM_GC_THREADS=1
export JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
d=docs/verification/lw-predictor
out=$2
mkdir "$out"
mkdir "$out/base"
tar -xzf "$d/replays.tar.gz" -C "$out/base" warm mixed pulse
if [[ $# == 3 ]]
then
    live=$3
else
    live="$out/live"
    mkdir "$live"
    tar -xJf "$d/stage/live.tar.xz" -C "$live"
fi
julia --startup-file=no --compiled-modules=existing -t1 -O2 --project="$1" test/test_lw_stage_energy.jl
for name in warm mixed pulse
do
    python3 -B test/check_lw_stage_energy.py "$out/base/$name" "$live/$name" "$name" "$out/$name.csv"
    cmp "$out/$name.csv" "$d/stage/$name.csv"
done
python3 -B test/check_lw_margins.py "$live" "$out/margins.csv"
cmp "$out/margins.csv" "$d/stage/margins.csv"
