#!/bin/bash
# Run from the verification checkout. Use absolute paths for the solver,
# the v1 literature data and a new output directory.
set -euo pipefail
solver=${1:?solver checkout}
tables=${2:?v1 literature}
out=${3:?new directory}
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONPATH=test:scripts
test -z "$(git -C "$solver" status --porcelain)"
mkdir "$out"
git -C "$solver" rev-parse HEAD >"$out/revision"
common=(--wall 3600 --h2-tables "$tables" --existing-cache --every 1 --snap 1 --until 3.15576e14)
start_cloud() {
    "$solver/bin/titan" run z19 --cloud-msun 20000 --nz 101 --core-cells 1 \
        --inner-rsun 0.02316917068133499 --rtol 0.0003125 --compatible-gravity-work \
        --cia --matched-ir --support-msun 72.48364088190752 --h2-iteration secant \
        --precond-lw --correct-thermal-groups --h2-spectrum racppk --reconstruct-ir \
        --compensated-density --compensated-exchange --compensated-atomic-lines \
        "${common[@]}" --out "$1" --steps "$2"
}
start_cloud "$out/direct" 12 >"$out/direct.log" 2>&1
"$solver/bin/titan" status "$out/direct" >"$out/status.json"
start_cloud "$out/split" 6 >"$out/split.log" 2>&1
"$solver/bin/titan" resume "$out/split" "${common[@]}" --steps 6 >"$out/resume.log" 2>&1
python3 -B scripts/check_cloud_resume.py "$out/direct" "$out/split" --fresh >"$out/work.csv"
cat "$out/work.csv"
