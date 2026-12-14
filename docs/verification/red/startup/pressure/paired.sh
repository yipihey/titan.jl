#!/usr/bin/env bash
# Compare completed histories at the common reference clock.
set -euo pipefail
: "${PARENT:?Run 54}" "${SUBSET:?Alternate coupled run}" "${RED_SOLVER:?0757d84e checkout}" "${DEST:?New output directory}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1 UV_THREADPOOL_SIZE=1
test "$(git -C "$RED_SOLVER" rev-parse HEAD)" = 0757d84eff4e53f2986aaeebe3f0e2b902129bc6
git -C "$RED_SOLVER" diff --quiet HEAD -- src configs data Project.toml
cmp "$RED_SOLVER/Manifest.toml" "$PARENT/Manifest.toml"
p=docs/verification/red/startup/pressure
last=$(python3 -B - "$PARENT" "$SUBSET" <<'PY'
import csv,sys
from pathlib import Path
def clocks(root):
    with (Path(root)/"solver.csv").open() as stream:
        return {int(r["step"]):(float(r["time_s"]),float(r["time_lo_s"])) for r in csv.DictReader(stream)}
target = clocks(sys.argv[1])[27]
step, = (k for k,t in clocks(sys.argv[2]).items() if t==target)
print(step)
PY
)
mkdir "$DEST"
python3 -B scripts/cloud_prefix.py "$SUBSET" "$last" "$DEST/record" --extend
python3 -B scripts/red_reversal.py "$PARENT" 27 --sampling "$SUBSET" "$last" > "$DEST/matched.csv"
python3 -B scripts/red_reversal.py "$PARENT" 27 --core > "$DEST/control.csv"
python3 -B scripts/red_reversal.py "$SUBSET" "$last" --core > "$DEST/subset.csv"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$RED_SOLVER" \
  "$p/coupled.jl" "$PARENT" "$SUBSET" "$DEST/record/prefix.sha256" "$last" "$DEST/clocks.csv"
python3 -B "$p/plot.py" "$PARENT" "$SUBSET" "$last" > "$DEST/wave.svg"
rsvg-convert -w 1350 "$DEST/wave.svg" -o "$DEST/wave.png"
