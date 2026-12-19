#!/bin/bash
# Publish one run to the explorer data root and regenerate runs.json.  No git, no network.
#   refresh.sh <rundir> <name> [dataroot]
# <rundir>   a run directory of scripts/run_production.jl (ck/, run_*.log, optionally export/ written by the live recorder)
# <name>     the run's directory name under the data root (and its key in runs.json)
# dataroot   default $EXPLORER_DATA, else /zpool/nvme/data/tabel_scratch/titan_popiii/explorer/data
# If <rundir>/export/frames.json exists it is copied; otherwise scripts/export_checkpoints.jl runs on a COPY of the
# checkpoints (scratch: $EXPLORER_SCRATCH, default <dataroot>/../rec) and the result is the data.  The newest run_*.log is
# copied as <name>/run.log (status, perf.csv fallback).  Julia, if needed, runs on NUMA node 10 with 8 threads.
set -euo pipefail
rundir=$(readlink -f "${1:?rundir}"); name=${2:?name}
root=${3:-${EXPLORER_DATA:-/zpool/nvme/data/tabel_scratch/titan_popiii/explorer/data}}
repo=$(cd "$(dirname "$0")/../.." && pwd)
scratch=${EXPLORER_SCRATCH:-$(dirname "$root")/rec}
dest="$root/$name"; mkdir -p "$dest"
if [ -f "$rundir/export/frames.json" ]; then
  src="$rundir/export"
else
  work="$scratch/${name}_copy"; mkdir -p "$work/ck"
  cp -n "$rundir"/ck/ck_*.h5 "$work/ck/"          # checkpoints are written by tmp + rename: copying is safe
  src="$scratch/${name}_export.$$"; rm -rf "$src"
  (cd "$repo" && numactl --cpunodebind=10 --preferred=10 julia -t 8 --project=. scripts/export_checkpoints.jl "$work" "$src")
fi
# frames.f32 first, frames.json last: a reader that sees the new index finds the data it describes (the page checks the length)
for f in frames.f32 track.csv perf.csv; do [ -f "$src/$f" ] && cp "$src/$f" "$dest/$f.tmp" && mv "$dest/$f.tmp" "$dest/$f"; done
cp "$src/frames.json" "$dest/frames.json.tmp" && mv "$dest/frames.json.tmp" "$dest/frames.json"
log=$(ls -t "$rundir"/run_*.log 2>/dev/null | head -1 || true)
[ -n "$log" ] && cp -p "$log" "$dest/run.log"
python3 "$repo/scripts/explorer/make_manifest.py" "$root"
