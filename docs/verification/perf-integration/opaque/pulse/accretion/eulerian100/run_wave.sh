#!/bin/sh
# Use the science-grid-band checkout and absolute input/output paths.
set -eu
base=$1
log=$2
out=$3
lit=$4
here=$(dirname "$0")
export JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
test "$(git rev-parse HEAD)" = df80c158876a93648dc8861e3cf27f1845631fbe
test -z "$(git status --porcelain --untracked-files=no)"
mkdir "$out"
bin/titan run z19 --existing-cache --cloud-msun 20000 --nz 219 --core-cells 4 \
    --refine-log 35 4 --refine-band 182 191 2 --inner-rsun 0.02316917068133499 \
    --rtol 0.0003125 --compatible-gravity-work --cia --matched-ir --reconstruct-ir \
    --support-msun 72.48364088190752 --h2-iteration midpoint_secant --h2-local-start \
    --h2-opaque-core --precond-lw --correct-thermal-groups --h2-tables "$lit" \
    --h2-spectrum racppk --compensated-density --compensated-exchange \
    --compensated-atomic-lines --out "$out/z219" --every 1 --snap 1 --steps 2 --wall 1200 \
    --until 3.15576e14 > "$out/initial.log" 2>&1
PYTHONPATH=scripts python3 -B "$here/band_check.py" "$base" "$out/z219" "$log" "$out/initial.log" 182 191 > "$out/initial.json"
python3 - "$out/z219" <<'PY'
import hashlib, pathlib, sys, tomllib
root = pathlib.Path(sys.argv[1])
s,c = (tomllib.loads((root/(name+".toml")).read_text()) for name in ("status","latest"))
if (s["state"],s["step"],s["time_s"],s["nz"]) != ("step_budget",2,5e6,219):
    raise SystemExit("unexpected initial stop")
if c["step"] != 2 or c["file"] != s["checkpoint"] or c["sha256"] != hashlib.sha256((root/"ck"/c["file"]).read_bytes()).hexdigest():
    raise SystemExit("checkpoint mismatch")
if c["runtime"]["threads"] != 1 or c["runtime"]["blas_threads"] != 1:
    raise SystemExit("thread count mismatch")
PY
exec bin/titan resume "$out/z219" --existing-cache --every 1 --snap 1 --wall 7200 --steps 150 \
    --until 2e13 --h2-tables "$lit"
