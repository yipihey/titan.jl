#!/bin/sh
# Invoke from the science-grid-ramp checkout. Use absolute paths.
set -eu
base=$1
out=$2
lit=$3
here=$(dirname "$0")
export JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
test "$(git rev-parse HEAD)" = 4f5d6d60f70f2dfdd6c64d893525b48ea0ce9cee
test -z "$(git status --porcelain --untracked-files=no)"
test ! -e "$out"
bin/titan run z19 --existing-cache --cloud-msun 20000 --nz 218 --core-cells 4 \
    --refine-log 38 4 --grade-log 12 --inner-rsun 0.02316917068133499 \
    --rtol 0.0003125 --compatible-gravity-work --cia --matched-ir --reconstruct-ir \
    --support-msun 72.48364088190752 --h2-iteration midpoint_secant --h2-local-start \
    --h2-opaque-core --precond-lw --correct-thermal-groups --h2-tables "$lit" \
    --h2-spectrum racppk --compensated-density --compensated-exchange \
    --compensated-atomic-lines --out "$out" --every 1 --snap 1 --steps 2 --wall 1200 --until 3.15576e14
PYTHONPATH=scripts python3 -B "$here/outward_check.py" "$base" "$out" 3
# Resume only after a complete checkpoint and the planned stopping condition.
stage() {
    python3 - "$out" "$1" <<'PY'
import hashlib, pathlib, sys, tomllib
root = pathlib.Path(sys.argv[1])
s, c = (tomllib.loads((root / (key+".toml")).read_text()) for key in ("status","latest"))
if s["nz"] != 218 or (s["state"],s["time_s"]) != (sys.argv[2], {"step_budget":5e6,"target":134938237027785.12}[sys.argv[2]]):
    raise SystemExit("unexpected stop")
if s["step"] != c["step"] or s["checkpoint"] != c["file"] or c["sha256"] != hashlib.sha256((root/"ck"/c["file"]).read_bytes()).hexdigest():
    raise SystemExit("checkpoint mismatch")
if c["runtime"]["threads"] != 1 or c["runtime"]["blas_threads"] != 1:
    raise SystemExit("thread count mismatch")
print(s["step"])
PY
}
first=$(stage step_budget)
test "$first" = 2
bin/titan resume "$out" --existing-cache --every 1 --snap 1 --wall 21600 --steps 400 \
    --until 134938237027785.12 --h2-tables "$lit"
second=$(stage target)
exec bin/titan resume "$out" --existing-cache --every 1 --snap 1 --wall 64800 --steps "$((750-second))" \
    --until 136737413521488.9 --h2-tables "$lit"
