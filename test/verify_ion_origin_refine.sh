#!/bin/bash
# Audit saved refinements, and optionally repeat a cold step on the corrected solver.
set -euo pipefail
[[ $# == 1 || $# == 3 ]] || { echo 'Expected NEW_OUT [SOLVER_REPO TABLES]' >&2; exit 2; }
export PYTHONPATH=test:scripts OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_CPU_THREADS=1
out=$1
d=docs/verification/lw-predictor/origin/refine
mkdir "$out"
bash test/verify_ion_origin.sh "$out/base"
(cd "$d" && shasum -a 256 -c archive.sha256)
xz -T1 -dc "$d/refine.tar.xz" | tar -xkf - -C "$out"
python3 -B test/check_ion_origin_refine.py "$out/base" "$out" "$out/results"
diff -r "$d/results" "$out/results"
if [[ $# == 3 ]]; then
    repo=$2
    tables=$3
    check_solver() {
        local project="$out/$1" revision=$2 result="$out/$3"
        shift 3
        mkdir "$project"
        git -C "$repo" archive "$revision" -- src scripts test Project.toml data configs | tar -xf - -C "$project"
        cp docs/verification/abn02-manifest.toml "$project/Manifest.toml"
        julia --startup-file=no --compiled-modules=existing -O1 -t1 --project="$project" \
            test/ion_origin_refine.jl "$out/base/initial" "$tables" "$result" 2 \
            4.288875429798951e10 6.862200687678322e11 "$@"
    }
    check_solver solver 11f27233095e4660c8ba2e4dc31d9659df74d47d cold "$out/ir2/step-3/checkpoint"
    diff -r "$out/ir2/step-4" "$out/cold/step-4"
    # A separate mechanical change specializes matrix assembly. Use a
    # fresh project and start from the initial input under its own hash.
    check_solver block 120003318eaebd428f903c4f692fac9b82441a35 matrix
    diff -qr -x latest.toml "$out/ir2" "$out/matrix"
    python3 -B - "$out" <<'PY'
import hashlib, sys, tomllib
from pathlib import Path

root=Path(sys.argv[1])
name="scripts/ion_motion.jl"
for i in range(1,5):
    a,b=[tomllib.loads((root/run/f"step-{i}/checkpoint/latest.toml").read_text())
         for run in ("ir2","matrix")]
    for record,project in ((a,"solver"),(b,"block")):
        source=record["contract"]["solver"].pop(name)
        if source!=hashlib.sha256((root/project/name).read_bytes()).hexdigest():
            raise ValueError("Unexpected ion_motion source")
    if a!=b:
        raise ValueError("Unexpected metadata change")
PY
fi
