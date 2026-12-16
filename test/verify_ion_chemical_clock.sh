#!/bin/bash
# Reconstruct all six schedules and optional independent fresh-process checks.
set -euo pipefail
[[ $# == 1 || $# == 3 ]] || { echo 'Expected NEW_OUT [SOLVER_REPO TABLES]' >&2; exit 2; }
export PYTHONPATH=test:scripts OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_CPU_THREADS=1
out=$1
d=docs/verification/lw-predictor/origin/chemistry
mkdir "$out"
bash test/verify_ion_origin_refine.sh "$out/parent"
(cd "$d" && shasum -a 256 -c archive.sha256)
for file in cloud tight; do
    xz -T1 -dc "$d/$file.tar.xz" | tar -xkf - -C "$out"
done
python3 -B test/check_ion_chemical_clock.py "$out/parent" "$out" "$out/results"
diff -r "$d/results" "$out/results"
python3 -B - "$d" "$out" <<'PY'
from pathlib import Path
import hashlib,runpy,sys
src,dst=map(Path,sys.argv[1:])
page=runpy.run_path("scripts/explorer/serve.py")["chemistry_page"](dst.resolve())
if hashlib.sha256(page).hexdigest()!=(src/"replay.sha256").read_text().strip():
    raise ValueError("Changed chemistry replay")
(dst/"chemistry.html").write_bytes(page)
PY
if [[ $# == 3 ]]; then
    project="$out/solver"
    mkdir "$project"
    git -C "$2" archive 120003318eaebd428f903c4f692fac9b82441a35 -- src scripts test Project.toml data configs | tar -xf - -C "$project"
    cp docs/verification/abn02-manifest.toml "$project/Manifest.toml"
    j=(julia --startup-file=no --compiled-modules=existing -O1 -t1 --project="$project")
    args=("$out/parent/base/initial" "$3")
    "${j[@]}" test/test_ion_chemical_clock.jl "${args[@]}" "$out"
    "${j[@]}" test/ion_chemical_clock.jl "${args[@]}" "$out/cold" 0.01 6.862200687678322e11 "$out/c10/step-59/checkpoint"
    diff -r "$out/c10/step-60" "$out/cold/step-60"
    for name in c20 c10 c5; do
        limit=$(python3 -c 'import sys;print(int(sys.argv[1][1:])/1000)' "$name")
        "${j[@]}" test/ion_electron_sources.jl "${args[@]}" "$out/$name" "$out/rebuilt-$name" "$limit"
        diff -r "$out/$name-src" "$out/rebuilt-$name"
    done
fi
