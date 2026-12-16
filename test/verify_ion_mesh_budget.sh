#!/bin/bash
# Join only the completed 115-shell histories to the archived 200,000 s prefixes.
set -euo pipefail
[[ $# == 1 ]] || { echo 'Expected NEW_OUT' >&2; exit 2; }
export PYTHONPATH=test:scripts OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=$1
clock=docs/verification/primordial-cell/stages/transport/lines/moving/turn/approach/paired/crossing/refined/clock
mesh="$clock/mesh"
d="$mesh/density/endpoint"
seed=docs/verification/z19-ion-secant/characteristics/coupled/restart/transition/mixed/early260/leg
boundary=docs/verification/primordial-cell/stages/dynamics/boundary.toml
mkdir "$out"
(cd "$clock" && grep '  level2.tar.xz$' archive.sha256 | shasum -a 256 -c -)
(cd "$mesh" && grep '  early.tar.xz$' archive.sha256 | shasum -a 256 -c -)
(cd "$mesh/density" && grep '  continuation.tar.xz$' archive.sha256 | shasum -a 256 -c -)
(cd "$d" && shasum -a 256 -c archive.sha256)
for file in "$clock/level2" "$mesh/early" "$mesh/density/continuation" "$d/flat" "$d/t2"; do
    xz -T1 -dc "$file.tar.xz" | tar -xkf - -C "$out"
done
python3 -B test/ion_mesh_budget.py "$out" "$out/level2" "$seed" "$boundary" "$out/budget"
diff -r "$d/budget" "$out/budget"
cat "$out/budget/summary.csv"
