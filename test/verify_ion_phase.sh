#!/bin/bash
# Extend the verified prefixes without replaying any missing intervals.
set -euo pipefail
[[ $# == 1 ]] || { echo 'Expected NEW_OUT' >&2; exit 2; }
export PYTHONPATH=test:scripts OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=$1
mesh=docs/verification/primordial-cell/stages/transport/lines/moving/turn/approach/paired/crossing/refined/clock/mesh
seed=docs/verification/z19-ion-secant/characteristics/coupled/restart/transition/mixed/early260/leg
boundary=docs/verification/primordial-cell/stages/dynamics/boundary.toml
bash test/verify_ion_mesh.sh "$out"
(cd "$mesh/density" && shasum -a 256 -c archive.sha256)
xz -T1 -dc "$mesh/density/continuation.tar.xz" | tar -xkf - -C "$out"
python3 -B test/report_ion_mesh.py "$out" "$out/level2" "$seed" "$boundary" "$out/middle" 200000
mkdir "$out/expected"
cp "$mesh/results/"*.csv "$out/expected/"
cp "$mesh/density/results/"*.csv "$out/expected/"
diff -r "$out/expected" "$out/middle"
python3 -B test/publish_ion_mesh.py "$out" "$out/level2" "$seed" "$boundary" "$out/view"
python3 -B test/ion_mesh_phase.py "$out/view" "$out/middle" "$out/at-density.csv"
diff "$mesh/density/at-density.csv" "$out/at-density.csv"
