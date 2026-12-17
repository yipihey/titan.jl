#!/bin/bash
# Recover complete solver evidence and publish the four independent remaps.
set -euo pipefail
export PYTHONPATH=test:scripts OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
[[ $# == 1 ]] || { echo 'Expected NEW_OUT' >&2; exit 2; }
out=$1
d=docs/verification/primordial-cell/stages/transport/lines/moving/turn/approach/paired/crossing/refined/clock/mesh/work/wave/reconstruction/motion
seed=docs/verification/z19-ion-secant/characteristics/coupled/restart/transition/mixed/early260/leg
boundary=docs/verification/primordial-cell/stages/dynamics/boundary.toml
python3 -B test/test_ion_lw_work.py
bash test/verify_ion_pressure_start.sh "$out"
(cd "$d" && shasum -a 256 -c archive.sha256)
for file in front m4; do
    xz -T1 -dc "$d/$file.tar.xz" | tar -xkf - -C "$out"
done
for field in start bath; do
    cmp "$out/m4/step-1/$field.csv" "$out/first/m4/step-1/$field.csv"
done
python3 -B test/ion_inner_wave.py "$out" "$seed" "$boundary" "$out/motion" 100000 t8 g8 m4 m8
inputs=("$out" "$out/level2" "$seed" "$boundary")
python3 -B test/report_ion_mesh.py "${inputs[@]}" "$out/compare" 100000 \
    --t8 "$out/t8" --g8 "$out/g8" --m4 "$out/m4" --m8 "$out/m8"
for table in peaks attempts history; do
    cmp "$d/$table.csv" "$out/motion/$table.csv"
done
for table in summary rms; do
    cmp "$d/$table.csv" "$out/compare/$table.csv"
done
python3 -B test/publish_ion_mesh.py "${inputs[@]}" "$out/view" --front
python3 -B test/test_ion_lw_work.py "$out/view" "$d"
