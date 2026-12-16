#!/usr/bin/env bash
# Verify the recorded 291-292 refinement from the repository root.
set -euo pipefail
[[ $# == 3 ]] || { echo "Expected CLOUD_ROOT SOLVER_PROJECT NEW_OUT" >&2; exit 2; }
export PYTHONPATH=test:scripts JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$2")
v=docs/verification/z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292
d="$v/turn/mass"
ion=docs/verification/primordial-cell/stages/motion
out=$3
mkdir "$out"
mkdir "$out/ion"
(cd "$d" && shasum -a 256 -c archive.sha256)
xz -dc -T1 "$d/trials.tar.xz" | tar -xf - -C "$out"
(cd "$ion" && shasum -a 256 -c archive.sha256)
xz -dc -T1 "$ion/trials.tar.xz" | tar -xf - -C "$out/ion" \
    shell-hermite/motion.csv shell-linear/motion.csv shell-spline/motion.csv
tail -99 "$v/support/faces.csv" | cmp - <(tail -99 "$out/original/x1/faces.csv")
for n in 8 16 32; do
    bash test/verify_hot_steps.sh --lw "x$n" "$v/leg" "$out" "$out/check-x$n" "${j[@]}"
done
python3 -B test/check_core_motion.py "$out" "$1" "$out/results"
python3 -B test/plot_ion_motion.py "$out/ion" "$out/results/velocity.svg" "$out/results/motion.csv"
diff -r "$d/results" "$out/results"
python3 -B test/pack_core_motion.py "$out" "$1" 32 "$out/view"
diff -r "$d/view" "$out/view"
