#!/bin/bash
# Verify the published LW stopping experiment, including its three
# distinct angular histories. Run from the verification checkout.
set -euo pipefail
if [[ $# != 7 ]]; then
    echo 'Expected ORIGINAL_PROJECT LW_PROJECT TABLES RUN PIN SCHEDULE NEW_DIR' >&2
    exit 2
fi
export JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH=test:scripts
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$1")
lw=$2
run=$4
inputs=("$3" "$run" "$5" "$6")
out=$7
root=docs/verification/lw-predictor
r=docs/verification/z19-ion-secant/characteristics/coupled/restart
mkdir "$out"
tar -xJf "$root/replays.tar.xz" -C "$out"
"${j[@]}" scripts/pack_ir_coupled.jl unpack "$r/through230/cloud.h5" "$out/series"
python3 -B test/test_guarded_lw.py "$run/config.toml" "$out/mixed"
python3 -B test/test_lw_dose.py
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$lw" test/test_lw_predictor_guard.jl
python3 -B test/check_guarded_lw.py "$run/config.toml" "$out/control" "$out/mixed" "$out/mixed-checks" mixed "$out/series" "$lw"
python3 -B test/check_guarded_lw.py "$run/config.toml" "$r/through210/native/trial" "$out/warm" "$out/warm-checks" warm
python3 -B test/check_guarded_lw.py "$run/config.toml" "$r/through210/pulse/full" "$out/pulse" "$out/pulse-checks" pulse
"${j[@]}" test/check_ir_mixed_history.jl "$r/through230" "$out/mixed" 230 234 "$out/mixed-checks/history.csv"
for name in warm mixed pulse
do
    diff -r "$root/$name-checks" "$out/$name-checks"
    "${j[@]}" test/check_guarded_lw.jl "${inputs[@]}" "$lw" "$r" "$name" "$out/$name" "$out/$name-rays"
    diff -r "$root/$name-rays" "$out/$name-rays"
done
