#!/usr/bin/env bash
# Check archived pairs or rerun each simulation in its own Julia process.
set -euo pipefail
[[ $# == 3 || $# == 6 ]] || {
    echo 'Expected SOLVER CLOUD_ROOT NEW_OUT [TABLES PIN SCHEDULE]' >&2
    exit 2
}
export PYTHONPATH=test:scripts JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
v=docs/verification/z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292
mass="$v/turn/mass"
d="$mass/transport/coupled"
solver=$1
root=$2
out=$3
work="$out/pairs"
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1)
mkdir "$out"
mkdir "$work" "$out/prior"
(cd "$mass" && shasum -a 256 -c archive.sha256)
xz -T1 -dc "$mass/trials.tar.xz" | tar -xf - -C "$out/prior" x8 ref
if [[ $# == 6 ]]; then
    candidate="$out/project"
    mkdir "$candidate"
    git archive 1515ce5e2fa9dfaeb19d2c46064205e529e501b1 src scripts data Project.toml test bin configs |
        tar -xf - -C "$candidate"
    cp "$solver/Manifest.toml" "$candidate/"
    cp -R "$out/prior/ref" "$work/ref"
    inputs=("$4" "$root" "$5" "$6")
    for name in control trial original free; do
        project=$solver
        opts=()
        args=()
        stop=303
        if [[ "$name" == control || "$name" == trial ]]; then
            opts=(-L scripts/ir_refine_restart.jl)
            args=("$work/ref/steps.csv" 8)
            stop=299
        fi
        opts+=(-L scripts/mixed_energy_observer.jl -L scripts/observe_hot_stages.jl)
        if [[ "$name" == trial || "$name" == free ]]; then
            project=$candidate
            opts+=(-L scripts/ir_ray_trial.jl)
        fi
        "${j[@]}" --project="$project" "${opts[@]}" scripts/ir_mixed_trial.jl \
            ${args[@]+"${args[@]}"} "${inputs[@]}" "$v/leg/checkpoint-291" "$stop" "$work/$name"
    done
    "${j[@]}" --project="$candidate" -L scripts/mixed_energy_observer.jl -L scripts/observe_hot_stages.jl \
        -L scripts/ir_ray_trial.jl scripts/ir_mixed_trial.jl "${inputs[@]}" "$work/free/checkpoint-293" 297 "$work/resumed"
    "${j[@]}" --project="$solver" test/cloud_core_replay.jl "${inputs[@]}" \
        "$v/leg" "$work/profiles" 291 303 --series "$work/original"
    "${j[@]}" --project="$solver" scripts/hot_chemistry.jl "${inputs[@]}" \
        "$work/original" "$work/chemistry" 200 292 303
else
    (cd "$d" && shasum -a 256 -c archive.sha256)
    xz -T1 -dc "$d/pairs.tar.xz" | tar -xf - -C "$work"
    xz -T1 -dc "$d/resumed.tar.xz" | tar -xf - -C "$work"
fi
"${j[@]}" --project="$solver" test/check_ir_mixed_history.jl "$work/free" "$work/resumed" 293 297 "$out/resumed.csv"
bash test/verify_hot_steps.sh --lw original "$v/leg" "$work" "$work/audit" "${j[@]}" --project="$solver"
{ head -1 "$work/audit/history.csv"; sed -n '4,7p' "$work/audit/history.csv"; } | cmp - "$out/resumed.csv"
python3 -B test/check_ray_cloud.py "$work" "$out/prior/x8" "$out/results" "$root" "$out/view"
cp "$work/audit/closure.csv" "$work/audit/lw-midpoints.csv" "$out/results/"
if [[ $# == 3 ]]; then
    diff -r "$d/results" "$out/results"
    diff -r "$d/view" "$out/view"
fi
