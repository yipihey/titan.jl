#!/bin/bash
# Reconstruct earlier moving-shell and closed continuum experiments.
set -euo pipefail
[[ $# == 1 || $# == 3 ]] || { echo 'Expected NEW_OUT [IV TABLES]' >&2; exit 2; }
export PYTHONPATH=test:scripts JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=$1
d=docs/verification/primordial-cell/stages/early
boundary="$d/../dynamics"
cloud=docs/verification/z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/turn/mass/transport/coupled
mkdir "$out"
mkdir "$out/trials"
(cd "$cloud" && shasum -a 256 -c archive.sha256)
(cd "$d" && shasum -a 256 -c archive.sha256)
xz -T1 -dc "$cloud/pairs.tar.xz" | tar -xf - -C "$out" original
xz -T1 -dc "$d/trials.tar.xz" | tar -xf - -C "$out/trials"
cases=(254-16 260-4 260-8 260-16 278-4)
if [[ $# == 3 ]]; then
    j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$2")
    fresh="$out/fresh"
    mkdir "$fresh"
    "${j[@]}" "$2/test/test_ion_lw_budget.jl"
    "${j[@]}" "$2/test/test_ion_exchange.jl"
    for name in "${cases[@]}"; do
        "${j[@]}" test/ion_early.jl "$out/original" "$boundary" "$fresh/$name" "${name%-*}" 303 "${name#*-}"
    done
    zones=$(python3 -c 'print(",".join(map(str,range(1,101))))')
    for spec in scan:plain logged:0 tight:1e-7 budget:1e-6; do
        "${j[@]}" test/ion_exchange.jl "$out/original" "$boundary" "$3" "$fresh/${spec%:*}" \
            254,260,270,278,292 1 "$zones" "${spec#*:}"
    done
    diff -r "$out/trials" "$fresh"
fi
python3 -B test/check_ion_early.py "$out/original" "$boundary" "$out/trials" "$out/results" "${cases[@]}"
python3 -B test/check_ion_exchange.py "$out/original" "$out/trials" "$out/results/exchange"
python3 -B test/plot_ion_early.py "$out/results"
diff -r "$d/results" "$out/results"
