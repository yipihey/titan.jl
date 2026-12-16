#!/usr/bin/env bash
# Run from the repository root with the pinned Julia command as trailing args.
set -euo pipefail
report=false
if [[ ${1:-} == --lw ]]; then
    shift
    report=true
fi
if (( $# < 5 )); then
    echo 'Expected CASE PARENT ROOT NEW_CHECK_DIR JULIA_COMMAND...' >&2
    exit 2
fi
name=$1
parent=$2
root=$3
out=$4
shift 4
export PYTHONPATH=test:scripts
leg="$root/$name"
case "$name" in
    original)
        start=291
        stop=303
        options=(--continuation 200) ;;
    x1)
        start=274
        stop=280
        options=(--continuation 200)
        cmp "$leg/steps.csv" "$root/ref/steps.csv" ;;
    x2|x4|x8|x16|x32)
        parts=${name#x}
        # Reference windows may start at different checkpoints.
        read -r start count < <(awk -F, '
            NR==2 { first=$1 }
            NR>1 && $1!=first+NR-2 { bad=1 }
            END { if (!bad && NR>1) print first-1,NR-1 }
        ' "$root/ref/steps.csv")
        stop=$((start+count*parts))
        options=("$root/ref" "$parts" 200) ;;
    thermal)
        start=279
        stop=280
        options=(--thermal 200) ;;
    matched4|matched8)
        start=279
        parts=${name#matched}
        stop=$((start+parts))
        options=("$root/thermal" "$parts" 200) ;;
    *) echo "Unknown experiment $name" >&2; exit 2 ;;
esac
python3 -B test/check_ir_mixed_trial.py "$parent" "$leg" "$start" "$stop" "$out" "${options[@]}"
python3 -B test/check_ir_restart.py --errors "$leg" "$stop" "$out/errors.csv"
python3 -B test/check_stream_closure.py --mixed "$leg" "$leg" "$out/closure.csv" --shells "$out/shells.csv"
python3 -B test/check_ir_stiff_exchange.py "$leg" "$out" "$out/stiff.csv"
python3 -B test/check_ir_integrated.py "$leg" "$out" "$parent" "$out/integral.csv"
if [[ "$name" == x1 ]]; then
    for n in {275..280}; do
        python3 -B test/check_ir_restart.py "$parent" "$leg" "$n" "$out/restart-$n.csv"
    done
fi
"$@" test/check_ir_mixed_history.jl "$parent" "$leg" "$start" "$stop" "$out/history.csv"
set -- "$parent" "$leg" "$out"
if [[ "$report" == true ]]; then
    set -- "$@" "$out/lw-midpoints.csv"
fi
python3 -B test/check_hot_stages.py "$@"
