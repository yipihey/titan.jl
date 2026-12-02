#!/bin/bash
# usage: launch_production.sh <outdir> [max_steps] [wall_limit_h]   (run under setsid nohup)
# Picks the next free run_NNN.log (never overwrites), runs on NUMA node 11, appends EXIT sentinel.
out=$1; shift
mkdir -p "$out"
n=1; while [ -e "$(printf '%s/run_%03d.log' "$out" $n)" ]; do n=$((n+1)); done
log=$(printf '%s/run_%03d.log' "$out" $n)
cd "$(dirname "$0")/.." || exit 1
numactl --cpunodebind=11 --preferred=11 julia -t 4 --project=. scripts/run_production.jl "$out" "$@" > "$log" 2>&1
echo "===== EXIT $? =====" >> "$log"
