#!/usr/bin/env bash
# Arguments are absolute paths to solver, H2 inputs and a new output directory.
set -eu
qt=$1
LIT=$2
g=$3
mkdir "$g"
cd "$qt"
test "$(git rev-parse HEAD)" = f441d875c83bb8623efc64991b166d2cfa9cf7f8
test -z "$(git status --porcelain)"
export JULIA_NUM_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 OPENBLAS_NUM_THREADS=1
for n in 60 209 100;do
opts=()
if test "$n" = 209;then opts=(--refine-log 35 4);fi
out="$g/cloud$n"
nice -n 10 bin/titan run z19 --cloud-msun 20000 --nz "$n" --core-cells 4 "${opts[@]}" --inner-rsun 0.02316917068133499 --rtol 0.0003125 --compatible-gravity-work --cia --matched-ir --support-msun 72.48364088190752 --h2-iteration midpoint_secant --h2-local-start --precond-lw --correct-thermal-groups --h2-tables "$LIT" --out "$out" --every 1 --snap 1 --steps 10 --wall 1800 --until 3.15576e14 --h2-spectrum racppk --reconstruct-ir --compensated-density --compensated-exchange --compensated-atomic-lines > "$g/$n.log" 2>&1 || { tail -12 "$g/$n.log";exit 1; }
tail -1 "$out/solver.csv"
done
