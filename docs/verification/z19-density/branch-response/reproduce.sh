#!/usr/bin/env bash
# Run from the verification repository root. All data inputs are read-only.
set -euo pipefail
: "${OUT:?New output directory}" "${TABLES:?Table directory}" "${FIX:?2ac3f0ee project}"
: "${RED_SOLVER:?0757d84e project}" "${RED:?Run 55}" "${RUN:?Run 57}" "${FINE:?Run 58}" "${TRIAL:?Matched trial directory}"
check_project() {
  [[ $(git -C "$1" rev-parse HEAD) == "$2" ]] && git -C "$1" diff --quiet HEAD -- src Project.toml || {
    echo "Different solver in $1" >&2
    exit 1
  }
}
check_project "$FIX" 2ac3f0ee657227d3ec0dd5ed79012cb0ff04bd5f
check_project "$RED_SOLVER" 0757d84eff4e53f2986aaeebe3f0e2b902129bc6
git cat-file -e 54c5d2dade4db21df02f5634d135235cf67123a9^{commit}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1)
d=docs/verification/z19-density
ref="$d/branch-response"
f="$d/nested199/pulse"
cold="$f/matched/longer/cold"
redpin=docs/verification/continuum/angular/continued/prefix.sha256
finepin="$d/ir-response/fine/prefix.sha256"
mkdir "$OUT"
cat "$d"/{startup,continuation,crossing,origin,fallback,thermo,molecular,iteration,opaque,sequence,destruction,hd-cycle,pool,surface,surface/later}/prefix.sha256 > "$OUT/57.sha256"
cat "$redpin" "${redpin%/*}"/{late,resumed,formation,cost,stop112}/prefix.sha256 > "$OUT/55.sha256"
for test in cloud_finite branch_capacity
do
  "${j[@]}" --project="$FIX" "test/test_$test.jl"
done

for case_name in red z19
do
  solver=$FIX
  if [[ $case_name == red ]]; then solver=$RED_SOLVER; fi
  "${j[@]}" --project="$solver" "$ref/collect.jl" "$case_name"
done
check_study() {
  local label=$1 root=$2 pin=$3 faces=$4
  shift 4
  local output="$OUT/$label"
  python3 -B test/check_branch_faces.py "$root" "$pin" "$output/raw" "$output/checked" "$faces" "$@"
  python3 -B test/check_branch_capacity.py "$output/capacity" "$output/checked" "$output/result"
  for file in checked/{summary,selected,shells} capacity/periodic result/{accuracy,comparison,fluxes}
  do
    cmp "$output/$file.csv" "$ref/$label/${file##*/}.csv"
  done
}
check_study red "$RED" "$redpin" 117,119
check_study fine "$FINE" "$finepin" 137,138,139
check_study short "$TRIAL" "$cold/replay.sha256" 113,114 --trial "$cold/faces.csv" --parent "$FINE"
check_study dense "$RUN" "$OUT/57.sha256" 1,8,16,32
python3 -B test/check_parcel_travel.py "$RED" "$OUT/55.sha256" 27 112 119 > "$OUT/red/travel.csv"
python3 -B test/check_parcel_travel.py "$FINE" "$finepin" 0 106 138 > "$OUT/fine/travel.csv"
for label in red fine
do
  cmp "$OUT/$label/travel.csv" "$ref/$label/travel.csv"
done
