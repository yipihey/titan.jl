#!/bin/bash
# Reconstruct both histories and the numerical experiments from pinned data.
set -euo pipefail
[[ $# == 1 || $# == 3 ]] || { echo 'Expected NEW_OUT [SOLVER_REPO TABLES]' >&2; exit 2; }
export PYTHONPATH=test:scripts OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_CPU_THREADS=1
out=$1
d=docs/verification/lw-predictor/origin/chemistry/span
mkdir "$out"
python3 -B test/test_ion_cloud_span.py
bash test/verify_ion_chemical_clock.sh "$out/parent"
(cd "$d" && shasum -a 256 -c archive.sha256)
for file in center long fine pairs window adaptive; do
    xz -T1 -dc "$d/$file.tar.xz" | tar -xkf - -C "$out"
done
runs=$out/long-analysis
base=$out/parent/parent/base
python3 -B - "$out" <<'PY'
from check_ion_cloud_span import Path,stage,sys
root=Path(sys.argv[1])
for name,suffix in (("c10","to100k"),("c5","tight100k")):
    before,after=root/"parent",root/"long-analysis"
    stage(before/name,root/suffix,after/name)
    src=name+"-src/electron.csv"
    assert (after/src).read_bytes().startswith((before/src).read_bytes())
PY
python3 -B test/check_ion_cloud_span.py "$out/parent" "$runs" "$out/results"
diff -r "$d/results" "$out/results"
python3 -B test/check_ion_cloud_center.py "$out/parent" "$out/center" "$out/center-results" 30 40
diff -r "$d/center" "$out/center-results"
for test in paired window; do
    python3 -B test/check_ion_lw_sweep.py "$base" "$runs/c10" "$runs/$test" "$out/$test.csv"
    cmp "$d/$test.csv" "$out/$test.csv"
done
python3 -B test/check_ion_lw_adaptive.py "$base" "$runs/c10" "$runs/adaptive" "$out/adaptive-results"
diff -r "$d/adaptive" "$out/adaptive-results"
python3 -B - "$d" "$out" <<'PY'
from pathlib import Path
import hashlib,runpy,sys
src,dst=map(Path,sys.argv[1:])
page=runpy.run_path("scripts/explorer/serve.py")["chemistry_page"](dst.resolve(),extended=True)
if hashlib.sha256(page).hexdigest()!=(src/"replay.sha256").read_text().strip():
    raise ValueError("Changed chemistry extension")
(dst/"cloud-100k.html").write_bytes(page)
(dst/"chemistry.html").write_bytes((dst/"parent/chemistry.html").read_bytes())
PY
if [[ $# == 3 ]]; then
    project="$out/solver"
    mkdir "$project"
    git -C "$2" archive 120003318eaebd428f903c4f692fac9b82441a35 -- src scripts test Project.toml data configs | tar -xf - -C "$project"
    cp docs/verification/abn02-manifest.toml "$project/Manifest.toml"
    j=(julia --startup-file=no --compiled-modules=existing -O1 -t1 --project="$project")
    args=("$base/initial" "$3")
    for name in c10 c5; do
        limit=0.01
        if [[ $name == c5 ]]; then limit=0.005; fi
        n=$(find "$runs/$name" -maxdepth 1 -name 'step-*' | wc -l | xargs)
        "${j[@]}" test/ion_chemical_clock.jl "${args[@]}" "$out/$name-cold" "$limit" 3.15576e12 "$runs/$name/step-$((n-1))/checkpoint"
        diff -r "$runs/$name/step-$n" "$out/$name-cold/step-$n"
        "${j[@]}" test/ion_electron_sources.jl "${args[@]}" "$runs/$name" "$out/rebuilt-$name" "$limit"
        diff -r "$runs/$name-src" "$out/rebuilt-$name"
    done
    "${j[@]}" test/ion_lw_adaptive.jl "${args[@]}" "$runs/c10/step-147/checkpoint" "$out/branch-cold" 148 3.15576e12 "$runs/adaptive/step-174/checkpoint"
    diff -r "$runs/adaptive/step-175" "$out/branch-cold/step-175"
fi
