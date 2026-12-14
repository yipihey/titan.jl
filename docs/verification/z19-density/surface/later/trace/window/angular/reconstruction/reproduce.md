# Reproduce the infrared history experiments

Use the verification checkout for the scripts and the unmodified
solver project at `900a318fd088f438446b75e24b9234201407e903` as
SOLVER. Use Julia 1.12.6 and the matching Run 57 manifest, the
registered v1 tables in TABLES and the original Run 57 directory as
RUN. OUT must be a new path. These procedures read checkpoints and
write CSV files only. The script that compares the coupled solutions
installs a method within its own Julia process. It must run separately
from a managed calculation.

```bash
set -eu
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
j=(julia --compiled-modules=existing -O2 -t1 --startup-file=no --project="$SOLVER")
d=docs/verification/z19-density
win="$d/surface/later/trace/window"
r="$win/angular/reconstruction"
mkdir "$OUT"
cat "$d/startup/prefix.sha256" "$d/surface/later/prefix.sha256" > "$OUT/prefix.sha256"

"${j[@]}" test/check_ir_history_shape.jl "$OUT/sphere.csv"
"${j[@]}" test/check_ir_shape_derivative.jl
"${j[@]}" test/check_ir_shape_retries.jl "$OUT/retry.csv"
"${j[@]}" test/check_ir_shape_transient.jl "$OUT/transient.csv"
python3 -B test/check_ir_variation.py "$OUT/transient.csv" > "$OUT/joint.csv"
"${j[@]}" test/check_ir_shape_frozen.jl "$TABLES" "$RUN" \
  "$OUT/prefix.sha256" "$win" "$OUT/frozen"
for f in sphere retry transient joint
do
  cmp "$r/$f.csv" "$OUT/$f.csv"
done
for f in shape fit
do
  cmp "$r/$f.csv" "$OUT/frozen/$f.csv"
done

for trial in shape-run fit-run
do
  methods=(fit)
  if [[ "$trial" == shape-run ]]; then methods=(constant shape); fi
  "${j[@]}" scripts/ir_shape_replay.jl "$TABLES" "$RUN" \
    "$OUT/prefix.sha256" "$OUT/$trial" 260 "${methods[@]}"
  for f in intervals fields
  do
    cmp "$r/$trial/$f.csv" "$OUT/$trial/$f.csv"
  done
done
python3 -B test/check_ir_shape_replay.py "$OUT/shape-run" "$OUT/fit-run" > "$OUT/summary.csv"
cmp "$r/summary.csv" "$OUT/summary.csv"
```

The solver comparison checks the source hashes of the angular sweep
and residual assembly before installing the method. The one-step
control requires exact equality to the saved endpoint. All accepted
states must be on the requested clocks with no retries. The reducer
checks the central gas, H₂ escape, energy balance and both radiation
residual sums against previously recorded controls on the same
clocks. Use the [continuous window](../../README.md) for those clocks.
An earlier replay based on a single multiplication by three quarters
rounded the last two durations differently by one binary64 spacing.
It remains a separate experiment.

The cost files record solver call time, compilation, cumulative
allocation for that call and process peak resident bytes. The first
call in each process includes most compilation. Timings and memory
measurements vary with the host.

The two reductions also run on the saved tables alone with Python 3.12.

```sh
r=docs/verification/z19-density/surface/later/trace/window/angular/reconstruction
python3 -B test/check_ir_variation.py "$r/transient.csv" | cmp - "$r/joint.csv"
python3 -B test/check_ir_shape_replay.py "$r/shape-run" "$r/fit-run" | cmp - "$r/summary.csv"
```
