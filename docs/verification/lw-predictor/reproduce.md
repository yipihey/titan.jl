# Replay, verification and timing

All results here are numerical experiments branching from Run 66.
Each directory has its own coupled states and angular history. Keep
them separate from production restarts.

Use the verification checkout containing this file. The
[Run 66 setup](../z19-ion-secant/characteristics/coupled/restart/README.md#reproduce-the-solve)
gives the original inputs `Y`, `TABLES`, prefix digest file `pin`,
and schedule, with the pinned Julia 1.12.6 manifest. Select solver
checkouts `S` at `7dafa1ed` for independent verification and `LW`
at `436ed0f4` for the native predictor. Use Python 3.12 with assertions
enabled and HDF5 tools including h5dump and h5diff. Run from the
verification repository. Use a fresh OUT and a separate process per
integration. The host ran at most four of these one-thread cases
at once. The following commands run sequentially.

## Check the archived data

[The archive](replays.tar.xz) contains the warm, pulse and mixed
predictions and the ordinary mixed control, including the block,
shell, decision and sensitivity tables, complete stage and checkpoint
files, material and Newton logs and wall times. Its SHA-256 is
`1b3924f5b213cb0121728c73ec1cc84e57a182bc6113ff91fa2a4eaa6aa41c23`.
The original warm and pulse solutions are already in the verification
repository. The script checks the records, compares matched profiles,
replays angular histories and compares output tables. It also tests
that the ordinary verifier rejects a shortened prediction and that
the new verifier rejects altered energy, momentum and exposure data.

```bash
set -euo pipefail
export PYTHONPATH=test:scripts
export JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
r=docs/verification/z19-ion-secant/characteristics/coupled/restart
report=docs/verification/lw-predictor
inputs=("$TABLES" "$Y" "$pin" "$OUT/schedule.csv")
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S")
lj=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$LW")
a="$OUT/rechecked"
bash test/verify_lw_predictor.sh "$S" "$LW" "${inputs[@]}" "$a"
```

For the [exact reuse experiment](reuse.md), run these additional
checks on the [cached trajectory](cached.tar.xz) and the control
just unpacked. The comparator checks every stage dataset, decoded
material vector, angular history, prediction and joint solve. It
reconciles omitted calls with the observed work reduction.

```bash
tar -xJf "$report/cached.tar.xz" -C "$a"
"${lj[@]}" test/test_reuse_frozen_ir.jl
"${j[@]}" test/check_reuse_frozen_ir.jl "$a/control" "$a/cached"
python3 -B test/check_reuse_frozen_ir.py "$r/transition/mixed/lw-trial/leg" \
    "$a/control" "$a/cached" "$a/series" "$LW" "$a/reuse"
"${j[@]}" test/check_ir_mixed_history.jl "$r/through230" "$a/cached" 230 234 "$a/reuse/history.csv"
diff -r "$report/reuse" "$a/reuse"
```

## Recompute the trajectories

Use the same inputs and commands below. The predictor guard and
frozen transport reuse are separate experiments. The control has the
same native LW predictor and angular Jacobian as both trials. The
warm case uses the original streaming IR closure. The mixed cases
use the later scattering closure.

```bash
t="$OUT/new"
mkdir "$t"
guard=(-L scripts/lw_predictor_guard.jl)
mixed=(-L scripts/ir_mixed_lw.jl scripts/ir_mixed_trial.jl "${inputs[@]}" "$r/through230/checkpoint-230" 234)
"${lj[@]}" "${mixed[@]}" "$t/control"
"${lj[@]}" "${guard[@]}" "${mixed[@]}" "$t/mixed"
"${lj[@]}" "${guard[@]}" -L scripts/native_lw_window.jl scripts/cloud_lw_native.jl \
    "${inputs[@]}" "$r/through200" "$t/warm" 200 202
"${lj[@]}" "${guard[@]}" -L scripts/lw_pulse.jl scripts/cloud_lw_native.jl --parts=1 \
    "${inputs[@]}" "$r/through170" "$t/pulse" 171
"${lj[@]}" -L scripts/reuse_frozen_ir.jl "${mixed[@]}" "$t/cached"
python3 -B test/check_guarded_lw.py "$Y/config.toml" "$t/control" "$t/mixed" "$t/check-mixed" mixed "$a/series" "$LW"
python3 -B test/check_guarded_lw.py "$Y/config.toml" "$r/through210/native/trial" "$t/warm" "$t/check-warm" warm
python3 -B test/check_guarded_lw.py "$Y/config.toml" "$r/through210/pulse/full" "$t/pulse" "$t/check-pulse" pulse
for name in warm mixed pulse
do
    "${j[@]}" test/check_guarded_lw.jl "${inputs[@]}" "$LW" "$r" "$name" "$t/$name" "$t/$name-rays"
done
python3 -B test/check_reuse_frozen_ir.py "$r/transition/mixed/lw-trial/leg" \
    "$t/control" "$t/cached" "$a/series" "$LW" "$t/reuse"
"${j[@]}" test/check_reuse_frozen_ir.jl "$t/control" "$t/cached"
for name in mixed cached
do
    "${j[@]}" test/check_ir_mixed_history.jl "$r/through230" "$t/$name" 230 234 "$t/$name-history.csv"
done
```

The raw timestamps, HDF5 container digests, allocations and elapsed
times can vary between executions. Compare decoded states after
verifying each file against its own digest. Never compare physical
observables at different times by rounding away the low clock word.
