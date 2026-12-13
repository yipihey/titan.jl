# Full-step checks of the faster H₂ transfer

Use `45a5e124bacf8e2ffa02315abc37297af361860f` as the solver
project. The paired operator timings, array digests, tests and
arithmetic argument are in `docs/verification/h2/sweep/` of that
checkout. This replay checks how the change interacts with Newton
iterations, time integration, gas chemistry and adaptive retries.

Each experiment starts from its own original preceding checkpoint.
[Run 37](../core/grid/) used 8e853c3. [Run 34](../) used c1c4bec
and a different radial mesh. No interpolation or state correction
was applied. The diagnostic driver requires Julia equality of the
entire accepted state against the saved one, including controller and
populations. The linked independent checks also read the HDF5 arrays
and count changed entries by field and component.

| Run and step | T at centre (K) | Accepted duration (s) | Newton retries | Krylov iterations | Changed entries |
|---|---:|---:|---:|---:|---:|
| [37, 1](1/fields.csv) | 174.824 | 2000000 | 0 | 9 | 0 |
| [34, 242](242/fields.csv) | 1147.20 | 1.58571e10 | 0 | 343 | 0 |
| [34, 320](320/fields.csv) | 9955.39 | 0.00936188 | 1 | 221 | 0 |

Only step 242 uses the requested output cap. The [step 320
replay](320/substeps.csv) reproduced the original retry and the
[known energy mismatch](../stop/intervals.csv) of 6.61e32 erg.
Independent first-face momentum checks include the extrapolated
history, both stage residuals, changing dual mass and endpoint
forces from the saved profile. The original one-interval convection,
momentum and resolution records for steps 1 and 242 compare byte
for byte with the corresponding new records.

These are isolated steps on the original clock. Step one includes
compilation. The other timings come from one execution without a
paired control. Use the paired operator study for speed estimates.
End-to-end speed and a complete accelerated trajectory remain open.

## Reproduce

Use analysis revision a8852ea for the scripts. Set HERE to this
directory, OUT to a fresh directory, TABLES to the v1 data root,
SMOOTH and CONTROL to the original Runs 37 and 34, SOLVER to the
accelerated checkout with the same manifest. Run from the analysis
checkout with Julia 1.12.6, Python 3.11 or later and h5dump.

```sh
set -e
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_THREADS=1
shasum -a 256 -c "$HERE/driver.sha256"
mkdir "$OUT"
julia --compiled-modules=existing -O2 -t1 --startup-file=no --project="$SOLVER" -e '
include("scripts/refine_cloud_step.jl")
include("scripts/verified_cloud.jl")
tables = Experiment.H2Inputs.load(ARGS[1])
smooth,control,records,out = ARGS[2:5]
for (root,dir,k) in ((smooth,"core/grid/smooth",1),(control,"history",242),(control,"history",320))
    manifest = joinpath(records,dir,"prefix.sha256")
    verify_cloud_inputs(root,manifest,k-1,k)
    refine_cloud_step(tables,root,joinpath(out,string(k)),k,[1];convection=true,target_step=k==242)
    verify_cloud_inputs(root,manifest,k-1,k)
end' "$TABLES" "$SMOOTH" "$CONTROL" "$HERE/.." "$OUT"
for k in 1 242 320; do
    run="$CONTROL"
    if [ "$k" = 1 ]; then run="$SMOOTH"; fi
    python3 -B test/check_cloud_momentum.py --intervals "$run" "$OUT/$k" > "$OUT/$k/intervals.csv"
    python3 -B scripts/compare_cloud_states.py "$run/ck/ck_$(printf '%09d' "$k").h5" \
        "$OUT/$k/bins-1.h5" > "$OUT/$k/fields.csv"
    for f in convection momentum resolution intervals fields; do
        cmp "$OUT/$k/$f.csv" "$HERE/$k/$f.csv"
    done
done
```
