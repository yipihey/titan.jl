# Time resolution near the IR flux peak

[Profiles at shared times](finer/profiles.csv) · [Face histories](finer/faces.csv) ·
[Work and energy](finer/work.csv) · [Radiation residuals](finer/radiation.csv) ·
[LW sensitivity](finer/exposure.csv) · [Additional checkpoints](finer.tar.xz)

Start at the same compensated Run 98 state at step 706 as the
[matched controls](matched.md). The four schedules advance
368.59643787184564 s using one, two, four or eight steps. Each accepted
step lands on the requested clock without a rejection. Pair each
coarse endpoint with its exact counterpart in the finer trajectory.

| Steps | Final ΔT (K) | Final absolute ΔH₂ fraction | Final IR flux gap | Largest IR flux gap over common clocks | Final IR angular gap |
|---|---:|---:|---:|---:|---:|
| 1 to 2 | 1.967e-3 | 8.042e-8 | 1.488e-4 | 1.488e-4 | 4.523e-6 |
| 2 to 4 | 4.897e-4 | 3.245e-8 | 1.404e-4 | 1.404e-4 | 4.534e-6 |
| 4 to 8 | 1.221e-4 | 1.428e-8 | 9.517e-5 | 1.419e-4 | 2.935e-6 |

Each gap is a maximum absolute difference divided by that field's
peak magnitude on the coarser grid at the same time. The angle
comparison uses the two stored directions and their low words. These
are differences between discretizations. None supplies a known exact
solution.

At face 32, r = 3.747e12 cm, the flux changes over the full interval
by +27,595 erg cm⁻² s⁻¹ for one step and −203,853 for eight. Its initial
value is 4.920e8. A small peak-normalized error can still change the
sign of the inferred time derivative. The largest difference between
four and eight steps occurs at this face halfway through the replay.
The two outer-adjacent shells at faces 32 and 33 have radial light
crossing times of 36.85 and 47.71 s, comparable to the new 46.07 s
step. These are geometric scales. A transport timescale also depends
on opacity and angle. The comparison alone cannot isolate a cause.

The eight steps took 193 GMRES iterations and 41 full H₂ transfers.
The absolute energy imbalance divided by gross H₂ escape rose to
2.638e-4, and the sum of integrated absolute continuum residuals rose
to 1.789e38 erg. The [separate radiation checks](corrections.md)
investigate this behavior. The interpolated direct LW exposure
estimate on this grid is 2.897e-7 with hot shells included and
2.536e-14 in the shielding fit range. The [limitations](matched.md#lymanwerner-sensitivity)
of that estimate still apply.

## Reproduction

Use verification checkout `3d59f185` with the [matched environment](matched.md).

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/infrared-recovery/cloud/transfer/precision
w=$(mktemp -d)
(cd "$p" && shasum -a 256 -c inputs.sha256)
tar -xJf "$p/controls.tar.xz" -C "$w" cloud
tar -xJf "$p/replays.tar.xz" -C "$w" late
tar -xJf "$p/finer.tar.xz" -C "$w"
python3 -B test/check_hot_exchange_grid.py "$w" "$w/finer"
for name in work profiles radiation exposure faces; do
    cmp "$p/finer/$name.csv" "$w/finer/$name.csv"
done
```

Recompute the eight steps by substituting this for the finer archive
extraction in a fresh directory. H is solver `1796675b` with its package
image built. LIT contains the original transfer tables.

```bash
julia --project="$H" --startup-file=no --compiled-modules=existing -t1 \
    test/refine_exchange.jl "$LIT" "$w/cloud" "$w/late" "$w/late/8" 8
```
