# Run 100 across the first planned restart

[Step budgets](work.csv) · [Radiation stages](stages.csv) · [Peak response](local.csv) ·
[Remainder trials](trials.csv) · [Endpoint differences](profiles.csv) ·
[IR flux](peak.csv) · [Archive](replay.tar.xz) · [Checksums](inputs.sha256)

## Which integration continued?

Run 100 reached its eight-hour integration limit at step 1181.
The supervisor and Julia worker exited before resume. The checkpoint
hash agreed with the final pointer, and solver, stage, radiation,
conservation and profile records reached the same step. The gas
at the origin had a temperature of 72,950 K. The detected surface
enclosed 0.01138 M☉. The run continued at the identical clock with
the same code, table manifests, thread count and configuration.

The live explorer supplied 1,185 frames (63,672,420 profile bytes)
when checked just after step 1184. The verifier checked the index,
history and profile bytes against the local run and reconstructed
central quantities, outer radii and masses, temperatures, densities
and six species in steps 1180–1182 from HDF5. A later live check with 1,191
frames and the archived test both extend the comparison through 1184. This checks continuity
of the data and the published fields. Exact equality to an uninterrupted
integration across this particular restart remains untested.

## A second difficult interval

Start the [two experimental solvers](../README.md) at step 1180.
Let each choose its own adaptive times up to the managed clock of
step 1184, including the low word. The selected interval contains
10,214.01 s and was chosen for two solver retries after the earlier
study. Step 1181 used 399 GMRES iterations, of which only 28 and 21
were spent on the accepted stages. The managed run advanced 2,042.80 s
on that step. The solver with a second diagonal correction accepted
the original 8,171.21 s proposal in 75 GMRES iterations. Its local
radiation ratio reached 1.081 in group 2 of shell 17.

The experimental paths never supply a checkpoint to the managed run.
Their local step numbers refer to different physical times. Compare
only at the shared starting and ending clocks. Timing includes
compilation at the managed restart and in each independent replay.

| Quantity | Managed | Second correction | With remainder adjustment |
|---|---:|---:|---:|
| Accepted steps | 4 | 2 | 2 |
| Rejections | 2 | 0 | 0 |
| GMRES | 527 | 115 | 115 |
| H₂ transfers | 27 | 11 | 11 |
| Maximum time error estimate | 0.0784 | 0.3656 | 0.3656 |
| Peak local radiation ratio | 0.479 | 1.081 | 0.500 |
| Gross radiation residual (10³⁷ erg) | 11.96 | 10.09 | 4.45 |
| Signed radiation residual (10³⁷ erg) | −0.326 | −1.380 | −1.534 |
| Signed total energy imbalance (10³⁴ erg) | +10.92 | −0.557 | −0.557 |
| Integrated escaping H₂ (10⁴⁰ erg) | 2.01587 | 2.01587 | 2.01587 |

Both experimental paths used 78% fewer linear iterations. The second
correction produced the saving. The additional remainder adjustment
reduced gross radiation residuals by 56% on this schedule, though
the absolute signed radiation residual rose by 11%. All four remainder
trials passed. The largest endpoint temperature change between the
two variants was 4.37 × 10⁻¹¹ K and the largest H₂ fraction change
was 2.11 × 10⁻¹⁵.

Compared to the original managed state, both experiments differ by
up to 0.00939 K and 1.14 × 10⁻⁶ in H₂ fraction. The peak absolute
difference in final comoving IR flux is 4.28 × 10⁻⁵ of the original
profile maximum. Differences from the managed calculation include the
change in timestep sequence. The effect of the remainder adjustment
is small compared with those differences. Neither the solver work nor
these error measures establish spatial convergence or typical speed
through the rest of accretion.

## Reproduction

Use Bash, Python 3.12 with assertions enabled and the HDF5 tools.
The archive contains five original checkpoints, their frame and
ledger interval, both offline paths, the first two supervisor events
and the wall-limit status and latest pointer saved before resume.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/accretion-cost/ionization/retry/exchange/restart
(cd "$d" && shasum -a 256 -c inputs.sha256)
w=$(mktemp -d)
tar -xJf "$d/replay.tar.xz" -C "$w"
python3 -B test/check_exchange_handoff.py "$w" "$w/results"
for f in "$w/results/"*.csv;do cmp "$f" "$d/${f##*/}";done
```

For a fresh numerical replay, use the same
[verification environment](../README.md#reproduction), Julia 1.12.6
and the solver H and v1 data LIT used there.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1
git show 1be8caa9a34a11dd44d23fdb15086545999ac99d:src/solver/ThermalClosure.jl >"$w/ThermalClosure.jl"
for mode in probe low;do
    case "$mode" in
        probe) opt=--exchange ;;
        low) opt=--remainders ;;
    esac
    julia --project="$H" --startup-file=no --compiled-modules=existing -t1 \
        test/precision_defect.jl "$opt" --closure "$w/ThermalClosure.jl" \
        --adaptive "$LIT" "$w/later" "$w/new-$mode" 1180 1184
    for f in "$w/later-$mode/"*;do
        new="$w/new-$mode/${f##*/}"
        case "$f" in
            *.h5) h5diff -q "$f" "$new" ;;
            */cost.csv) ;;
            *) cmp "$f" "$new" ;;
        esac
    done
done
```

To check a live explorer with access to the original Run 100 directory
and the private local viewer URL, use the URL for the viewer root.

```bash
python3 -B scripts/explorer/verify.py "$URL" run100 "$RUN" --checkpoints 1180 1184
```
