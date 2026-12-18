# Continuous solver comparison between steps 1240 and 1260

[Work](work.csv) · [Timing](timing.csv) · [Output clocks](clocks.csv) ·
[Endpoint differences](profiles.csv) · [Comoving flux](flux.csv) ·
[Peak differences](peak.csv) · [Trial states](trials.tar.xz)

Both experiments start from the same [Run 99](../../through1308/README.md)
checkpoint at step 1240. They run continuously for 115852.797018 s with
the [second correction](../README.md) enabled, keeping the original
physics, mesh and tolerances. No subsequent managed state enters either
solve. The matched case targets each of the next 20 managed times. The
free case targets only the last time. Both endpoint clock components
agree in all three trajectories.

| Quantity | Managed | Matched | Free |
|---|---:|---:|---:|
| Accepted steps | 20 | 22 | 12 |
| Newton or coupling retries | 5 | 0 | 0 |
| Time error retries | 0 | 0 | 1 |
| GMRES iterations | 2195 | 1252 | 1024 |
| H₂ transfers | 106 | 111 | 67 |
| Solver wall time (s) | 1030.93 | 718.43 | 538.96 |
| Absolute step energy imbalances (erg) | 6.64 × 10³⁵ | 5.40 × 10³⁵ | 4.18 × 10³⁵ |
| Absolute continuum residual sum (erg) | 3.86 × 10³⁸ | 2.75 × 10³⁸ | 1.43 × 10³⁸ |

Each trial ran with one Julia thread, in separate processes alongside
the two live calculations. Each trial includes about 82 s of compilation.
The managed solver was already warm. Step timers exclude writing the
diagnostics. Trial peak process RSS was 3.31 GB and 3.17 GB respectively.
The free replay advanced 215 seconds of physical time per second of
recorded solver time, a factor of 1.91 over this particular segment.
These rates make long stellar evolution impractical if they persist.

## Why the matched replay diverges

Through step 1250 the maximum temperature difference anywhere at
any output is 2.64 × 10⁻¹⁰ K. The maximum H₂ fraction difference is
1.47 × 10⁻¹⁴. The next trial proposal is 11453.155497181995 s.
Reaching the next output requires 11453.155497212634 s. The difference
is 30.64 ns, smaller than the 0.0001 s minimum timestep.

The offline replay helper `refinement_cap` divides the interval in
half to hit the requested time exactly without exceeding the proposal.
The next output also requires two steps. At 1252 the maximum temperature
difference is 0.147 K. This sensitivity is specific to forcing exact
comparison clocks. Saving every accepted step in a managed calculation
does not impose these targets.

## Endpoint sensitivity

| Largest absolute difference from managed | Matched | Free |
|---|---:|---:|
| Temperature (K) | 0.0498 | 0.0983 |
| Density (g cm⁻³) | 1.75 × 10⁻⁷ | 3.64 × 10⁻⁷ |
| Velocity (cm s⁻¹) | 9.23 | 67.83 |
| H₂ fraction | 7.54 × 10⁻⁶ | 1.27 × 10⁻⁵ |
| IR flux (erg cm⁻² s⁻¹) | 35.1 | 17637 |

Between the two trials the largest difference in the time-averaged
comoving IR flux lies just outside shell 32 and amounts to 2.74 × 10⁻⁵
of the free profile peak. The largest endpoint difference is one
face farther out. Both runs escaped 2.28605 × 10⁴¹ erg in H₂ lines.
This is a sensitivity check, not convergence under uniform timestep
refinement. The managed calculation still uses its original solver.

## Reproduction

Use the first Bash block of the [step 1308 report](../../through1308/README.md#reproduction)
to reconstruct `$w/live`. Continue in that shell.

```bash
set -eo pipefail
g=docs/verification/infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/correction/interval
(cd "$g" && shasum -a 256 -c inputs.sha256)
tar -xJf "$g/trials.tar.xz" -C "$w"
python3 -B test/check_precision_window.py "$w/live" "$w" "$w/window" 1240 1260
for f in "$w/window/"*.csv; do cmp "$f" "$g/${f##*/}"; done
```

To regenerate both solves use N and LIT from the
[isolated correction tests](../README.md#reproduction).
Files named `tr-only-*` are intermediate states for quadrature only.
Restart exclusively from accepted endpoints.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 OMP_NUM_THREADS=1
mkdir "$w/fresh"
for mode in free matched; do
    julia --project="$N" --startup-file=no --compiled-modules=existing -t1 \
      test/precision_window.jl "$LIT" "$w/live" "$w/fresh/$mode" "$mode" 1240 1260
    cmp "$w/$mode/sequence.csv" "$w/fresh/$mode/sequence.csv"
    for f in "$w/$mode/"*.h5; do h5diff -q "$f" "$w/fresh/$mode/${f##*/}"; done
done
```
