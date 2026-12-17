# Testing a radiation correction when gas closure fails

The [integrated solver](integrated/README.md) reproduces the matched
trajectories and restarts. The [original control](control/README.md)
continued independently through step 395.

[Matched states and work](comparison.csv) · [Correction decisions](proposals.csv) · [Checkpoints and stage logs](closure.tar.xz)

This experiment starts each trajectory at Run 92 step 201 and
advances the same 7,645.16 s. It follows the [retry trace](../retries/README.md).
The original evolution took 529 GMRES iterations. Replaying with
caps at the three known acceptance times saves the 257 iterations
on discarded attempts. All physical checkpoint fields on the
capped control match the originals exactly. The controller records
different rejection counts and proposals. The correct baseline
for the correction is therefore **272** iterations.

| Schedule | Gas solves | Newton iterations | GMRES | H₂ transfers | Sum of absolute energy imbalances (erg) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Capped | 43 | 63 | 272 | 16 | 8.49e34 |
| Corrected at same times | 12 | 32 | 133 | 16 | 8.20e34 |
| Corrected at half steps | 24 | 56 | 236 | 31 | 1.73e35 |

The two warm full steps (203 and 204) together took 49.99 s
and 35.84 s, respectively, for the first two schedules. Julia
allocations fell from 1.42 GB to 0.63 GB over those steps. These
are cumulative allocations. Peak resident memory for the shared
process was 6.46 GB. The first control step includes compilation.
This small sample cannot establish a sustained wall time improvement.

## What changed

The [driver](../../../../../../../test/trial_hot_closure.jl) installs
a process-local hook before the ordinary Newton step convergence
return. It reuses the [diagonal radiation proposal](../../../../../../../scripts/cloud_group_trial.jl)
only if the gas check with the current H₂ field fails. It estimates
the energy change as −R / (V/h + θ Δm c κ) for each eligible group
in thermalized shells, retaining the current opacity and transport
for this estimate. It skips the angular IR group, masked entries,
nonphysical estimates and changes outside the remaining Newton
step budget.

A fresh full residual evaluation must pass the original norm cap,
gas check and convection test. The combined thermal selection must
stay fixed and the sum of absolute radiation energy residuals must
decrease. Stage acceptance still requires the ordinary gas check,
transfer and coupling tests. The corrected TR state enters the
BDF history. This is an internal numerical iteration. The live
solver, physical sources, tolerances and saved inputs are unchanged.

All 16 proposed batches across the two corrected schedules passed.
The largest fractional energy adjustment was 5.40e-8 and the largest
recomputed weighted residual was 3.67e-9. The H₂ coupling defect
stayed below 2.57e-9 on all schedules. Each schedule gave 1.44974e40
erg of integrated H₂ escape.

## Accuracy over all three output times

| Maximum difference | Correction at matched times | Halving corrected steps |
| --- | ---: | ---: |
| Temperature (K) | 1.27e-10 | 0.153 |
| Density, relative per shell | 2.67e-15 | 5.09e-6 |
| xH₂, absolute | 1.17e-14 | 3.73e-6 |
| Velocity (cm s⁻¹) | 1.82e-9 | 16.6 |
| LW energy / profile peak | 5.05e-14 | 8.14e-5 |
| LW flux / profile peak | 2.67e-13 | 1.22e-5 |

For a given time the last two rows divide the maximum absolute
difference by the peak absolute reference value of that field.
The half steps change the final central temperature by 0.143 K.
The comparison tests one short discretized trajectory. Controller
response, local chemistry accuracy, the shielding extrapolation
and spatial convergence remain separate questions.
The [second adaptive interval](later/README.md) tests hotter gas
and records two retries in 14 trial steps.

## Reproduce

Restore the [hot snapshots](../README.md) and environment. Use a
fresh output directory for the experimental run.

```bash
t=docs/verification/pressure-precision/exchange/surface/heat/closure
(cd "$t" && shasum -a 256 -c archive.sha256)
tar -xf "$t/closure.tar.xz" -C "$work"
python3 -B -m unittest test_hot_closure test_native_surface_window
julia --startup-file=no -t1 --compiled-modules=existing --project="$C" \
    test/trial_hot_closure.jl "$LIT" "$work/late" "$work/repeat" 201 204
for dir in closure repeat; do
    python3 -B test/check_hot_closure.py "$work/late" "$work/$dir" 201 204 | cmp - "$t/comparison.csv"
    python3 -B test/check_hot_closure.py "$work/late" "$work/$dir" 201 204 --proposals | cmp - "$t/proposals.csv"
done
```

For the [adaptive comparison](adaptive/README.md), restore [the longer interval](../work/README.md).
Use only its final time as a target. No earlier output time constrains
the controller.

```bash
julia --startup-file=no -t1 --compiled-modules=existing --project="$C" \
    test/trial_hot_closure.jl --adaptive "$LIT" "$work/hotter" "$work/adaptive" 204 245
python3 -B test/check_hot_closure.py "$work/hotter" "$work/adaptive" 204 245 --adaptive
```
