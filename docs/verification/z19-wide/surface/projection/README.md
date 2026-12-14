# Replaying collapse with a shared infrared energy flux

Use solver `93f80588` on `science-ir-projection` with the same inputs
and exact two-part endpoints as the [momentum comparison](../momentum/README.md).
These are four separate replays, each beginning one accepted step before
the named Run 56 output. None provides initial data for another. Keep
the solver experimental. Its compact source benchmark has negative
intensities for some prescribed media.

## Results

The [stored fields](storage.csv) separate the initial, original and
trial states. With the shared streaming term the peak relative energy
discrepancy across all four endpoints is 2.395e−7, always in shell 59.
It was 0.00435 to 0.00493 in shell 30 with the momentum change alone.
At 240 the largest remaining difference is inherited from the input
history. The [face data](faces.csv) at the BDF stage give

| Shell | Moment energy | Raw ray mean | Shared mean | Inherited contribution |
|---:|---:|---:|---:|---:|
| 30 | 0.11789320647 | 0.11840113973 | 0.11789320647 | +1.28e−18 |
| 59 | 1.21191893348e−7 | 1.21191922364e−7 | 1.21191922364e−7 | −2.90e−14 |

These are energy densities in erg/cm³. The raw ray mean is `angular`.
The signed change `shift` follows from the difference in face powers.
The [audit](../../../../../scripts/cloud_ir_stages.jl) obtains `stored`
and `f_history` by integrating the new half-chord means, after checking
that stage extrapolation reproduces the saved angular history.
The [independent checks](../../../../../test/check_ir_trial.py) compare
the shift with the luminosity divergence, the remaining difference
with history and the energy residual, and the anisotropic part of
the pressure from both representations. After subtracting the inherited
term, the largest absolute discrepancy divided by local moment energy
is 1.41e−14 across 594 samples. Face data cover the 99
interior faces at both stages of the three single-step intervals.
The [substeps](substeps.csv) at 244 include one error-test rejection
and two accepted steps. Only the endpoint was checked there.

At 240, the [face 13 velocity](momentum.csv) ends at −638.28 m/s,
consistent with the momentum trial. At 244 face 1 ends at −0.598 m/s.
The [integrated energy imbalance](resolution.csv) at 240 remains
−1.301e38 erg, or −1.26% of the outward boundary term. Agreement
between representations of the IR energy does not resolve this error.

## Regression checks

Smoke (320), workflow (61), solver (12,316) and the two-step CLI
run passed. Production passed 396 of 399 checks. The same three
derivative tests failed as on the parent and Run 56. The normalized
[D1 diagnostics](../momentum/d1.txt) matched byte for byte. The
focused radiation tests include analytic references, coupled
continuation, boundary pressure, angular history, diffusion and
the streaming split. No acceptance thresholds were relaxed.

## Repeat

Follow the [momentum trial instructions](../momentum/README.md#reproduce)
with TRIAL set to the projection checkout and b set to
`docs/verification/z19-wide/surface/projection`. Before the replay
verify both source hashes by running

```sh
hashes="$PWD/$b/files.sha256"
(cd "$TRIAL" && shasum -a 256 -c "$hashes")
```

The saved solve used Julia 1.12.6 with optimization level 2 for the
replay **and** the comparison. Use `-O2` for both commands. Compare
substep records excluding wall time and cumulative allocation counts.
The timing of the first solve includes compilation.

The solver branch contains a separate radiation benchmark in
`docs/verification/ir-projection`. Use `53d1a8d1` to include the
repeated illumination test. Its solver sources are unchanged from
`93f80588`.
