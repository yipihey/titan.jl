# Checking the LW energy budget inside the coupled solver

The [paired H₂ line comparison](lines/README.md) keeps these checks
and tests the cost of repeated gas solves. The two-direction line
predictor cuts Newton iterations by 19% in three steps, with a larger
integrated energy imbalance.

The [additional check](../../../../scripts/lw_stage_energy.jl) preserved
all 37 abbreviated predictions and the four bright vetoes in these
three Run 66 experiments. Every accepted gas and radiation state, angular
history and solver work count matched the [earlier predictor](../README.md)
at the same clock. The extra check runs only in this experimental driver.

| Case | Steps | Shortened | Bright vetoes | Largest running energy estimate | Shell |
|---|---:|---:|---:|---:|---:|
| [Warm](warm.csv) | 200–202 | 28 | 0 | 1.348 × 10⁻⁸ | 36 |
| [Mixed](mixed.csv) | 231–234 | 9 | 0 | 3.243 × 10⁻¹⁰ | 1 |
| [Injected pulse](pulse.csv) | 171 | 0 | 4 | 0 | — |

The tolerance here is 10⁻⁶. The largest candidate correction in the
bright test was only 8.14 × 10⁻⁹ in energy units. The direct exposure
of the field itself was 0.0804–0.0863. Keep the absolute exposure
veto even when corrections are tiny.

## Sensitivity to the allowances

The [decision audit](margins.csv) asks how far the two additional
allowances can be tightened before the first decision changes. Scale
the exposure and accumulated chemical limit together with the separate
per-shell absorption limit. Keep ordinary residuals, material checks,
Newton convergence, verification and timestep control unchanged.

| Largest quantity | 37 shortened predictions | 4 injected pulse candidates |
|---|---:|---:|
| Full-step unshielded exposure | 6.3514 × 10⁻⁸ | 0.08630 |
| Chemical correction budget used or proposed | 5.7355 × 10⁻¹¹ | 7.3830 × 10⁻¹¹ |
| Shell energy budget used or proposed | 1.3478 × 10⁻⁸ | 8.1407 × 10⁻⁹ |

The [checker](../../../../test/check_lw_margins.py) reconstructs
these three quantities from the individual shells, including the
earlier accepted shortcuts in each run. Each pulse candidate is a
proposal against empty budgets. Exposure vetoes it before the extra
material solve, so no inference about that solve is possible.
Every row is most restrictive in exposure. The maximum among faint
cases occurs in the mixed run at step 234, solve 31. Even the weakest
pulse has exposure 0.08039.

At 10⁻⁷ all 41 decisions would be identical to those at 10⁻⁶.
At 10⁻⁸ the decision sequence would change. This is a sensitivity
test using the recorded inputs up to the first possible disagreement.
It gives no timing prediction after divergence and does not establish
a safe tolerance for a star turning on. Retain the existing tolerances
and the [illumination history requirement](../onset/README.md).

## What the check covers

Keep the existing cumulative chemical, material, momentum and
radiation checks. Before ending an intermediate prediction early,
also bound direct H₂ absorption including the fluorescent share.
Use each shell's actual stage temperature T and molecular fraction
x₂ from the residual workspace. With the [v1 integrated shielding
law](../exchange/README.md), the unshielded correction D = C Δt |δE|
has a total energy weight x₂ c / (2 kT C J(0,T)). The coefficient C
cancels. The increment in units of n_H,tot kT is

    Δt c |δE| x₂ / (2 kT J(0,T)).

Use the full step and the full proposed LW energy change even for a
midpoint solve. Accumulate absolute increments per shell over the
trial. Any shell exceeding the Newton tolerance requires a standard
prediction. Charge only accepted shortcuts. No exchange is inserted
into the residual. The full joint solve and final verification remain
mandatory. No production setting changes.

This measures a direct effect at frozen composition and gas temperature.
The [previous endpoint estimate](../exchange/endpoints.csv) used the
final gas state as a proxy. Replacing it with live stage data increased
the peak estimate by 0.61% in the warm case and 1.23% in the mixed case.
The trial temperature range was 262–2,405 K. The test cannot certify
internal source geometry, temperature extrapolation, a flash between
stages, or the feedback of [missing molecular exchange](../exchange/README.md).
It uses the incident-field convention. Charging skipped corrections
does not bound evolution over arbitrarily long times. These trial
budgets cover one process from an authenticated parent and are not
serialized for continuation.

The [restart experiment](restart.md) stores both budgets and checks
their recovery against these same recorded warm predictions.

## Accuracy and cost

The [verifier](../../../../test/check_lw_stage_energy.py) reconstructs
all 4,100 shell records at the two stage weights from the original
and trial material. It derives doses from the actual proposed LW
updates, uses a 60-digit slab integral and checks the accumulated
estimates against the live logs. It compares material solves, prediction
blocks, Newton verification, accepted arrays, clock words, angular data
and individual radiation datasets against the archived guard. The new
method digest and budget flag change the restart metadata. All
[18 local tests](unit.log) passed, including rejection on overspend,
failed coupled checks and out-of-range temperatures.

Warm steps 201–202 advance 230,921,687 s. They needed 137 local
linear solves versus 156 in the [unshortened predictor](../warm-checks/cost.csv).
Newton iterations stayed at 159. GMRES iterations fell from 609 to
570. These two steps took 288.57 s compared with the historical
295.19 s unshortened and 280.31 s with the earlier guard. The new
steps allocated 13.34 GB cumulatively. Process peak RSS was 6.94 GB
including compilation. Concurrent single-thread runs shared this host.
These timings do not isolate the effect of the check. They give no
evidence of a speedup beyond the earlier guard.

## Reproduce

Use the [original setup](../reproduce.md) with LW at `436ed0f4`,
including the single-thread environment, inputs, r and lj arrays.
From the verification checkout, replay the [saved trials](live.tar.xz)
and compare with the original archive using a fresh output path.

```bash
bash test/verify_lw_stage.sh "$LW" "$OUT/verified"
```

The archive SHA-256 is
`aac86e7793918e1dfe0ff112b75dffee04e73a3e4a24611e762d20fcae86769d`.
Each case includes the stage-by-stage energy record, checkpoints,
radiation histories and cost logs. To integrate from the three parents
and repeat the comparison, run

```bash
t="$OUT/new-stage"
mkdir "$t"
guard=(-L scripts/lw_stage_energy.jl)
"${lj[@]}" "${guard[@]}" -L scripts/native_lw_window.jl scripts/cloud_lw_native.jl \
    "${inputs[@]}" "$r/through200" "$t/warm" 200 202
"${lj[@]}" "${guard[@]}" -L scripts/ir_mixed_lw.jl scripts/ir_mixed_trial.jl \
    "${inputs[@]}" "$r/through230/checkpoint-230" 234 "$t/mixed"
"${lj[@]}" "${guard[@]}" -L scripts/lw_pulse.jl scripts/cloud_lw_native.jl --parts=1 \
    "${inputs[@]}" "$r/through170" "$t/pulse" 171
bash test/verify_lw_stage.sh "$LW" "$OUT/recomputed" "$t"
```
