# Large radiation corrections in very weak groups

Test one numerical choice from `5c940226` on the [two failed
endpoints](../README.md#why-two-later-steps-stalled). The
[trial](../../../../../../../../scripts/cloud_stream_wien.jl) preserves
the original active set and adds a condition only on radiation energy
directions. It leaves line and gas physics, the residual, Newton
tolerance, time-error estimate, solver budgets and timestep controller
unchanged. No output enters the continuous run.

## What the condition does

A positive energy variable can have an enormous correction in
its scaled coordinate even at tiny physical energy. The candidate
temporarily holds this variable in the linear solve when all three
tests hold.

* The equation weight is at most 10⁻⁸.
* The absolute correction exceeds 50, or the band predictor is
  nonfinite.
* The absolute weighted residual divided by the row scale is no
  larger than 0.05 times the Newton tolerance.

These are the proposed constants, with a fixed residual cap only
on the extra branch. No physical argument selects them. The full
nonlinear merit must still decrease and the original exit criteria
apply. A large correction can signal a source turning on. Constraining
such a direction needs validation beyond a reduction in solver work.

## Free proposals

Both replays start at the corresponding archived state just before
the expensive step. [The event counts](free/checked.csv) include
repeated decisions on the same shell and group within an attempt.
At 86, 1,326 of 1,501 additional constraints were in group 3.
At 92, 1,926 of 2,112 were there. All the others were in group 6.

| Step | Original GMRES | Trial GMRES | Original Δt (s) | Trial Δt (s) | Trial retry |
|---|---:|---:|---:|---:|---|
| [86](free/86/steps.csv) | 2,108 | 291 | 8.281 × 10¹⁰ | 1.113 × 10¹¹ | Time error |
| [92](free/92/steps.csv) | 1,957 | 892 | 2.638 × 10¹⁰ | 2.638 × 10¹⁰ | Stage failure |

The first trial passes the stage where the original failed. It
then fails the time-error test and advances 34% farther after
retrying. Its [clock has no exact counterpart](free/comparison.csv)
in the reference trajectory. The second trial retains the stage
failure and reaches the original clock exactly. The [maximum gas
temperature change](free/matched.csv) is 0.00525 K or less.
The [peak Lyman–Werner energy](free/lw-92.csv) drops from
4.38 × 10⁻²³ to 1.90 × 10⁻²³ erg cm⁻³ and moves from shell 1
to 12. The maximum local difference is essentially the entire
original peak. In the forward H₂ term of the pinned solver these
endpoint energies correspond to unshielded rates of at most
2.50 × 10⁻¹⁹ and 1.08 × 10⁻¹⁹ s⁻¹ respectively. These instantaneous
rates cannot bound the integrated response or the reverse term.

## Prescribed durations

Run each proposal again with a cap at the original accepted duration
from the outset. This removes the expensive failed proposal. Compare
with the [retained stages only](../newton/stages.csv) of the original.
The workspace and H₂ cache can differ after a retry. Consequently
this cost comparison does not isolate the effect of the guard alone.

| Step | Original retained GMRES | Guard with prescribed Δt | Maximum absolute ΔT (K) | Peak LW shell, original → guard |
|---|---:|---:|---:|---:|
| [86](matched/lw-86.csv) | 592 | 141 | 6.14 × 10⁻¹¹ | 30 → 68 |
| [92](matched/lw-92.csv) | 519 | 279 | 0.00524 | 1 → 12 |

At 86 the [maximum absolute LW difference](matched/matched.csv)
is 6.00 × 10⁻²⁴ erg cm⁻³ or 96.6% of the original peak. At 92 the
same gas and band differences appear with or without the prior
rejected attempt. The [adjusted ledger](matched/checked.csv) is
also much less accurate at 92, with absolute imbalance divided by
escaped H₂ energy of 8.58 × 10⁻⁶ versus 8.65 × 10⁻¹¹ at 86.

Keep the guard experimental. It is a useful diagnostic for large
directions with little weight. It gives no assurance that a weak band
is accurately resolved. A better target for a reformulation is to
include the response of constrained equations to changes in other
unknowns in the linear merit, while retaining the nonlinear residual
and radiation closure checks. Test such a change against absolute
and relative band errors with time refinement and with non-negligible
local emission before using it in the evolving calculation.

## Reproduction

Use the [parent inputs and original leg96](../README.md#reproduction).
The candidate solver reads only verified angular checkpoints. The
second mode also requires the original steps ledger to prescribe its
clock. Each audit reconstructs the radiation history from the anchor,
checks every added constraint and compares native fields only at
identical two-part clocks.

```bash
set -eo pipefail
w="$n/wien"
for kind in free matched; do
    program=scripts/cloud_stream_wien.jl
    option=()
    if [[ "$kind" == matched ]]; then
        program=scripts/cloud_stream_wien_matched.jl
        option=(--matched)
    fi
    run="$OUT/wien-$kind"
    audit="$OUT/check-$kind"
    "${j[@]}" "$program" "${inputs[@]}" "$OUT/leg96" "$run" 86 92
    "${j[@]}" test/check_stream_wien.jl "${option[@]}" "$Y" "$pin" "$OUT/schedule.csv" "$OUT/leg96" "$run" "$audit"
    cmp "$run/comparison.csv" "$w/$kind/comparison.csv"
    for file in checked matched; do
        cmp "$audit/$file.csv" "$w/$kind/$file.csv"
    done
done
```

To check the forward rates directly from the saved bundles use the
following in the same environment.

```bash
for kind in free matched; do
    for k in 86 92; do
        if [[ "$kind" == free && "$k" == 86 ]]; then continue; fi
        ref="$OUT/ref-$kind-$k.h5"
        trial="$OUT/trial-$kind-$k.h5"
        h5dump -b NATIVE -d /native -o "$ref" "$n/checkpoint-$k/stream.h5" >/dev/null
        h5dump -b NATIVE -d /native -o "$trial" "$w/$kind/$k/checkpoint-$k/stream.h5" >/dev/null
        python3 -B scripts/lw_budget.py --pair "$ref" "$trial" > "$OUT/lw-$kind-$k.csv"
        cmp "$OUT/lw-$kind-$k.csv" "$w/$kind/lw-$k.csv"
    done
done
```
