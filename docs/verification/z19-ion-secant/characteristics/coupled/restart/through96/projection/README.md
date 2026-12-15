# Testing a projected Newton correction in Run 66

The [original replays](../README.md#why-two-later-steps-stalled)
found failed endpoint searches even though all 99 linear calls in
those failed solves met their targets. A radiation energy can be
held fixed while other variables still change its equation. Omitting
that equation in the linear norm hides part of the cost assessed by
the nonlinear search.

We tested the [full-residual fit](../../../../../../../../scripts/cloud_krylov_projection.jl)
as a fallback. The [previous experiment](../../../../../newton/README.md)
also checked the gas residual before accepting a stage. Here the
only change to the solver is the search direction. Gas residuals
are recorded without changing any acceptance test.

## What the search does

Store the products JZ from the existing GMRES basis before
orthogonalization. After the ordinary searches have failed, minimize
the weighted norm of R + JZy over coefficients y using the frozen
nonlinear merit weights on **every** row. The correction Zy still
vanishes on constrained variables. Use the solver's ordinary
coordinate map. Require actual merit decrease and at least the
fraction 10⁻⁴ times the damping factor from the existing line search.
Reevaluate the merit in the solver's workspace before accepting the
trial. Retain the original fallback convergence tests and controller
rules. All measured projection calls succeeded within the first
search. The secondary refit for excessive negative energy changes
was never needed.

## Results

Both [free trials](checked.csv) finished the original proposal's
endpoint. Both then failed the time-error test. The controller made
a smaller second attempt. Compare the work in all attempts. These
trials advance farther and cannot supply equal-time field differences.

| Step | Original GMRES | Projected GMRES | Projected discarded | Accepted duration change |
|---|---:|---:|---:|---:|
| [86](solver/86/free/stages.csv) | 2,108 | 1,193 | 711 | +34.4% |
| [92](solver/92/free/stages.csv) | 1,957 | 1,624 | 421 | +39.3% |

The [fixed trials](work.csv) start from the very same checkpoint
and cap the first proposal at the original accepted duration. The
unmodified controls reproduce the retained GMRES work, saved stage
data, angular field and physical state variables exactly. They
avoid the earlier rejection and have fresh H₂ caches.

| Step | Control → projected GMRES | Largest ΔT (K) | Maximum gas defect, control → projected | Adjusted energy imbalance / H₂ escape, control → projected |
|---|---:|---:|---:|---:|
| [86](solver/86/fixed/stages.csv) | 592 → 470 | 0.000652 | 1.18 × 10⁻¹³ → 2.06 × 10⁻⁶ | 7.24 × 10⁻¹¹ → 1.56 × 10⁻⁶ |
| [92](solver/92/fixed/stages.csv) | 519 → 519 | 0.00000513 | 1.29 × 10⁻⁵ → 1.29 × 10⁻⁵ | 1.47 × 10⁻⁵ → 1.47 × 10⁻⁵ |

The gas defect is the largest absolute material residual times the
stage duration divided by shell mass times sound speed squared. The
measurement separates combined gas and radiation equations. The
energy comparison replaces the lab boundary power by the integrated
ray power and sums absolute imbalances before dividing by total H₂
escape. A small H₂ line refresh mismatch does not imply either of
these checks is small. At 92 the control itself shows this problem.

## Resolution

The [matched-clock comparison](matched.csv) includes the
[weak-group rule from 5c940226](../wien/README.md) and four equal
substeps at both anchors. Comparing the original with quarters, the
maximum gas temperature differences are 0.0586 K and 0.0427 K.
Escaped H₂ energies differ by 303 and 273 parts per million relative
to quarters. At 86 the peak Lyman–Werner energy in erg cm⁻³ is
6.21 × 10⁻²⁴ in the original, 7.52 × 10⁻²² with projection,
2.70 × 10⁻²⁴ with the weak-group constraint and 4.16 × 10⁻²² with
quarters. The peaks lie in four different shells. No one of these
values is a reliable reference for the weak radiation field.

The [strict half-step replay](strict-half/stop.txt) stopped on its
second advance. The controller halved the duration again, reaching
three quarters of the original interval. This is a failed prescribed
schedule. Its partial state never enters an endpoint comparison.

The [repeat at 86](half/86/steps.csv) allowed further subdivision
while requiring the midpoint and final clock to match exactly.
It used a half and two quarters. At [92](half/92/steps.csv) both
halves passed directly. Compared with four quarters, the two
temperature differences fell to 0.00895 and 0.00751 K and the H₂
escape differences to 26.7 and 52.9 parts per million respectively.
At 92 the temperature difference between one and two steps is
4.68 times that between two and four steps. At 86 the nonuniform
subdivision prevents this interpretation. The maximum local band
differences from quarters remain 4.12 × 10⁻²² and 1.96 × 10⁻²³
erg cm⁻³. Resolving the gas temperature does not establish accuracy
in a weak radiation band.

## Decision

Keep the projection experimental. Finishing a formerly stalled stage
can save work, but one trial lost material accuracy and the other
saved no linear work at equal duration. Check the material residual
after the final line refresh and measure weak-band errors under
refinement before promoting any fallback. All trial checkpoints have
separate contracts. None supplies a state to Run 66.

## Reproduction

Use the [step 96 environment and inputs](../README.md#reproduction)
with a fresh OUT directory and the original leg through 96. Each
branch starts independently from the full checkpoint at 85 or 91.
The quarter data were generated by the strict driver in `28599c63`.
The current driver permits extra steps while requiring each target
clock exactly. Both versions check the original solver contract.

```bash
set -eo pipefail
p="$n/projection"
leg="$OUT/leg96"
"${j[@]}" scripts/cloud_stream_projection.jl "${inputs[@]}" "$leg" "$OUT/solver" 86 92
for parts in 2 4; do
    "${j[@]}" scripts/cloud_stream_subdivide.jl "${inputs[@]}" "$leg" "$OUT/div$parts" "$parts" 86 92
done
"${j[@]}" scripts/cloud_stream_wien_matched.jl "${inputs[@]}" "$leg" "$OUT/guard" 86 92
"${j[@]}" test/check_stream_projection.jl "$Y" "$pin" "$OUT/schedule.csv" "$leg" \
    "$OUT/solver" "$OUT/guard" "$OUT/div2" "$OUT/div4" "$OUT/check" 86 92
for name in matched work checked; do
    cmp "$p/$name.csv" "$OUT/check/$name.csv"
done
```
