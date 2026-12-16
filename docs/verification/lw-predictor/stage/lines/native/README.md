# Testing the two-direction solver on the Run 63 cloud

Solver `a34492a1` implements `--h2-iteration secant2` for a fresh
calculation with the existing H₂ tables. The default is still Picard.
Both predictors fall back to unmodified transfer when no physically
admissible prediction is available. The final gas solve must use a
fresh transfer. The new option keeps an extra transfer field and
signed defect vector only inside one stage.

## Does the extra direction still save work with tighter closure?

Yes, on this step. Re-read checkpoint 214 independently in three
Julia processes. Use the saved state, solver settings, input tables
and boundary conditions. Change only the iteration method and line
closure tolerance in a separate experimental configuration. Do not
install any stage hooks. Each process advances one TR-BDF2 step of
238,064,162.769 s, accepts without a retry, reaches both original
clock words and reloads the resulting checkpoint exactly. No such
branch is used to continue the original calculation.

| H₂ iteration | Line tolerance | Newton | GMRES | Transfers + exact hits | Signed imbalance / H₂ escape |
|---|---:|---:|---:|---:|---:|
| One direction, archived | 10⁻⁶ | 78 | 2,758 | 23 + 1 | +5.41 × 10⁻⁸ |
| Two directions | 10⁻⁶ | 67 | 2,310 | 19 + 0 | +2.63 × 10⁻⁸ |
| One direction | 10⁻⁷ | 82 | 2,899 | 28 + 0 | +1.42 × 10⁻⁸ |
| Two directions | 10⁻⁷ | 70 | 2,461 | 22 + 0 | −1.00 × 10⁻⁸ |

The first row uses the [earlier control](../../../../z19-ion-secant/newton/secant/predictor/215/summary.csv)
and the Run 63 solver record. Its workspace is warm. The remaining
rows use the [new numerical results](energy.csv) with fresh workspaces.
The two-direction solve at the original tolerance reproduces the
earlier instrumented trial's step and radiation budgets, including
all 49 field comparisons. The missing cache hit costs one additional
transfer. Cold timings include compilation.

The final two rows differ by at most 1.995 × 10⁻⁵ K and
1.841 × 10⁻¹⁰ in the fraction of H nuclei in H₂. At 10⁻⁶ those
differences were 6.789 × 10⁻⁵ K and 1.369 × 10⁻⁹. The
[profile comparisons](profiles.csv) also cover density, velocity,
line populations, species and radiation groups. All energy entries
are in erg except the ratio. The gap is escaped minus held energy.
The remainder is the ledger imbalance minus the gap.

The opposite signs at 10⁻⁷ show that the direction of the remaining
energy error depends on how the iteration approaches closure. Reducing
the tolerance by a decade is a sensitivity test. It does not establish
an optimal tolerance, timestep convergence, or a bound on accumulated
error. The [Run 66 angular comparison](../README.md) gives a larger
energy imbalance with the second direction at 10⁻⁶. Neither result
justifies promotion to a default.

## Reproduce

Use the [parent setup](../README.md#reproduce), including the pinned
Julia 1.12.6 environment. The [saved runs](steps.tar.gz) include the
two native Run 63 checkpoints, three trial checkpoints, energy ledgers
and timing summaries. The archive SHA-256 is
`5e283a527de5076680194a170d29d8e2b179d6f918402bbdcc79b87ad14b299f`.

```bash
bash test/verify_native_line_depth.sh "$OUT/native-replay"
bash test/verify_native_line_depth.sh "$OUT/native-fresh" "$DIRECTIONS" "$TABLES" "$Y" "$pin"
```

The first command checks the archived snapshots against the pinned
input digests and regenerates the comparison files. The second uses
the original managed Run 63 directory and verified prefix through
at least 215. It starts each integration with a single Julia thread
and one numerical library thread. Timings are excluded from equality
checks. The [integration](../../../../../../test/native_line_depth.jl)
and [independent profile check](../../../../../../test/check_native_line_depth.py)
are in the verification checkout.
