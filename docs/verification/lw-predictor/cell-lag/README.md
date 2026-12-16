# How much does H₂ respond to a lagged LW field?

Holding the previous Lyman–Werner (LW) energy density for one
local chemistry update changed the H₂ fraction by at most
5.54 × 10⁻¹⁴ within the shielding temperature range. In a separate
bright pulse the current field left **5.56% less H₂** than the
lagged field. Retain the [absolute exposure and energy checks](../stage/lines/span/control/README.md#what-the-switch-tests)
on intermediate predictions. A full step with frozen radiation can
miss an approaching source and change the energy exchange.

## What was compared

For every shell at each of the 58 clocks from 235 through 292, take
the gas at that clock and use the duration of the preceding step as
a local test interval. Compare two implicit backward Euler chemistry
solutions. Use the current radiation in one. In the other, replace only
group 3 with the value at the same fixed shell one clock earlier.
Both use the [finite ion equations](../../primordial-cell/stages/README.md).
Density, temperature and exterior columns stay fixed. The shell's
own contribution to shielding follows its trial molecular density.

The archived hydrogen and charge sums omit H⁻ and H₂⁺. For this
comparison only, initialize their storage terms to zero in both
calculations, then solve both rate balances with the other species.
This choice avoids imposing a [steady state at fixed H₂ and H⁺](../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/ions/kinetic/README.md)
that failed for 15 hot inputs. Their actual prior densities remain
unknown. No checkpoint was changed.

| Maximum difference | 5,382 shells at 10–10,000 K | 418 hotter shells |
|---|---:|---:|
| Direct change in log H₂ survival at fixed composition | 4.15 × 10⁻¹⁰ | 6.42 × 10⁻⁷ |
| Fraction of H nuclei in H₂, absolute | 5.54 × 10⁻¹⁴ | 1.65 × 10⁻¹¹ |
| H₂ number density relative to current-field solution | 5.65 × 10⁻¹³ | 3.96 × 10⁻¹⁰ |
| Fraction of D nuclei in HD, absolute | 4.24 × 10⁻¹³ | 1.50 × 10⁻¹¹ |
| Free electrons per H nucleus, absolute | 1.26 × 10⁻¹³ | 1.02 × 10⁻¹⁰ |

The [summary](summary.csv) gives the location of each maximum.
The direct estimate multiplies the duration by the absolute change
in forward dissociation rate per molecule, evaluated using the
archived gas and column. The other rows include concurrent reactions.
Differences near floating-point precision include solver noise.
The hot cases extrapolate the shielding fit and some reaction rates.

For the bright test, use the archived pulse at shell 99 of step 170.
Both calculations start from the same pre-pulse gas. Only the
current field includes the added energy. The fraction lost relative
to the lagged result was 0.05562791. The [two-stage pulse test](../../primordial-cell/stages/README.md)
also examines a flash between faint endpoints.

These calculations isolate chemical sensitivity. They omit transport,
dynamical feedback and gas energy evolution. They cannot measure
the speed or total error of a coupled calculation. In particular,
the [energy sensitivity](../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/dose/README.md)
exceeds the comparison scale from step 257 onward.

## Resolving the five failed pairs

Both fields initially failed in the He²⁺ equation at (step, shell)
(252, 21), (267, 22), (268, 22), (273, 22) and (274, 22).
For just these failed solves, restart from the same input and
change the Newton equation for He²⁺. With number density j,
production P and loss L, use

    log[(j/Δt + L) / (j_old/Δt + P)] = 0.

This has the same root when both sides are positive. It expresses
a multiplicative change in the log-density variables. The original
untransformed defects still decide descent and convergence at
64 machine epsilons, and the final state is evaluated again using
the original balances. All ten retries passed. The other 11,590
solutions and iteration counts matched the first pass exactly.
This retry was tested only for positive backward Euler histories.

## Reproduction

Use Julia 1.12.6, the molecular-inventory checkout at `a33db70f`
as IV and the [assembled checkpoint series](../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/ions/README.md#reproduction)
as a. Run from the verification checkout with new output directories.

```bash
bash test/verify_lw_cell_lag.sh "$a" "$OUT/recorded"
bash test/verify_lw_cell_lag.sh "$a" "$OUT/rebuilt" "$IV"
```

The first command checks the [archived tables](trials.tar.gz) against
the radiation fields, both clock words, prior direct exposure estimates,
nuclear and charge inventories and [independent flux sums](../../primordial-cell/stages/README.md).
The second regenerates all tables and requires identical output.
Archive SHA-256 is
`b319fc882eca1c4c7ca8e6bb8f36a31a7e7fe2551612489e4b621a45cef5357e`.
