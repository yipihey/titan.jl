# When the sign of the instantaneous H₂ source becomes unreliable

The [central abundance](central.csv) declines from 0.36626 to 0.31651
between Run 63 steps 275 and 276 over 44,481 s. This includes transport.
At 276 the instantaneous net source in the residual has become positive.
Its sign is sensitive to arithmetic at the very same state.

| Evaluation at step 276 | Molecules cm⁻³ s⁻¹ |
|---|---:|
| Sum of separately exported Float32 channels | +4.210 × 10¹⁵ |
| Net from the solver | +4.863 × 10¹² |
| Net replacing only the neutral H₂ pair by its 256-bit value | −2.281 × 10¹³ |

The [high precision pair](rounding.csv) holds the original collider
factor, abundances and log equilibrium constant fixed. The [error
of that pair](balance.csv) falls from +2.767 × 10¹³ to −2.901 × 10¹¹
using a direct product and to −2.131 × 10¹¹ with a compensated
difference. This tests the arithmetic of one pair. Other terms and
the solution itself have finite precision. The [earlier coupled
test](../../../../../z19-density/surface/product/README.md) shows
why an improved pair cannot establish the sign by itself. The sum
of exported channels also disagrees in sign with the stored net at
272 and 273. Use the net field directly and check abundance changes
against time-integrated chemistry and transport.

## A separate kinetic problem

At 238 the neutral [forward and reverse exchange](cycle.csv) each
exceed 7 × 10¹¹ molecules cm⁻³ s⁻¹. Including ions, exchange forms
1.110 × 10⁴ HD molecules cm⁻³ s⁻¹, almost cancelled by HD dissociation.
At 276 the exchange contribution reaches 1.959 × 10²³. The ratio of
fitted forward to reverse neutral exchange rates exceeds what both
association equilibria require by factors of 3.10 and 4.92 respectively.
No choice of timestep resolves that inconsistency.

With fixed ion reservoirs, imposing neutral detailed balance by
changing an exchange coefficient or by changing HD association
gives [different stationary HD fractions](pool.csv). At 276 the
shifts relative to the original stationary pool are about −0.331
and +0.020 respectively. These are offline sensitivity calculations.
The original rates remain in the trajectory. See the [previous
cycle analysis](../../../../../z19-density/hd-cycle/README.md).

## Reproduction

Use the [solver and environment](../../README.md). These are 62
checkpoint audits and 248 stationary checks. The decimal calculation
verifies the high precision pair independently of the Julia code.

```bash
p=docs/verification/z19-ion-secant/newton/secant/turnover/chemistry
d="$OUT/through276"
o="$OUT/cycle276"
python3 -B scripts/cloud_prefix.py "$Y" 276 "$d" --extend
cmp "$d/prefix.sha256" "$p/prefix.sha256"
"${j[@]}" scripts/cloud_hd_cycle.jl "$TABLES" "$Y" "$d/prefix.sha256" "$o" 215 276 --rounding
python3 -B scripts/cloud_chemistry.py "$Y" 215 276 > "$o/central.csv"
python3 -B test/check_hd_cycle.py "$o/cycle.csv" "$o/central.csv" 215 276
python3 -B test/check_h2_rounding.py "$o" "$o/central.csv" | cmp - "$p/balance.csv"
python3 -B scripts/cloud_neutral_pool.py "$o/cycle.csv" | cmp - "$p/pool.csv"
for name in central cycle rounding
do
  cmp "$o/$name.csv" "$p/$name.csv"
done
```
