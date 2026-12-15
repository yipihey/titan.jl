# Why the cold shell forces repeated retries

[Run 65](../../README.md) is a resolution experiment. After the
[temperature reversal](../README.md), cooling accelerates even though
H₂ adds heat. At step 98 shell 138 has reached 3.665 K opposite
231.067 K in shell 139. Treat this interval as a failure of the
dilute-gas calculation. No adjusted temperatures enter a simulation.
The [comparison with Run 63](shared/README.md) shows why averaging
the two children can conceal this failure.
The [later plateau](hd/README.md) occurs as the grouped HD heating
grows rapidly below the 10 K lower limit of both emission fits.

## Which side amplifies heat transfer?

At the common face the outward power rises from 4.203 × 10³⁰ to
9.912 × 10³⁰ erg/s between steps 83 and 98. To separate three
inputs, [evaluate the existing flux](face.csv) on every combination
of the two observed inner temperatures, outer temperatures and
remaining state. A bit in the mask selects the later value (1 for
inner T, 2 for outer T, 4 for the rest). Recompute the EOS,
derivatives and flux each time. The two original states are masks 0
and 7. Use only temperatures from the two snapshots, with no extension
to zero or imposed floor.

For each of the six orders of replacing these inputs, take the
change in outward power upon replacing one input. Their average
splits the total change exactly up to roundoff. The [range](contributions.csv)
shows its dependence on which other changes are already present.

| Change from 83 to 98 | Mean change in power | Minimum | Maximum |
|---|---:|---:|---:|
| Cool shell 138 | −1.382 | −1.951 | −0.815 |
| Warm shell 139 | +7.029 | +6.438 | +7.624 |
| All other changes | +0.062 | +0.030 | +0.098 |

Powers are in 10³⁰ erg/s. The hotter neighbour drives the increase
in all six orders. At 98 its heat capacity supplies more than
99.9999999% of the face sum. The [LTE pressure inconsistency](../pressure/README.md)
already affected this side at 83. The replacement test measures
sensitivity of the calculated flux. It does not say how the coupled
solution would respond to changing an equation.

The independently reconstructed flux explains the amplification.
It is the product of mean density, mean temperature, mean heat
capacity, speed, half the mixing length parameter and the signed
superadiabatic contrast after losses. From 83 to 98 that contrast
falls to 0.439 of its initial value while speed grows by just 4.22%.
Mean heat capacity grows by a factor of 4.976. The resulting power
is 2.358 times the initial power. This rise occurs even as the
temperature contrast assigned to a moving parcel shrinks.

At 98 the net convective heating of shell 138 is −2.049 erg g⁻¹ s⁻¹.
The H₂ line contribution is +1.795 × 10⁻⁷ in the same units. The
combined material rate is −2.137. These are endpoint rates. The
material rate removes specific energy times the mass residual from
the energy balance, with the line term from the binary frame.
Neither the sign nor the size of the total stored specific energy
gives the thermal energy available to cool a chemically bound gas.

## What triggered rejection at step 98?

All [21 steps from 78 through 98](solver.csv) had an error retry
and zero Newton rejections. The first request at 98 grew by 18.85%
over the preceding accepted duration. The [traced estimator](errors.csv)
identifies shell 138 temperature on both attempts. The largest term
from any other family was 0.000210 or less. The control reproduces
the full accepted checkpoint.

| Attempt | Duration (s) | Final T (K) | Log term | Stage term | Magnitude |
|---|---:|---:|---:|---:|---:|
| Rejected | 58,801,852 | 3.29558 | −1.2852 | −0.0777 | 1.3629 |
| Accepted | 40,294,623 | 3.66500 | −0.5399 | −0.0336 | 0.5735 |

Use the original endpoints and replace the intermediate sample by
linear interpolation in kelvin to obtain the [log term](split.csv).
The stage term is the signed remainder. A linear fall in kelvin
already produces 94% of the observed magnitude on either attempt.
The cold shell loses 26.14% of its temperature on the rejected
attempt. Controlling fractional change remains important here.

## Can the retry be anticipated?

The unmodified limits from `5c940226` would shorten none of the
[97 outgoing proposals](cooling.csv). The gas is too cold to pass
the temperature gate. An offline forecast instead continues each
shell's last change in kelvin per second over the proposed duration.
Let q be the largest fractional drop from the current temperature.
For 0 ≤ q < 1, substituting a straight temperature decline into the
unit-weight TR-BDF2 estimator gives

    E = [ln(1 − γq) / γ − ln(1 − q)] / (3 ε)

Here γ = 2 − √2 and ε is the checkpoint tolerance. A prediction
reaching zero has no logarithm and leaves E blank. The code sums
the positive series for q ≤ 1/2 to avoid cancellation of the
first-order terms. The series converges at least geometrically there.

Before step 98 the predicted drop is 25.73%, giving E = 1.239.
This is separate from the retrospective split above. The forecast
exceeds the nominal target of one before 92–98 and the acceptance
limit of 1.2 before 97–98. Every flagged step retried. The rule
misses the earlier failures. Its maximum on the 582 Run 63 proposals
through step 583 is 0.120. The output compares stored proposals, not
all of which reached a midpoint unchanged. Keep the estimator and
controller unchanged. Smoothing timestep growth alone cannot repair
the enthalpy transport.

## Reproduction

Use the [fine-grid setup](../README.md) through fine83 and the
[Run 63 setup](../../../nuclear/README.md) through step 583.
Run at the verification root, using solver S at `7dafa1ed`.

```bash
set -eo pipefail
p=docs/verification/z19-ion-secant/199/cold/decline
d="$OUT/fine98"
b="$OUT/through583"
e="$OUT/errors98"
python3 -B scripts/cloud_prefix.py "$FINE" 98 "$d" --extend
cat "$OUT/fine83/prefix.sha256" "$p/extension.sha256" | cmp - "$d/prefix.sha256"
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S")
"${j[@]}" scripts/cloud_face_history.jl "$TABLES" "$FINE" "$d/prefix.sha256" 83 98 138 > "$d/face.csv"
cmp "$d/face.csv" "$p/face.csv"
python3 -B test/test_face_history.py
python3 -B test/check_face_history.py "$FINE" "$d" "$d/face.csv" | cmp - "$p/contributions.csv"
"${j[@]}" scripts/cloud_error_trace.jl "$TABLES" "$FINE" "$d/prefix.sha256" "$e" 98
cmp "$e/errors.csv" "$p/errors.csv"
python3 -B test/test_cloud_error.py
python3 -B test/check_cloud_error.py "$FINE" "$d" "$e" --split | cmp - "$p/split.csv"
awk -F, 'NR==1||$1>=78' "$d/solver.csv" | cmp - "$p/solver.csv"
python3 -B test/test_cloud_step_limits.py
python3 -B scripts/cloud_step_limits.py "$FINE" "$d" 1 97 --cooling | cmp - "$p/cooling.csv"
python3 -B scripts/cloud_step_limits.py "$Y" "$b" 1 582 --cooling > "$b/cooling.csv"
awk -F, 'NR>1 && $17>m {m=$17} END {print m}' "$b/cooling.csv"
```
