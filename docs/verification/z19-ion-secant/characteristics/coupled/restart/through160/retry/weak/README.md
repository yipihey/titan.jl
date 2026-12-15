# How accurately must we solve a weak Lyman–Werner band?

At fixed material composition and temperature Titan's forward
photodissociation rate per H₂ molecule is C × f_sh × E₃. For the
actual 11.2–13.58993546844375 eV group C is 5697.04 cm³ erg⁻¹ s⁻¹.
The shielding factor f_sh lies between zero and one. The corresponding
reverse term is independent of E₃ at this fixed state. An absolute
energy error δE changes the direct loss exposure over duration h by
at most C × h × |δE| if held for that duration. This gives a useful
dimensionless scale even when the local field nearly vanishes.

## Estimate from fixed-material corrections

The [saved iterates](exposure.csv) cover 20 solves at
[133](../../../through140/endpoint/README.md),
[141](../../../through150/endpoint/README.md) and
[161](../README.md). Take the converged restricted solution as the
comparison for each solve. In TR the starting field is the output
of the material solve. In BDF the restricted block starts from its
midpoint seed. These are already informed estimates of the field.
Compare the first available iterate and the result after at most
one correction with the converged result at fixed material state.

| Largest value | Starting estimate | At most one update |
|---|---:|---:|
| Absolute LW energy difference / converged peak | 0.402 | 0.0991 |
| Unshielded change in forward exposure | 6.32 × 10⁻¹⁰ | 1.56 × 10⁻¹⁰ |
| Scaled thin-face flux defect | 5.59 × 10⁻⁵ | 1.90 × 10⁻⁷ |
| Number of violations of the thin flux bound | 0 | 0 |

Four solves required no correction. Using the other sixteen first
updates would remove fifteen of the 31 post-material corrections.
This count excludes predictor work, derivative evaluations and full
checks. It gives no measured wall-time saving. Each exposure uses
the whole proposed step duration even for an intermediate solve.
Do not add these exposures. Multiple nonlinear iterations describe
the same physical stage. The comparison says nothing about unseen
radiation entering during the step, or about the accumulated response
of a changing cloud.

## Proposed acceptance test

Separate the accuracy required for the material response from the
relative accuracy of the weak band. Predict the field at each
implicit stage and hold it during the inner material solve. Recompute
LW with the current sources and outer boundary. Bound the direct H₂
response in every shell, including the outskirts. For a candidate
correction use C × h × |δE| as a first screen against the existing
10⁻⁶ nonlinear tolerance. A small Newton update alone need not bound
the remaining error. Validate the estimate against converged LW
solves. Also evaluate the full equations for H₂, HD, other chemistry,
energy, momentum and radiation with the fresh field. Retain the
positive transported history and check flux consistency. Escalate
to the joint solution during the same stage if the estimate is
unreliable or any check fails. Always retain the original temporal
error and H₂ line transfer tests.

This is a numerical proposal. It requires turn-on tests, multiple
steps, error accumulation checks and timestep refinement before
use in the continuous calculation. Weak or shielded H₂ chemistry
alone cannot certify the field for heating or momentum transfer.

The [partitioned solver trial](partition.md) tests the change to the
inner solve without relaxing the final accuracy of any equation.

## Reproduction

Use the [parent environment](../../README.md#reproduction).

```bash
p="$v/retry"
PYTHONPATH=test:scripts python3 -B test/check_lw_exposure.py "$Y/config.toml" \
    "$OUT/exposure.csv" "$r/through140/endpoint/trial" "$r/through150/endpoint/trial" "$p/endpoint"
cmp "$OUT/exposure.csv" "$p/weak/exposure.csv"
```
