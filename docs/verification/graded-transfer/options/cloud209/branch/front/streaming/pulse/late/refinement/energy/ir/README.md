# Infrared face power during H₂ dissociation

The [stage integrals](budget.csv) compare equal physical intervals on
the archived Run 110 solver. The second event follows the front into
the neighboring shell of the same simulation. Both have a partially
matched outer face followed by a streaming face. The original
[gas rows](../stages.csv) reproduce byte for byte at 4916.

| Eight substeps minus one | 4916, shell 120 | 5092, shell 121 |
|---|---:|---:|
| Duration (s, same for both schedules) | 55773.49 | 53033.74 |
| Endpoint change in H₂ nuclei fraction | +8.79e−6 | +7.02e−6 |
| Endpoint change in temperature (K) | −0.0921 | −0.1494 |
| Gas IR exchange (erg) | −1.07e37 | −1.43e37 |
| Outgoing lab energy (erg) | +1.07e37 | +1.43e37 |
| Outgoing ray energy before local split (erg) | −4.94e35 | −7.93e35 |
| Propagated increment (erg) | +4.81e36 | +6.62e36 |
| Absorption part of shift (erg) | −7.00e35 | −7.45e35 |
| Time-dependent part of shift (erg) | +7.06e36 | +9.16e36 |

At each accepted stage the IR residual equals storage/h + lab_out −
lab_in + force work + gas exchange. For the adjacent outer cell of
volume V, extinction χ and angular energy density shift δE, the face
split also implies

    lab_out − ray_out = right_increment + c V χ δE
                       + V δE / (θ h) + next_lab − next_ray

All powers are in erg/s. The last difference is negligible here.
The two shift terms partition a single correction. They are not extra
heating sources. The check allows 128 floating-point spacings of the
dominant power for reconstruction rounding and integrates with the
[parent TR-BDF2 weights](../README.md). Both balances pass at all
60 stages. The differences grow between the four and eight bin
solutions compared with the two and four bin solutions. These tests
show sensitivity in the transition and do not establish convergence.

The [fixed-state probe](frozen.csv) varies only the stage duration with
previous state set to the checkpoint. It tests explicit duration
dependence of the face equation, not the response of the coupled solution.

## Rejected experiment

In a separate process, trial.jl propagates the full power discrepancy
when the streaming weight is below one. The [one-step solution](trial/path.csv)
moves from 0.0232710 to 0.0235453 in H₂ fraction. Its two-bin change
is −7.30e−6 versus +2.36e−6 on the original solver. The third of four
[attempted bins](trial/attempts.txt) advances only 7664 of 13943 s.
Discard that incomplete schedule. This experiment starts from the
original checkpoint, so changing the closure may introduce a transient.
The production solver is unchanged.

## Reproduction

Use the environment in the [refinement study](../../README.md) and
fresh output directories. Run each command in a separate process.
The final command deliberately aborts on the first schedule mismatch.

    i="$e/refinement/energy/ir"
    for step in 4916 5092; do
        julia --project="$QT" --startup-file=no --compiled-modules=existing "$i/transport.jl" "$LIT" "$B" "$OUT/front$step" 4 "$step"
    done
    PYTHONPATH=scripts python3 -B "$i/check.py" "$OUT/front4916" "$OUT/front5092" > "$OUT/budget.csv"
    julia --project="$QT" --startup-file=no --compiled-modules=existing "$i/frozen.jl" "$LIT" "$B" "$OUT/probes"
    julia --project="$QT" --startup-file=no --compiled-modules=existing "$i/trial.jl" "$LIT" "$B" "$OUT/trial" 4916
