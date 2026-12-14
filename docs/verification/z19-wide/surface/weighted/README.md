# Weighted angular streaming on four Run 56 intervals

The experimental solver commit is `6ff2dd92` on `science-ir-weighted`.
The [three changed source files](files.sha256) determine the
redistribution, closure and acceptance check. Use its
`docs/verification/ir-weighted` for the independent radiation tests.
This is a separate experiment from the [additive update](../projection/README.md)
and from the [original momentum trial](../momentum/README.md).

Keep the same four initial checkpoints, solver settings and two-part
target clocks. The [substep record](substeps.csv) includes one
error-test rejection at 244. The two accepted durations there were
2,095.00 and 906.19 seconds. All other trials reached their clocks
in a single accepted step. No checkpoint is spliced into a later
interval. The first solve includes compilation.

The [radial records](faces.csv) report both the raw ray prediction and
the stored angular mean at the two implicit quadrature points in the
three single-step cases. The change in storage follows the difference
between the raw and transported face powers, as in the additive trial.
Here each direction takes a fraction proportional to total intensity.
The normalized pressure K/J must agree with its solved value even
when an incoming difference between the scalar and angular energy
persists. The [tests](../../../../../test/check_ir_trial.py) verify this
in addition to the scalar energy decomposition and the force balance.
The [intensity minima](intensities.csv) include the incident bath in
erg/cm³. The [storage comparison](storage.csv) includes all four
endpoints. No intermediate angular states were archived for the
subdivided interval.

The smallest total directional intensity over the ten saved states
was 6.675e−8 erg/cm³. At the step 240 BDF endpoint in shell 30,
the raw angular mean of 0.118399229411 became 0.117893438865
erg/cm³, matching the scalar energy to the digits shown. The stored
and solved K/J were 0.3315795946894857 and 0.33157959468948583.
The largest relative scalar versus angular energy gap at the trial
endpoints remained in shell 59 (up to 2.395e−7). This gap was already
present in each initial checkpoint.

At 240 the [inner face 13 velocity](momentum.csv) ends at −638.28 m/s
with total outward radiation acceleration 1.55e−7 cm/s². The signed
[energy imbalance](resolution.csv) remains −1.30e38 erg, 1.26%
of the outward boundary term. Correcting angular storage in one
interval cannot undo errors already present in the initial state.
Face 1 ends inward at −59.81 cm/s at 244. The criterion stays positive
in the trial at 251, when the control loses it. These short replays
do not establish a persistent stellar core.

Smoke, workflow, solver (12,316 checks), focused IR and boundary tests
and the two-step Eulerian CLI run passed. The production suite passed
396 of 399 checks. The three derivative failures at lines 442, 472 and
532 of `test/test_production_gates.jl` produced the same
[diagnostics](../momentum/d1.txt) as the control after stripping
timings as described in the [regression comparison](../momentum/README.md#regression-status).
No acceptance tolerance changed.

## Repeat

Follow the [momentum instructions](../momentum/README.md#reproduce)
with TRIAL pointing to the weighted checkout and b set to
`docs/verification/z19-wide/surface/weighted`. Verify the source
digests before launching the replays.

```sh
hashes="$PWD/$b/files.sha256"
(cd "$TRIAL" && shasum -a 256 -c "$hashes")
```

Use Julia 1.12.6 and optimization level 2 for both commands,
including the comparison. Also compare intensities.csv. For the
final verification use the weighted pressure identity.

```sh
cmp "$tmp/compare/intensities.csv" "$b/intensities.csv"
python3 -B test/check_ir_trial.py "$b" --weighted
```
