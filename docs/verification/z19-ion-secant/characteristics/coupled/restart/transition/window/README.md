# Continuous scattering comparison from Run 66 step 200

The [step 200 checkpoint](../../through200/checkpoint-200/sha256)
precedes the rapid growth of the [IR discrepancy](../../through230/coherence.csv).
Its largest endpoint discrepancy is already 1.985 × 10⁻⁴ in relative
energy. The diagnostic imports the complete material and angular
history, including that difference. The purpose is to measure
subsequent drift with a larger number of scattering iterations.
Six passes give a high work comparison. The [isolated trials](../README.md)
show that even this setting can miss the 10⁻⁶ scattering target.
It is unsuitable as a universal stopping rule.

Each checkpoint carries the original solver contract, the parent
digest, the scattering method and driver digests and the number of
passes. Only the original 200 bundle may cross the contract boundary.
The reference reader rejects experimental descendants. The trial
uses the same adaptive controller, the same H₂ transfer closure checks
and the same pure streaming guard as the reference. It can reach the
guard at a different step. The verification table includes only exact
two-part clock matches for changes in profiles. Temperature, density
and molecular fraction use the maximum relative difference over shells.
Velocity and turbulent speed differences are absolute in cm s⁻¹.
Radiation differences include the bath in their denominator.

## First accepted step

The [verified prefix](first/accepted.csv) reaches
the same two-part clock as step 201. The [maximum relative
temperature difference](first/matched.csv) is
1.45 × 10⁻¹³ or less. Angular energy changes by at most
8.38 × 10⁻¹¹ relative to the original, while scalar energy changes
by up to 1.12 × 10⁻⁴. The [ledger](first/intervals.csv)
shows why. The largest new discrepancy is 7.14 × 10⁻¹² in the first
interval and 2.94 × 10⁻¹² in the second. The largest accumulated
endpoint difference is still 1.62 × 10⁻⁴.

The [cold process measurement](series/cost.csv) includes 383 s
of compilation in 771 s of step time with peak RSS of 6.67 GB.
The [accepted step](series/steps.csv) advanced 115,460,843 s
without retries. The saved checkpoint is experimental.

## Restart from 201

The [uninterrupted trajectory](check203/accepted.csv) also matches the
original two-part clocks at 202 and 203. At 203 the [maximum relative
temperature difference](check203/matched.csv) reached 5.43 × 10⁻¹³
or less. The scalar IR energy difference grew to 4.49 × 10⁻⁴
relative to the original, while the angular energy difference was
3.19 × 10⁻¹⁰. The [largest accumulated local discrepancy](check203/intervals.csv)
within this trial decreased to 1.04 × 10⁻⁴ at the 203 endpoint.

A fresh Julia process [resumed from 201](restart202/steps.csv) and
reproduced every profile, material and angular dataset at 202.
The first comparison of raw restart records flagged differences.
The [restart check](equality.csv) accounts for all 26 H₂ transfer
requests in both processes. The uninterrupted run reused its last
transfer once. The cold process computed it again. The solver's
`_transfer!` cache is process-local. File hashes and compressed
lengths differ. Compare the outer checkpoint fields and the complete
embedded HDF5 datasets separately. This comparison also requires
equal next timestep, rejection counts, angular digest and step record.

## Full six-pass window

The [accepted sequence](check230/accepted.csv) reaches 230.
A Newton failure at 211 caused one retry at half the duration.
The two shorter steps 211 and 212 together reach the same clock
as the original step 211. This is the last [matching endpoint](check230/matched.csv).
The two schedules now differ, so the 0.0672% density difference
and 0.575% scalar IR difference there include temporal errors.
By 230 this trial is still at 2032 K in the centre, with maximum
pair depth 0.00437. Equal step numbers cannot establish relative
speed or accuracy after the split.

## Reproduction

Use the [parent setup](../README.md#commands). The trial requests
30 steps. Audit any completed prefix by setting `LAST` to its final
step, after the corresponding restart record is present.

```bash
trial="$OUT/window200-6"
"${j[@]}" scripts/stream_scatter_window.jl 6 "${inputs[@]}" \
    "$r/through200/checkpoint-200" 230 "$trial"
PYTHONPATH=test:scripts python3 -B test/check_scatter_window.py \
    "$LEG" "$trial" 6 "$LAST" "$OUT/check-$LAST"
PYTHONPATH=test:scripts python3 -B test/check_scatter_window.py \
    "$LEG" "$d/window/series" 6 203 "$OUT/verify203"
diff -r "$d/window/check203" "$OUT/verify203"
PYTHONPATH=test:scripts python3 -B test/check_scatter_window.py \
    "$LEG" "$d/window/series" 6 230 "$OUT/verify230"
diff -r "$d/window/check230" "$OUT/verify230"
```

Run a cold restart independently once checkpoint 201 is available.
Compare against 202 in the uninterrupted trial. Cost and memory
measurements can differ.

```bash
resume="$OUT/resume201-6"
"${j[@]}" scripts/stream_scatter_window.jl 6 "${inputs[@]}" \
    "$trial/checkpoint-201" 202 "$resume"
export PYTHONPATH=test:scripts
python3 -B test/check_ir_restart.py "$trial" "$resume" 202 "$OUT/new.csv"
python3 -B test/check_ir_restart.py "$d/window/series" "$d/window/restart202" 202 "$OUT/saved.csv"
cmp "$OUT/saved.csv" "$d/window/equality.csv"
```
