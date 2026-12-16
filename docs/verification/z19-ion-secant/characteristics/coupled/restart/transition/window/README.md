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

The [verified prefix](through201/verified/accepted.csv) reaches
the same two-part clock as step 201. The [maximum relative
temperature difference](through201/verified/matched.csv) is
1.45 × 10⁻¹³ or less. Angular energy changes by at most
8.38 × 10⁻¹¹ relative to the original, while scalar energy changes
by up to 1.12 × 10⁻⁴. The [ledger](through201/verified/intervals.csv)
shows why. The largest new discrepancy is 7.14 × 10⁻¹² in the first
interval and 2.94 × 10⁻¹² in the second. The largest accumulated
endpoint difference is still 1.62 × 10⁻⁴.

The [cold process measurement](through201/cost.csv) includes 383 s
of compilation in 771 s of step time with peak RSS of 6.67 GB.
The [accepted step](through201/steps.csv) advanced 115,460,843 s
without retries. The saved checkpoint is experimental.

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
    "$LEG" "$d/window/through201" 6 201 "$OUT/verify201"
diff -r "$d/window/through201/verified" "$OUT/verify201"
```

Run a cold restart independently once checkpoint 201 is available.
Compare against 202 in the uninterrupted trial. Cost and memory
measurements can differ.

```bash
resume="$OUT/resume201-6"
"${j[@]}" scripts/stream_scatter_window.jl 6 "${inputs[@]}" \
    "$trial/checkpoint-201" 202 "$resume"
for name in steps restart; do
    grep '^202,' "$trial/$name.csv" > "$OUT/$name.control"
    tail -1 "$resume/$name.csv" | cmp - "$OUT/$name.control"
done
h5diff -q "$resume/step-202.h5" "$trial/step-202.h5"
h5diff -q "$resume/checkpoint-202/stream.h5" "$trial/checkpoint-202/stream.h5"
```
