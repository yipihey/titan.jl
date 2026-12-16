# Adaptive scattering from checkpoint 200 through 254

This experimental trajectory starts from [200](../../../through200/checkpoint-200/sha256).
It uses the adaptive scattering solver throughout and resumes
from its own [234](../from200/checkpoint-234/sha256). The
[twenty additional steps](leg/steps.csv) span 88.90 days.
The [final state](checked/states.csv) has central temperature
4779 K, density 6.58 × 10⁻⁵ g cm⁻³ and 46.49% of hydrogen
nuclei in H₂. It is 29,462 s earlier than the same step number
in the [branch started at 230](../through254/README.md).
The endpoints cannot be used for a matched profile comparison.

## Accuracy and work

* Density controls all 27 [attempts](checked/errors.csv).
  The seven retries are at 235, 238, 241, 244, 247, 250 and 253.
  The maximum LW score is below 4.63 × 10⁻¹³ and the maximum
  IR score is 0.08594 or less against an acceptance limit of 1.2.
* At the last endpoint the [scalar versus angular discrepancy](checked/intervals.csv)
  is at most 2.41 × 10⁻⁶ of the local radiation energy.
  The maximum pair depth reaches 36,242. In the first stage of
  254 the [largest normalized IR residual](checked/stiff.csv)
  is 0.149. Across the step the largest [absolute IR row](checked/shells.csv)
  is 4.21 × 10⁻⁹ or less of the final hydrogen nuclei count
  times kT. The combined gas and continuum ratio is below
  3.45 × 10⁻¹³. Across all 20 steps the [remaining energy error](checked/closure.csv)
  stays below 3.11 × 10⁻⁹ of escaped H₂ energy per step.
* The [direct LW estimate](checked/lw.csv) at 254 peaks in shell
  9 at 5.46 × 10⁻¹⁶. At the centre the [energy in the band](checked/shielding.csv)
  is 0.999997 of the thermal value. The native forward rate
  times step duration before applying the column factor is 8.86.
  The [previous-field test](native/exchange.csv) changes the
  radiative gas exchange by at most 7.55 × 10⁻⁹ in sound speed
  squared units there and elsewhere on this step. The [missing
  direct LW energy response](../through254/README.md#does-the-chemistry-have-a-matching-photon-term)
  remains a limitation. These diagnostics do not validate the
  current shielding prescription for a stellar source.
* The [19 warm timers](leg/cost.csv) sum to 631 s. Peak RSS
  including compilation was 6.87 GB. The final [restart bundle](leg/restart.csv)
  is 509,969 bytes and the [angular replay](checked/history.csv)
  reproduces all 656,195 retained pieces at 254.

## Reproduction

Use the [parent setup](../README.md#reproduction). The first
command repeats the calculation. The others verify the saved
copies in a fresh directory. The gas and radiation power
observer covers only the new leg. The other profile and LW
checks include the full history since 200.

```bash
q="$p/early254"
a="$OUT/early-joined"
b="$OUT/early-checked"
"${j[@]}" -L scripts/mixed_energy_observer.jl scripts/ir_mixed_trial.jl \
    "${inputs[@]}" "$p/from200/checkpoint-234" 254 "$OUT/early-trial"
python3 -B scripts/stream_series.py "$p/from200" "$q/leg" "$p/from200/checkpoint-234" 254 "$a"
python3 -B test/check_ir_mixed_trial.py "$LEG" "$a" 200 254 "$b"
python3 -B test/check_ir_restart.py --errors "$q/leg" 254 "$b/errors.csv"
python3 -B test/check_stream_closure.py --mixed "$a" "$q/leg" "$b/closure.csv" --shells "$b/shells.csv"
python3 -B test/check_ir_stiff_exchange.py "$a" "$b" "$b/stiff.csv"
python3 -B test/check_mixed_lw.py "$a" "$b/lw.csv"
"${j[@]}" test/check_ir_mixed_history.jl "$r/through200" "$a" 200 254 "$b/history.csv"
"${j[@]}" scripts/stream_lw_exposure.jl "${inputs[@]}" "$a" "$OUT/early-native" 201 254 "$r/through200"
diff -r "$q/native" "$OUT/early-native"
python3 -B test/check_lw_shielding.py "$a" "$OUT/early-native" "$b/shielding.csv"
diff -r "$q/checked" "$b"
```
