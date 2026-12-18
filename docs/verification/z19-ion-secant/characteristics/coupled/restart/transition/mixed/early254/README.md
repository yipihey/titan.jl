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
  is 0.149. Across the step the largest [absolute IR row](checked/shells.csv.xz)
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
python3 -B test/verification_csv.py "$q/checked" "$b"
```

## Run 67 in the explorer

The [earlier snapshot](view/snapshot.json) contains 54 frames.
The [extended replay](../early260/README.md#run-67-in-the-explorer)
adds six more and the LW response histories. The earlier first
frame is 201. Run 66 retains the reference prefix and its own
continuation. The [frame audit](frames.csv) records the two clock
words, checkpoint, angular history and stage file hashes. The Julia
reader reconstructs the H₂ populations for each saved state.
The packer checks the full H₂ abundance profile, both stage depths,
the endpoint mismatch and the native shielding products. The profile
payload compresses from 3,088,800 to 887,624 bytes after Float32
conversion. Use the native files for precision work.

Under structure, compare the forward LW products before and after
shielding with the magnitude of the net LW term. The latter includes
the reverse reaction. None is an integrated abundance change. Under
radiation, compare the corrected IR power used in the energy equation
with the ray and reconstructed lab powers. Histories of the accepted
error scores cover 235–254. Blank entries mean no recorded score.
The [attempt table](checked/errors.csv) also contains rejected steps.

Rebuild from the joined series above or serve the two archived views
directly. The two full browser checks passed on desktop and a 375 px
phone viewport. The mixed test checks both run selections, 54 clocks,
the recorded score history and all 100 shells in the first and last
profile exports.

```bash
"${j[@]}" scripts/cloud_mixed_frames.jl "${inputs[@]}" "$r/through200" \
    "$a" "$OUT/frames67" 200 254
cmp "$q/frames.csv" "$OUT/frames67/checked.csv"
python3 -B test/build_mixed_replay.py "$a" "$OUT/frames67" "$q" "$OUT/view67"
diff -r "$q/view" "$OUT/view67"
bin/titan explore --first-run 66 "$r/through230/view" "$q/view"
# Use the printed loopback URL including its trailing slash in a second terminal.
NODE_PATH=$(npm root -g) node test/explorer_mixed.cjs "${URL}?run=run67" "$q"
```
