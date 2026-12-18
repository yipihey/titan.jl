# Coupled LW shielding sensitivity at step 261

Start from the [unmodified 260 bundle](../leg/checkpoint-260/sha256).
For exactly one step in a separate process, replace the multiplicative
shielding factor by unity in both directions of the H₂ and HD reactions.
The photon field, temperature, ionization, abundances, gravity, line
transfer and fluid variables evolve together. This intentionally extreme
test does not repair the missing molecular photon exchange. Its
checkpoint contract records the diagnostic source and parent digest.
The normal and diagnostic contract checks reject one another's files.

The [instrumentation](leg/unshielded.csv) records 20,681 calls to
the modified function, including 16,481 on dual inputs. The [two
clock words](checked/states.csv) and 28,858.6560100226 s duration
match the [original calculation](../leg/steps.csv). Both use
18 Newton iterations and accept the first attempt. Temperature
in shell 6 remains the largest [error score](checked/errors.csv).
The [angular replay](checked/history.csv) reconstructs 723,791
pieces. The remaining [energy imbalance](checked/closure.csv)
is −1.54 × 10⁻⁸ of escaped H₂ energy.

The [state comparison](checked/differences.csv) gives the following
changes, experiment minus original.

* The largest H₂ change is −1.9063 × 10⁻¹¹ of hydrogen nuclei in
  shell 43. The [local estimate](../competition/README.md) is
  −1.9120 × 10⁻¹¹ there. The central change is +1.56 × 10⁻¹⁴
  versus the local estimate +3.84 × 10⁻¹⁴. The reduced estimate
  is less accurate in relative terms at the centre.
* Temperature changes by at most 3.13 × 10⁻⁷ K, also in shell 43.
  The [half-step comparison](../half-check/phase.csv) changes
  central temperature by 28.70 K at this clock.
* The HD fraction of deuterium changes by at most 3.77 × 10⁻¹⁰
  in shell 1. The peak absolute LW energy change is 1.93 × 10⁻¹³
  of the original peak. The LW radiation equations are active in
  both integrations.

The diagnostic has 74 GMRES iterations versus 72 and 504 full IR
sweeps versus 495. It [evaluates line transfer six times](leg/restart.csv).
The original has five evaluations and one reuse. This difference of
cache state warrants a cold control. The numerical differences above
describe two integrations and include any effect of this work change.
There is no timing comparison between a cold and a warm step.

Even a small chemical response here does not justify dropping the LW
radiation group. Changing its energy and flux also changes continuum
heating. This single step cannot test cumulative errors, the validity
of a local shielding prescription or the response to future starlight.

## Cold restart control

The original step reused one cached H₂ transfer. A separate
[ordinary restart](control/restart.csv) from exactly the same
260 checkpoint performed all six transfers, as did the shielding
experiment. The [restart comparison](equality.csv) verifies identical
profile and checkpoint values (including embedded native fields),
angular history, clocks, iteration counts and error estimate against
the original. HDF5 container bytes can differ. The cache hit therefore
does not explain the measured shielding response.

## Reproduction

Use the [original setup](../../README.md#reproduction). Use archived
files when comparing exact digests.

```bash
d="$p/early264"
v="$d/clear261/leg"
h="$OUT/check-clear261"
"${j[@]}" -L scripts/mixed_energy_observer.jl scripts/ir_mixed_trial.jl \
    "${inputs[@]}" "$d/leg/checkpoint-260" 261 "$OUT/control261"
python3 -B test/check_ir_restart.py "$d/leg" "$d/clear261/control" 261 "$OUT/control.csv"
cmp "$OUT/control.csv" "$d/clear261/equality.csv"
"${j[@]}" -L scripts/clear_lw_trial.jl -L scripts/mixed_energy_observer.jl \
    scripts/ir_mixed_trial.jl "${inputs[@]}" "$d/leg/checkpoint-260" 261 "$OUT/clear261"
python3 -B test/check_ir_mixed_trial.py "$d/leg" "$v" 260 261 "$h" --clear-lw 200
python3 -B test/check_ir_restart.py --errors "$v" 261 "$h/errors.csv"
python3 -B test/check_stream_closure.py --mixed "$v" "$v" "$h/closure.csv" --shells "$h/shells.csv"
python3 -B test/check_ir_integrated.py "$v" "$h" "$d/leg" "$h/integral.csv"
python3 -B test/compare_ir_integral_trial.py --clear-lw "$d/leg" "$v" 200 "$h/differences.csv"
"${j[@]}" test/check_ir_mixed_history.jl "$d/leg" "$v" 260 261 "$h/history.csv"
python3 -B test/verification_csv.py "$d/clear261/checked" "$h"
```
