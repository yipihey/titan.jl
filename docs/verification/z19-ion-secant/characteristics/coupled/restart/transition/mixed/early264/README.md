# Does relaxing LW accuracy save steps?

The [extension through 280](../early280/README.md) tests strict
relative accuracy, checks the midpoint retry separately and identifies
which band forced the shorter step.

## Timestep decisions

No recorded attempt from 235 through 264 changes its maximum
error or its pass or retry decision when the LW energy score is
omitted. The offline test rechecks each recorded component from
the three stage values. It excludes both group 3 and the redundant
maximum across all six radiation groups before computing the
maximum again. All other fields and weights remain fixed.

Combine the [first](range254/controller.csv), [second](range260/controller.csv)
and [third](range264/controller.csv) traces by step and attempt.
The overlapping rows at 253–254 and 259–260 agree exactly.
There are 34 distinct attempts through the end of the published
[Run 67 replay](../early260/README.md#run-67-in-the-explorer).
Density sets 24 accepted steps and seven retries. H₂ abundance
sets two accepted steps and one retry. The highest LW score is
1.46 × 10⁻⁹ against 1.2. Temperature sets 261–262. H₂ sets both
attempts at 263 and the accepted 264. Even the rejected attempt
at 263 has an LW score of only 3.66 × 10⁻⁷.

This experiment tests timestep selection. The cost of solving
the implicit equations is a separate question. The [material
predictor and LW correction](../../../through210/native/README.md)
reduced elapsed time by 31.2% over ten warmed, clock-matched
early steps while increasing cumulative allocations by 37.3%.
At [step 231](../lw-trial/README.md) it increased linear iterations
from 187 to 281 and angular sweeps from 1,081 to 2,626. Neither
test justifies a permanent change to the solver.

## Where the current shielding prescription leaves its stated range

This is an experimental restart of the same adaptive branch at
258. [259](equality-259.csv) and [260](equality-260.csv) reproduce
the original solutions. The [four subsequent steps](leg/steps.csv)
advance 83,147 s in 103.03 s of [warmed timers](leg/cost.csv)
on one thread. Peak RSS including compilation is 7.15 GB. The
[history check](checked/history.csv) replays 750,841 angular
pieces at 264. No later checkpoint has been promoted to Run 67.

Titan's pinned `AtomicData.h2_lw_shield` documents 10–10,000 K.
The [endpoint check](range264/coverage.csv) first finds temperatures
above that range at 262 in shells 1–11. The maximum H₂ fraction
there is 0.0966. At 263 and 264, shells 1–13 and 1–14 respectively
are outside. These checks do not bound intermediate stages.
The solver evaluated its existing formula without a temperature
clamp. Values after this crossing document extrapolation only.
The earlier strict shielding test still rejects these states.
The [missing direct LW exchange and distinction between local
and incident light](../through254/README.md#does-the-chemistry-have-a-matching-photon-term)
also limit interpretation within the stated temperature range.
The [reaction comparison](competition/README.md) checks the
column and temperature together against the published slab test
and estimates the local response of the neutral reaction pair.
The [coupled sensitivity test](clear261/README.md) changes
the shielding factor for one step only, in a separate process.

## Source response at fixed material state

The [native perturbations](probe/response.csv) repeat the
[three tests](../early260/README.md#timestep-and-nonlinear-accuracy)
and reproduce all six overlapping rows exactly. Heating is the
largest over shells of Δt Σg |δQg| / cₛ², where Qg is the net
specific heating in each group. Exposure is the largest absolute
change in the direct reaction rate times Δt divided by the local
H₂ density. The table uses the larger response to the two signs.
The two maxima need not be in the same shell.

| Step | T at centre (K) | Exposure for ±0.5% | Heating for ±0.5% | Heating for previous field |
|---|---:|---:|---:|---:|
| 260 | 7652 | 2.78 × 10⁻¹⁴ | 0.000517 | 0.0877 |
| 261 | 8847 | 3.59 × 10⁻¹³ | 0.0450 | 8.22 |
| 262, extrapolated | 10508 | 4.27 × 10⁻¹² | 3.35 | 615 |
| 263, extrapolated | 11576 | 7.72 × 10⁻¹² | 14.4 | 2040 |
| 264, extrapolated | 13062 | 3.94 × 10⁻¹¹ | 190 | 28470 |

These are dimensionless source sensitivities. Holding the rates
constant over Δt neglects relaxation and the response of the rest
of the system. A value above one does not establish an order-unity
temperature change.


## Is a thermal starting guess reasonable at the centre?

Replace **only** the central LW energy by the independently
integrated Planck band at the saved gas temperature. Leave the
other shells, all fluxes and the material state unchanged. This
diagnostic knows the endpoint temperature and cannot establish
how close a predictive temperature would be. It uses a different
perturbation from the whole-field tests above.

At 261 the central LW field differs from the thermal value by
3.50 × 10⁻⁷ of the latter. The [native source response](probe/thermal.csv)
is 3.15 × 10⁻⁶ in heating and 2.47 × 10⁻¹⁷ in H₂ exposure. In
the [central absorption estimate](probe/central.csv), the stored
energy change δE / (ρ cₛ²) is 4.81 × 10⁻¹⁸. The step spans
6.55 × 10¹¹ absorption times at the endpoint opacity. Multiplying
these numbers gives 3.15 × 10⁻⁶. This explains why a small photon
inventory can coexist with a substantial frozen heating sensitivity.
The number of absorption times is Δt ρ c κ_E, distinct from optical
depth along a ray. The fixed-opacity estimate matches the recomputed
absorption contribution to within 6 × 10⁻¹⁰ relative over these six
steps. Neither represents the integrated heating of a relaxing gas.

A solver experiment should start from the current material iterate
and retain angular transport and the full coupled correction. For
a weak group, use the remaining implicit correction to estimate
errors in species, gas energy and momentum in the solver's existing
units. Include radiation transport, flux bounds and conservation
in the final check. Accept an approximation only if these checks
pass and matched replays, including an [incident pulse](../../../through210/pulse/README.md),
retain the required accuracy at lower cost. The central test gives
no reason to impose a thermal spectrum on an illuminated envelope.

## Independent IR warning

At 264 the [first-stage gas and radiation terms](checked/closure.csv)
nearly cancel at about 7.24 × 10⁴⁰ erg each. Their magnitudes exceed
the H₂ energy escaping in that step. In shell 10 the [original IR
row](checked/integral.csv) is 2.33 times the local hydrogen nuclei
count times kT. Its [equivalent integrated form](../early260/integral/README.md)
gives 1.32 × 10⁻¹⁶ on the same scale. This large dependence on
conditioning calls for a coupled replay and refinement. The small
combined residual cannot certify the accuracy of each exchange.

### Replaying 264 with integrated IR exchange

Start a separate [one-step replay](integral/leg/steps.csv)
at the identical 263 checkpoint. Both clock words match at 264.
The [maximum absolute change](integral/checked/differences.csv)
is 5.78 × 10⁻¹¹ K in temperature, 3.67 × 10⁻¹⁵ in H₂ fraction
and 6.99 × 10⁻⁸ of the original IR energy peak. At fixed
duration the two runs both take 14 Newton iterations. GMRES
iterations decrease from 59 to 55 and full IR sweeps from
432 to 399. The replay includes 383 s of compilation, so the
step timers cannot quantify a runtime advantage.

The integrated [IR residual](integral/checked/integral.csv)
peaks at 3.57 × 10⁻⁹ in local radiation units. Evaluating the
original absorption row at this new solution still gives a
peak of 5.68 × 10⁵ in radiation units, or 0.00256 in the local
gas comparison units. The [combined energy audit](integral/checked/closure.csv)
leaves a remainder of −3.58 × 10⁻⁹ of the escaping H₂ energy.
This is evidence of ill conditioning. It does not validate
the physical opacity or the separate exchanges. The new equation
increased linear work at [260](../early260/integral/README.md)
and remains experimental.

## Halving the steps from 258

The [velocity and pressure audit](support/README.md) separates
spatial errors near the origin from these time refinement tests.

The [12 half steps](half/steps.csv) start from the same verified
258 checkpoint. The [history audit](half-check/history.csv)
recovers 808,055 angular pieces at the last clock. Half steps
263–270 span the same 83,147 s as full steps 261–264 and
use 163 s of [warmed timers](half/cost.csv).

At the last clock the [full-step centre](half-check/compared/profiles.csv)
is 47.47 K hotter, 0.786% less dense and lower by 0.001232 in
the fraction of hydrogen nuclei in H₂. At the same density the
[temperature gap](half-check/phase.csv) grows to 94.28 K with
2.89 K sensitivity to the interpolation choice. The half-step
run reaches this density about 474 s earlier. The timing offset
partly masks a material difference. At 261, before the documented
temperature crossing, the corresponding gaps are 28.70 K at the
same clock and 32.67 K at matched density.

## What sets the LW accuracy at 264?

Repeat from 258 with [24 quarter steps](quarter/steps.csv).
The [history check](quarter-check/history.csv) recovers 887,756
pieces at the final clock. Both time words match at each coarse
endpoint. At the final clock the [central LW energy difference](refinement/thermal.csv)
falls from 4.037% for full versus half steps to 0.957% for half
versus quarter steps. Both use the quarter-step field maximum
for normalization. The corresponding central temperature differences
are 47.47 and 11.48 K. Integrating a Planck spectrum at the three
computed temperatures reproduces the two normalized energy differences
to within 2.7 × 10⁻⁹. Resolving the gas temperature matters for
predicting this part of the spectrum even though the LW timestep
score is tiny. This result is local to a nearly thermal core.

The final [observed orders](refinement/order.csv) are 1.92 for
density, 2.05 for temperature, 1.98 for H₂ and 1.90 for velocity.
For turbulent speed the peak moves between shells and the order is
1.33. The [matched density comparison](refinement/fine-phase.csv)
between half and quarter steps gives a 23.90 K central difference
and a 124 s lag in magnitude. These six clocks test temporal
resolution on one grid with the same extrapolated shielding law.

The [warmed timings](refinement/timing.csv) are 103, 163 and 284 s
to advance the last 83,147 s of physical time. On quarter steps the
peak process RSS including startup is 7.32 GB and the warmed steps
allocate 11.46 GB cumulatively. These are different measures of memory.

## Reproduction

Use the [parent setup](../README.md#reproduction) and fresh output
directories. The first command reruns the leg. For container hashes
use the archived copy throughout the remaining checks.

```bash
v="$p/early254"
q="$p/early260"
d="$p/early264"
parent="$q/leg/checkpoint-258"
"${j[@]}" -L scripts/mixed_energy_observer.jl scripts/ir_mixed_trial.jl \
    "${inputs[@]}" "$parent" 264 "$OUT/repeat264"
for n in 259 260
do
    python3 -B test/check_ir_restart.py "$q/leg" "$d/leg" "$n" "$OUT/equality-$n.csv"
    cmp "$d/equality-$n.csv" "$OUT/equality-$n.csv"
done
a="$OUT/series264"
b="$OUT/verify264"
python3 -B scripts/stream_series.py "$p/from200" "$v/leg" "$p/from200/checkpoint-234" 252 "$OUT/to252"
python3 -B scripts/stream_series.py "$OUT/to252" "$q/leg" "$v/leg/checkpoint-252" 258 "$OUT/to258"
python3 -B scripts/stream_series.py "$OUT/to258" "$d/leg" "$parent" 264 "$a"
python3 -B test/check_ir_mixed_trial.py "$LEG" "$a" 200 264 "$b"
python3 -B test/check_ir_restart.py --errors "$d/leg" 264 "$b/errors.csv"
python3 -B test/check_stream_closure.py --mixed "$a" "$d/leg" "$b/closure.csv" --shells "$b/shells.csv"
python3 -B test/check_ir_stiff_exchange.py "$a" "$b" "$b/stiff.csv"
python3 -B test/check_ir_integrated.py "$d/leg" "$b" "$q/leg" "$b/integral.csv"
"${j[@]}" test/check_ir_mixed_history.jl "$r/through200" "$a" 200 264 "$b/history.csv"
python3 -B test/verification_csv.py "$d/checked" "$b"
for n in 254 260 264
do
    python3 -B test/check_lw_control.py 200 "$p/early$n/leg" "$OUT/range$n"
    diff -r "$d/range$n" "$OUT/range$n"
done
"${j[@]}" test/check_lw_exchange.jl "${inputs[@]}" "$a" "$OUT/probe" 200 259 264 "$OUT/range264/coverage.csv"
diff -r "$d/probe" "$OUT/probe"
```

For the integrated replay, use the original 263 checkpoint
and the archived experimental leg for the hash checks.

```bash
h="$OUT/integral264-check"
v="$d/integral/leg"
"${j[@]}" -L scripts/ir_integral_trial.jl -L scripts/mixed_energy_observer.jl scripts/ir_mixed_trial.jl \
    "${inputs[@]}" "$d/leg/checkpoint-263" 264 "$OUT/integral264"
python3 -B test/check_ir_mixed_trial.py "$d/leg" "$v" 263 264 "$h" --integral 200
python3 -B test/check_ir_restart.py --errors "$v" 264 "$h/errors.csv"
python3 -B test/check_stream_closure.py --mixed "$v" "$v" "$h/closure.csv" --shells "$h/shells.csv"
python3 -B test/check_ir_integrated.py --integral "$v" "$h" "$d/leg" "$h/integral.csv"
python3 -B test/compare_ir_integral_trial.py "$d/leg" "$v" 200 "$h/differences.csv"
"${j[@]}" test/check_ir_mixed_history.jl "$d/leg" "$v" 263 264 "$h/history.csv"
python3 -B test/verification_csv.py "$d/integral/checked" "$h"
```

For the refinement, compare all six coarse clocks without
interpolation. Density interpolation is a separate diagnostic.

```bash
v="$p/early260"
h="$OUT/half264-check"
c="$d/half"
"${j[@]}" -L scripts/ir_refine_restart.jl -L scripts/mixed_energy_observer.jl \
    scripts/ir_mixed_trial.jl "$d/leg/steps.csv" 2 "${inputs[@]}" "$parent" 270 "$OUT/half264"
python3 -B test/check_ir_mixed_trial.py "$v/leg" "$c" 258 270 "$h" "$d/leg" 2 200
python3 -B test/check_ir_restart.py --errors "$c" 270 "$h/errors.csv"
python3 -B test/check_stream_closure.py --mixed "$c" "$c" "$h/closure.csv" --shells "$h/shells.csv"
python3 -B test/check_ir_stiff_exchange.py "$c" "$h" "$h/stiff.csv"
python3 -B test/check_ir_integrated.py "$c" "$h" "$v/leg" "$h/integral.csv"
python3 -B test/compare_ir_trials.py "$d/leg" "$c" 2 6 "$h/compared"
python3 -B test/compare_ir_phase.py "$d/checked/states.csv" "$h/states.csv" 2 "$h/phase.csv"
"${j[@]}" test/check_ir_mixed_history.jl "$v/leg" "$c" 258 270 "$h/history.csv"
python3 -B test/verification_csv.py "$d/half-check" "$h"
```

Repeat the last block replacing `half` by `quarter`, stop 270 by
282 and the subdivision argument 2 by 4. Then compare the three runs.

```bash
t="$OUT/refinement264"
python3 -B test/compare_ir_trials.py "$d/leg" "$d/half" 2 6 "$t" "$d/quarter"
python3 -B test/compare_ir_trials.py --refinement-work "$d/leg" "$d/half" "$d/quarter" 2 "$t/timing.csv"
python3 -B test/compare_ir_phase.py "$d/half-check/states.csv" "$d/quarter-check/states.csv" 2 "$t/fine-phase.csv"
python3 -B test/check_lw_temperature.py 200 "$v/leg" "$d/leg" "$d/half" "$d/quarter" "$t/thermal.csv"
diff -r "$d/refinement" "$t"
```
