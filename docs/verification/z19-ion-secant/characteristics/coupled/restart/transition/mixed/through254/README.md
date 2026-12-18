# Rising Lyman–Werner radiation and stiff IR exchange through 254

A cold process resumed the experimental branch at [240](../through240/leg/checkpoint-240/sha256).
The six repeated steps 241–246 match the earlier decoded checkpoints,
profiles, angular histories, controller and solver work. See the
[first](equality-241.csv) and [last](equality-246.csv) comparisons.
The eight new steps advance 9.96 days. The [centre at 254](checked/states.csv)
reaches 4863 K, 7.34 × 10⁻⁵ g cm⁻³ and 45.24% of hydrogen nuclei in H₂.
This remains a numerical experiment with inherited transport errors.
It has not established protostar formation.

## What sets the clock?

Density wins on all 19 [attempts](checked/errors.csv) across 14
accepted steps. The five retries at 241, 244, 247, 250 and 253
come from shells 14, 13, 11, 10 and 8 respectively. The largest
LW error contribution is 6.64 × 10⁻¹³ against an acceptance limit
of 1.2. None of these retries would be removed by relaxing it.
The 13 [warm step timers](leg/cost.csv) sum to 341 s. The cold
step included 403 s of compilation. Peak process RSS was 6.65 GB
on a shared host with one thread per calculation.

## Is the LW field still negligible?

The answer depends on the shielding approximation. The largest
[direct exposure](checked/lw.csv) moves from shell 97 at 250
to shell 11 at 251 and shell 9 at 254. At 254 it is 8.15 × 10⁻¹⁶.
Replacing the field with the previous endpoint at fixed gas
changes that estimate by at most 6.62 × 10⁻¹⁶. In the
[native exchange test](native/exchange.csv) the corresponding
maximum change in the gas source over the step reaches 1.20 × 10⁻⁸
in local sound speed squared units. The test uses the same
[diagnostic definitions](../through240/README.md#lw-exchange-with-the-gas)
as at 240. It excludes the later response of the gas.

| Step | Central T (K) | LW energy / thermal value | Forward rate × Δt before shielding | After shielding |
|---|---:|---:|---:|---:|
| 251 | 4213 | 0.999944 | 0.297 | 2.51 × 10⁻¹⁷ |
| 252 | 4410 | 0.999988 | 0.932 | 6.85 × 10⁻¹⁷ |
| 253 | 4586 | 1.000000 | 2.15 | 1.42 × 10⁻¹⁶ |
| 254 | 4863 | 1.000009 | 13.76 | 7.91 × 10⁻¹⁶ |

The [thermal comparison](checked/shielding.csv) integrates the
Planck distribution over the actual group edges by summing the
exponential series to a tail bound of one floating point spacing.
The rate products are dimensionless endpoint diagnostics. They
are neither probabilities nor a time integration of the chemistry.
The forward rate and its reverse nearly cancel. At 254 the signed
central net production times Δt per H₂ molecule is +3.56 × 10⁻²⁰.
Dividing out the common shielding factor with all fields fixed
gives +6.19 × 10⁻⁴. This exercise cannot predict a solution with
a different opacity or rate.

At solver revision `7dafa1ed`, `hydro/ZoneResponse.jl` sums
the H₂ column from the shell through the outer edge, including
the entire shell. `kinetics/PrimordialNet.jl` multiplies both
directions of the local LW pair by the same shielding factor.
The module summary places this factor in opacity, but
`opacity/MultigroupOpacity.jl` explicitly leaves the H₂ shielding
factor to chemistry. The local energy does not distinguish
incident from locally emitted photons. At the centre the
column reaches 1.78 × 10³⁰ cm⁻² and the H nuclei density reaches
3.29 × 10¹⁹ cm⁻³. The resulting factor is 5.74 × 10⁻¹⁷.

The [original fit](https://arxiv.org/abs/1106.3523) and
[non-LTE reassessment](https://academic.oup.com/mnras/article/484/2/2467/5289878)
address shielding along paths from incident radiation. The latter
finds density and population dependence. Neither establishes that
the entire outward column is appropriate for a nearly thermal
local field here. Validate photon removal, reverse exchange and
the path from each source before inferring weak chemical coupling.
The integration uses the original column and solver tolerances.

## Does the chemistry have a matching photon term?

The [column perturbation](pair.csv) uses a separate process and
three diagnostic evaluations per saved endpoint. Compute the
ordinary residual, set only the H₂ column to zero during a
second evaluation, then reproduce the ordinary result exactly.
All material, radiation, geometry and step values stay fixed.
The test checks that the net LW rate responds by the factor in
the native shielding law. The comparison allows eight Float64
spacings at unity for rearranging a small product of rate factors.

At all 14 endpoints, 241–254, the H₂ abundance equation changed
in every shell. The largest change in net LW production times
step duration per molecule reaches 6.19 × 10⁻⁴ in shell 2 at
254. At all 1,400 samples the temperature row, all six radiation
energy rows, line source array, absorption, emissivity and
extinction were unchanged. This is the endpoint preparation
pass with the separate H₂ line solve held out. It tests direct
dependence on this column. Evolving the changed chemistry would
also affect binding energy, opacity and later transport.

Together with the source trace above, this exposes a missing
direct exchange term for the shielded LW reaction. The
conservation tests below cannot detect an omitted exchange when
both sides are absent. The size of the missing energy transfer
cannot be inferred from the unshielded forward rate alone.

### What v1 can test

The archived implementation in `archive/julia/MGOpac.jl` uses
`mg_fshJ` and `mg_h2lw!`. For a flat incident spectrum define
J(N) as the integral of the shielding law from column N to
infinity. The remaining field is proportional to J(N)/J(0).
The effective cross section is f(N)/J(N) and the rate factor
on the attenuated field is f(N) J(0)/J(N). This avoids applying
the same attenuation twice. `archive/julia/MGRad.jl` transfers
the fluorescent share to the group below LW.

The [24 slab checks](slab.csv) evaluate the archived integral
and gas fraction with the present group width. They differentiate
J independently and check the attenuated and incident rate forms
and the absorbed energy split to 32 machine epsilons for the
short sequences of powers, exponentials and products. The largest
relative error in −dJ/dN versus f is 3.65 × 10⁻¹⁶ or less.
At 1000 K this model removes 59.62 eV of band energy per
dissociation, 4.88 eV to the gas and 54.74 eV to fluorescence.
This effective cost includes absorptions without dissociation.
At zero column v1 evaluates the fit as 0.99997026 and v2
returns unity explicitly. Positive columns agree to roundoff.

These are algebra checks, including extrapolation to the
largest trial column. The v1 model starts outside a photosphere
and has no reverse H₂ emission in the LW group. Its limitations
are explicit in `archive/docs/POPIII_MULTIGROUP.md` sections
18.2 and 18.7. Direct substitution in the nearly thermal core
would discard the reverse process. No new physical prescription
has been applied to either integration.

## Local and global energy accounting

The [row reconstruction](checked/shells.csv.xz) splits gas power
out of the combined temperature row wherever the saved stage
mask requires it. Integrate the rows using their TR-BDF2 weights.
For both stages a common scale is the final number of hydrogen
nuclei in the shell times kT at the final gas temperature. This
is a local comparison scale, not an equation of state.

At 254 stage one the largest IR residual occurs in shell 1.
The [stiff response](checked/stiff.csv) has absorption depth
5.55 × 10⁹ over the stage. A mean correction error of about
4.03 × 10⁻¹¹ produces a row equal to 22.36% of the final local
angular radiation energy. This is 4.82 × 10²⁷ erg and only
5.73 × 10⁻⁹ of the gas comparison scale. The separate gas row is
−4.82 × 10²⁷ erg. The combined gas and six continuum residuals
sum to 1.31 × 10²² erg in that shell. Across the full step the
largest absolute IR residual divided by the gas comparison scale
is 5.96 × 10⁻⁹. The largest combined ratio is 1.68 × 10⁻¹³ or less.

The [global balance](checked/closure.csv) includes the outer face
transport correction, the H₂ source refresh, gas and six continuum
rows. Across 241–254 the absolute remaining error never exceeds
2.61 × 10⁻⁹ of escaped H₂ energy per step. A small combined energy
error can coexist with a large individual radiation residual.
The [inherited discrepancy](checked/intervals.csv) remains near
1% and the time dependence of the radiation field still requires
refinement. See the [earlier-starting experiment](../README.md#starting-adaptive-scattering-earlier).

## Halving every step from 230

The [48 substeps](half/steps.csv) reproduce both clock words at
all 24 full endpoints. The first 20 reproduce the earlier
[half-step calculation](half-check/half-prefix.csv), including
the decoded checkpoint data. This test uses the branch starting
at 230, separate from [Run 67](../early254/README.md).

| Full step | Central density | Central temperature | Central H₂ fraction |
|---|---:|---:|---:|
| 240 | +1.65% | +0.236% | −0.265% |
| 246 | +3.62% | +0.518% | −0.752% |
| 250 | +6.29% | +0.950% | −1.54% |
| 254 | +11.81% | +2.09% | −3.86% |

These [differences](half-check/compared/profiles.csv) are full
minus refined, divided by refined. At the last clock the centre
has 4862.75 K versus 4763.02 K and molecular fractions of 0.45241
versus 0.47057. The largest [LW energy difference](half-check/compared/lw.csv)
is 79.0% of the refined peak. The change in the direct shielded
forward product at fixed refined material is at most 3.71 × 10⁻¹⁶
there. The [integrated H₂ line escape](half-check/compared/budgets.csv)
differs by only 3.76 × 10⁻⁷ in relative terms over the 24 intervals.
Neither this global agreement nor the weak direct LW chemistry
establishes time convergence of the collapse. The [47 warm
steps](half/cost.csv) took 1,115 s. Peak process RSS was 6.82 GB.

At [matched central density](half-check/phase.csv), the coarse
trajectory reaches 6.566 × 10⁻⁵ g cm⁻³ about 20,450 seconds
earlier. Interpolating linearly in density or inverse square root
of density gives 23,320 or 19,070 s, respectively. These are
interpolation sensitivities. With log density as the independent
variable, the central temperature gap shrinks from 99.7 K to
19.7 K and the H₂ fraction gap from −0.0182 to −0.00618. Much of
the difference at this clock is associated with timing.

## Quarter steps from 230

The [96-step calculation](quarter/steps.csv) repeats the
[first 40 substeps](quarter-check/quarter-prefix.csv) of the
shorter experiment. The [angular replay](quarter-check/history.csv)
reconstructs 874,135 pieces at the last of 24 matched clocks.
The final [central state](quarter-check/states.csv) is 4740.79 K,
6.39834 × 10⁻⁵ g cm⁻³ and 0.47466 of hydrogen nuclei in H₂.

The [maximum spatial differences](quarter-check/compared/order.csv)
at the final clock use the quarter-step state in both denominators.
Velocity differences are absolute. The observed order is the base
two logarithm of the ratio between successive differences.

| Field | Full to half | Half to quarter | Order |
|---|---:|---:|---:|
| Density | 12.12% | 2.62% | 2.21 |
| Temperature | 2.10% | 0.469% | 2.17 |
| Hydrogen nuclei fraction in H₂ | 3.82% | 0.862% | 2.15 |
| Velocity | 20417 cm s⁻¹ | 4669 cm s⁻¹ | 2.13 |
| Angular IR energy | 3.80% | 0.845% | 2.17 |

At the [quarter-step central density](quarter-check/phase.csv)
the original run leads by about 25,179 s. The [half-step run](quarter-check/fine-phase.csv)
leads by 4,760 s. Linear interpolation in density and in inverse
square root of density give 5,164 and 4,565 s for the latter.
Comparing half and quarter steps at matching central density
(log interpolation), the temperature gap falls from 22.23 K to
4.06 K and the H₂ fraction gap from −0.00409 to −0.00138.
The two other interpolation choices change the temperature result by
up to 1.54 K. The relative importance of timing changes in the
[hotter interval on the other branch](../early260/README.md#local-timestep-refinement-from-252).

At the last clock, LW energy differences are 90.21% and 14.23%
of the quarter-step peak. Independent integration of the
[thermal bands](quarter-check/thermal.csv) at the central temperatures
reproduces both differences within 1.21 × 10⁻⁵ of the peak. This
explains how a six-group calculation can show very different LW
intensities even when the gas temperature is converging. It leaves
incident stellar illumination untested.

The [timing comparison](quarter-check/timing.csv) starts after
244, the final coarse step with compilation. Across the same
1,339,070 s, the three runs used 255, 352 and 726 solver seconds
and 5,262, 7,065 and 14,412 angular sweeps. The coarse run
retried three times. Neither refined run retried in this window.
Peak process RSS including startup was 6.65–6.82 GB. Timers on
a shared machine include diagnostic work.

## Reproduction

Use the [parent environment](../README.md#reproduction). Run
the first Julia command to repeat the integration. The remaining
commands check the saved files and their exact container hashes.

```bash
v="$p/through240"
q="$p/through254"
"${j[@]}" -L scripts/mixed_energy_observer.jl scripts/ir_mixed_trial.jl \
    "${inputs[@]}" "$v/leg/checkpoint-240" 254 "$OUT/trial254"
for n in {241..246}
do
    python3 -B test/check_ir_restart.py "$p/through246/leg" "$q/leg" "$n" "$OUT/equality-$n.csv"
    cmp "$q/equality-$n.csv" "$OUT/equality-$n.csv"
done
python3 -B scripts/stream_series.py "$p/leg" "$v/leg" "$p/leg/checkpoint-234" 240 "$OUT/to240"
a="$OUT/to254"
b="$OUT/verify254"
python3 -B scripts/stream_series.py "$OUT/to240" "$q/leg" "$v/leg/checkpoint-240" 254 "$a"
python3 -B test/check_ir_mixed_trial.py "$LEG" "$a" 230 254 "$b"
python3 -B test/check_ir_restart.py --errors "$q/leg" 254 "$b/errors.csv"
python3 -B test/check_stream_closure.py --mixed "$a" "$q/leg" "$b/closure.csv" --shells "$b/shells.csv"
python3 -B test/check_ir_stiff_exchange.py "$a" "$b" "$b/stiff.csv"
python3 -B test/check_mixed_lw.py "$a" "$b/lw.csv"
"${j[@]}" test/check_ir_mixed_history.jl "$LEG" "$a" 230 254 "$b/history.csv"
"${j[@]}" scripts/stream_lw_exposure.jl "${inputs[@]}" "$a" "$OUT/native254" 231 254 "$r/through230"
diff -r "$q/native" "$OUT/native254"
python3 -B test/check_lw_shielding.py "$a" "$OUT/native254" "$b/shielding.csv"
python3 -B test/verification_csv.py "$q/checked" "$b"
"${j[@]}" test/check_lw_pair.jl "${inputs[@]}" "$a" "$OUT/pair254"
"${j[@]}" test/check_lw_slab.jl "$OUT/slab.csv"
cmp "$q/pair.csv" "$OUT/pair254/pair.csv"
cmp "$q/slab.csv" "$OUT/slab.csv"
"${j[@]}" -L scripts/ir_mixed_refine.jl scripts/ir_mixed_trial.jl "$a/steps.csv" 2 \
    "${inputs[@]}" "$LEG/checkpoint-230" 278 "$OUT/half254"
h="$OUT/verify-half254"
python3 -B test/check_ir_mixed_trial.py "$LEG" "$q/half" 230 278 "$h" "$a" 2
python3 -B test/compare_ir_trials.py "$a" "$q/half" 2 24 "$h/compared"
python3 -B test/check_mixed_lw.py "$a" "$q/half" 2 "$h/compared/lw.csv"
python3 -B test/compare_ir_phase.py "$q/checked/states.csv" "$h/states.csv" 2 "$h/phase.csv"
"${j[@]}" test/check_ir_mixed_history.jl "$LEG" "$q/half" 230 278 "$h/history.csv"
python3 -B test/check_ir_restart.py --half-prefix "$v/half" "$q/half" "$OUT/to240" "$a" "$h/half-prefix.csv"
python3 -B test/verification_csv.py "$q/half-check" "$h"
```

Repeat the longer refinement with the saved step schedule. The
first line runs a new experiment. Use the archived data for the
comparisons with container hashes.

```bash
"${j[@]}" -L scripts/ir_mixed_refine.jl scripts/ir_mixed_trial.jl "$a/steps.csv" 4 \
    "${inputs[@]}" "$LEG/checkpoint-230" 326 "$OUT/quarter254"
h="$OUT/verify-quarter254"
c="$q/quarter"
python3 -B test/check_ir_mixed_trial.py "$LEG" "$c" 230 326 "$h" "$a" 4
python3 -B test/compare_ir_trials.py "$a" "$q/half" 2 24 "$h/compared" "$c"
python3 -B test/check_mixed_lw.py "$a" "$c" 4 "$h/compared/lw.csv"
"${j[@]}" test/check_ir_mixed_history.jl "$LEG" "$c" 230 326 "$h/history.csv"
python3 -B test/check_ir_restart.py --quarter-prefix "$v/quarter" "$c" "$OUT/to240" "$a" "$h/quarter-prefix.csv"
python3 -B test/compare_ir_phase.py "$q/checked/states.csv" "$h/states.csv" 4 "$h/phase.csv"
python3 -B test/compare_ir_phase.py "$q/half-check/states.csv" "$h/states.csv" 2 "$h/fine-phase.csv"
python3 -B test/compare_ir_trials.py --refinement-work "$a" "$q/half" "$c" 14 "$h/timing.csv"
python3 -B test/check_lw_temperature.py 230 "$LEG" "$a" "$q/half" "$c" "$h/thermal.csv"
python3 -B test/verification_csv.py "$q/quarter-check" "$h"
```
