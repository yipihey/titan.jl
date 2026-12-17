# Accuracy of nearly cancelling absorption and emission

[Exchange samples](samples.tar.xz) · [Gas residuals](defects.csv) · [Step comparison](proposed/cost.csv) · [Gate decisions](proposed/gates.csv) · [Field differences](proposed/profiles.csv)

The isolated solver candidate is commit
`2054d8d70e367c8b9e58eea68afe8d6aa780eb51` on
`science-exchange-precision`. Its scalar and derivative checks pass
with the same samples. For non-TR weights other than one the candidate
also recovers the two weighted product remainders. The stored replay
results below use the process-local TR-BDF2 experiment at the pinned
parent solver, before integration into the candidate.

The [longer adaptive replay](span/README.md) tests work and drift over
40 original steps. The [fixed gas test](infrared/README.md) isolates
the effect of storing only the mean intensity along each half chord.
The [step 245 fallback](fallback/README.md) checks why 458 linear
iterations were discarded before a backward Euler step succeeded.

## What is lost to rounding?

Replay the [original retry](../README.md) with all 30 gas corrections.
Each proposed state reproduces **every** original residual row on
re-evaluation. There are 870 combined shell checks. The other 24
samples probe the two representable energies on either side of the
first central trial energy in each of six groups. Each probe changes
a single group's high word, holding all other state variables fixed.
The full residual recomputes the material coefficients.

In the first corrected central shell, group 4 absorption and emission
are both about 2.62 × 10¹⁸ erg g⁻¹ s⁻¹. The rounded difference is
−512. Advancing the endpoint energy by one spacing drops the gas
defect from 2.722 to 1.048 times tolerance. Reducing the endpoint by
one spacing changes the stage average but leaves the reported defect
essentially unchanged. In group 1 either one-spacing perturbation
leaves the trapezoidal mean unchanged. Such plateaus can affect the
gas check even with a small scaled Newton residual.

With the saved opacities and emissivities, use exact rational
arithmetic on the binary64 inputs to isolate three operations. The
original transport and line terms stay fixed. Each successive column
replaces more of the arithmetic. An absolute signed ratio above one
fails the gas check.

| Calculation | Failed combined shell checks | First central ratio |
| --- | ---: | ---: |
| Native | 113 | 2.722 |
| Exact final sum | 113 | 2.722 |
| Also exact continuum product and difference | 116 | 1.222 |
| Also exact stage average in the explicit product | 95 | 0.874 |

The largest change from the summation alone is 6.7 × 10⁻¹⁶ in units
of the tolerance. Recomputing the explicit absorption product helps
only when the lost stage average is included in this example. Even
then only call 8 among the original 25 discarded calls passes across
all combined shells. This diagnostic does not recompute Newton steps
or high-precision opacities.

## Arithmetic inside the solve

The [isolated trial](proposed/proposed195.tar.xz) starts at the original
step 194. In both the gas and radiation equations it retains the low
word of the trapezoidal average using TwoSum. Fused multiply-add
recovers the low part of cκ and forms the leading cκE − η difference
with one rounding. Only the existing explicit product changes.
Keep the original derivatives, opacity inputs, transient IR history,
H₂ transfer, gas checks, time estimator and rejection criteria.
This method is specific to the TR and BDF stages. The verification
test checks the derivatives and all 5,364 group samples against
256-bit arithmetic. The largest absolute exchange discrepancy scaled
by stage mass and time in units of gas tolerance is 1.43 × 10⁻⁹.
This measures accuracy for the represented coefficients. The earlier
[shielding extrapolation](../../hot93/README.md) remains unresolved.

The full proposed duration of 12,717.166902468085 s completes in one
step. Both words of its clock agree with Run 93 step 196. That run
took two steps and one rejected attempt. Linear work drops from 361 to
71 iterations and line transfers from ten to five. The new calculation
uses six Newton calls. Two gas corrections still fail. Chemistry in
shell 16 limits the accepted time error at 0.858. The sum of absolute
energy imbalances divided by total absolute boundary work drops from
2.47 × 10⁻⁶ to 1.59 × 10⁻⁶. Integrated escaped H₂ energy differs by
5.11 × 10⁻¹¹ relative.

At the shared endpoint the maximum temperature difference is 3.90 K
and the largest relative differences in temperature and density are
0.0410% and 0.0582%. The largest absolute H₂ fraction difference is
0.000319. These include the change in accepted duration. Work counts
exclude compilation time and are more useful than single-run wall times.

## Repeating at higher temperature

Start a separate [experiment](later/proposed233.tar.xz) from Run 93
step 232. The [full trial](later/cost.csv) reaches the original step
234 clock in 954.389264118508 s with a central temperature of 29,002 K.
Linear work falls from 248 to 63 and transfers from twelve to five.
The absolute energy imbalance relative to absolute boundary work
decreases from 2.13 × 10⁻⁵ to 8.74 × 10⁻⁶. The [field comparison](later/profiles.csv)
gives a maximum ΔT of 0.0098 K and absolute ΔxH₂ of 4.78 × 10⁻⁷.
Five of nine [gas corrections](later/gates.csv) still fail, and the
last accepted correction reaches 0.996 of the allowed gas defect.

Absolute integrated radiation residuals fall from 5.44 to 4.00 × 10³⁶
erg in the first comparison and 8.86 to 6.14 × 10³⁶ erg in the second.
The maximum shell residual relative to stored radiation still reaches
20.68 and 23.64. This ratio compares an integral with an instantaneous
inventory. The arithmetic change alone cannot establish radiation
accuracy. Both runs are isolated tests on the original trajectory.

## Refining from the same state

[Saved trials](nested/nested.tar.xz) · [Work](nested/refined.csv) · [Observed orders](nested/order.csv) · [Profile changes](nested/fields.csv) · [IR moments](nested/angles.csv)

Subdivide each of the two original accepted steps into one, two or
four equal parts. The solver reaches both two-word clocks exactly in
each run. With the original durations the maximum temperature and
density changes compared with the native endpoint are 9.51 × 10⁻¹¹ K
and 1.71 × 10⁻¹⁵ relative, respectively. The much larger differences
for one free step are consistent with temporal truncation. Linear work
in the retained solves falls from 226 to 120 iterations.

| Steps | GMRES | Max ΔT from finest | Max relative Δρ | Max shell radiation residual / storage | Sum absolute energy mismatch / work |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 120 | 1.225 K | 0.0230% | 19.09 | 1.49 × 10⁻⁶ |
| 4 | 194 | 0.246 K | 0.00493% | 9.41 | 2.94 × 10⁻⁶ |
| 8 | 343 | reference | reference | 5.78 | 9.79 × 10⁻⁶ |

At the final clock the base-two log ratios of successive maximum
absolute changes are 1.99 for T, 1.88 for density, 2.02 for H₂ and HD,
and 2.23 for LW energy. Global energy mismatch grows on refinement.
The sum of absolute integrated radiation residuals also grows, from
3.05 to 4.41 × 10³⁶ erg. None of these comparisons establishes
convergence in space or in later stages.

**Infrared flux is an exception.** The maximum change in comoving
flux rises from 169,998 to 351,679 erg cm⁻² s⁻¹ (0.027% to 0.056%
of peak flux) at the outer face of shell 33 in both comparisons.
At the original durations changing the exchange arithmetic alone
changes this flux by less than 10⁻⁶ erg cm⁻² s⁻¹. Integrating the
stored intensities independently by annular intersection volume
recovers both adjacent shell energies to within 2 × 10⁻¹⁵ relative
in all five states. The inward contribution to shell 33 changes by
3.40 × 10⁻⁵ then 6.79 × 10⁻⁵ erg cm⁻³. The outward portion changes
by −2.60 × 10⁻⁶ then −4.12 × 10⁻⁶. This locates the discrepancy in
the angular solution as well as the moment flux. It does not isolate
the cause.

## Reproduce

Use the [parent setup](../README.md) for work, J, LIT and threading.
Restore newton195 first. Use only temporary Julia serialization files
created locally in this experiment, with the same Julia and solver
versions. They carry held stage scratch data and cannot restart a run.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/pressure-precision/growth/acceleration/dissociation/newton/spacing
a="$work/newton195"
(cd "$d" && shasum -a 256 -c archive.sha256)
tar -xkf "$d/samples.tar.xz" -C "$work"
terms="$work/samples/terms.csv"
python3 -B test/check_thermal_spacing.py "$a/replay" "$terms" | cmp - "$d/defects.csv"
jl=(julia --startup-file=no -t1 --compiled-modules=existing --project="$J")
"${jl[@]}" -O1 test/test_trial_exchange.jl "$terms"
# X is a separate checkout at 2054d8d7 with the same Manifest.
julia --startup-file=no -t1 --compiled-modules=existing --project="$X" -O1 \
    test/test_trial_exchange.jl --integrated "$terms"
"${jl[@]}" test/thermal_retry_trace.jl --store-trials "$a/original" "$LIT" "$work/cache" 195
cmp "$work/cache/gates.csv" "$a/replay/gates.csv"
"${jl[@]}" -O1 test/thermal_spacing.jl "$LIT" "$work/cache" "$work/measured.csv"
cmp "$work/measured.csv" "$terms"
(cd "$d/proposed" && shasum -a 256 -c archive.sha256)
tar -xkf "$d/proposed/proposed195.tar.xz" -C "$work"
s="$work/proposed195/window"
cmp "$s/ck/ck_000000194.h5" "$a/original/ck/ck_000000194.h5"
"${jl[@]}" test/trial_exchange.jl "$a/original" "$LIT" "$work/accurate" 195
for t in "$work/proposed195/trial" "$work/accurate"; do
    for mode in cost gates; do
        python3 -B test/check_exchange_trial.py "$mode" "$s" "$t" | cmp - "$d/proposed/$mode.csv"
    done
    python3 -B scripts/compare_cloud_states.py "$s/ck/ck_000000196.h5" "$t/ck/ck_000000195.h5" | cmp - "$d/proposed/profiles.csv"
done
(cd "$d/later" && shasum -a 256 -c archive.sha256)
tar -xkf "$d/later/proposed233.tar.xz" -C "$work"
s="$work/proposed233/window"
"${jl[@]}" test/trial_exchange.jl "$s" "$LIT" "$work/later" 233
for t in "$work/proposed233/trial" "$work/later"; do
    for mode in cost gates; do
        python3 -B test/check_exchange_trial.py "$mode" "$s" "$t" | cmp - "$d/later/$mode.csv"
    done
    python3 -B scripts/compare_cloud_states.py "$s/ck/ck_000000234.h5" "$t/ck/ck_000000233.h5" | cmp - "$d/later/profiles.csv"
done
(cd "$d/nested" && shasum -a 256 -c archive.sha256)
tar -xkf "$d/nested/nested.tar.xz" -C "$work"
s="$work/proposed195/window"
for mode in refined order fields; do
    python3 -B test/check_exchange_trial.py "$mode" "$s" "$work/nested" | cmp - "$d/nested/$mode.csv"
done
brackets="$d/../../../stages/brackets"
(cd "$brackets" && shasum -a 256 -c archive.sha256)
tar -xkf "$brackets/brackets.tar.xz" -C "$work"
python3 -B test/check_exchange_history.py "$work/brackets/control" "$work/proposed195" "$work/nested" | cmp - "$d/nested/angles.csv"
"${jl[@]}" test/cloud_retry_window.jl --exchange "$s" "$LIT" "$work/again" 194 196 matched half quarter
for mode in order fields; do
    python3 -B test/check_exchange_trial.py "$mode" "$s" "$work/again" | cmp - "$d/nested/$mode.csv"
done
# Omit the wall time from a fresh comparison.
python3 -B test/check_exchange_trial.py refined "$s" "$work/again" | cut -d, -f1-9,11- | cmp - <(cut -d, -f1-9,11- "$d/nested/refined.csv")
```
