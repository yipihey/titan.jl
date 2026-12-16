# How much relative accuracy does the LW predictor need?

The [coupled replay](../../../../../../../../../lw-predictor/README.md)
now measures impulse and energy changes at each candidate, then
compares accepted profiles, clocks and work with a full solve.

Keep full accuracy in the joint solve and the final verification.
For the intermediate radiation prediction, test the absolute effect
of its next correction on molecular survival. A bright field with a
small remaining correction also needs protection. Use the larger of
the present and proposed intensities to test whether the field is weak.

This is an **offline screen** on 794 local linear tests from four
experiments. The separate unsuccessful pulse verification is matched
to its repeated correction and excluded from that count. Each test
includes formation and solution of a linear system. Only subsequent
tests of the same local block could be saved.

| Case | Tests | Applied updates | Small chemical change | Also pass radiation residuals | Weak predictions passing gas check |
|---|---:|---:|---:|---:|---:|
| [201–210](warm.csv) | 610 | 168 | 168 | 73 | 72 |
| [231–234](mixed.csv) | 109 | 29 | 29 | 9 | 9 |
| [Short pulse](quarter.csv) | 32 | 12 | 9 | 3 | 0 |
| [Full pulse](pulse.csv) | 43 | 19 | 13 | 5 | 0 |

For each candidate in these records only one subsequent test would
be saved at fixed material. The [summary](summary.csv) gives an
optimistic saving of 11.8% of local linear tests in the warm sequence
and 8.3% in the mixed sequence. These percentages do not measure wall
time. A less precise prediction can increase joint Newton work.
The [warm comparison](../../../../../through210/native/README.md)
and [mixed comparison](../../../lw-trial/README.md) show why this
distinction matters.

The separation between these cases is large. Among predictions
that passed the residual and chemical-change checks, the maximum
unshielded exposure in the ordinary runs was 6.36 × 10⁻⁸ or less.
The minimum in either pulse was 0.02286 or more. Moving the
exposure veto alone from 10⁻⁶ to either 10⁻⁷ or 10⁻⁵ selects the
same predictions. The data do not sample the transition between
these limits. They cannot establish an optimal threshold for a
gradually brightening star.

## Test

For each recorded prediction with energy density E and proposed
energy density E′, use C from the actual group width and the
[direct loss equation](../README.md). Assume no shielding as an upper
bound at fixed material. Multiply by the entire proposed physical
step Δt, even for a shorter implicit stage.

* Require Δt C max |E′ − E| ≤ 10⁻⁶ and Δt C max(E′, E) ≤ 10⁻⁶
  over all shells. Use the configured H₂ coupling scale as a screening
  hypothesis. The second condition vetoes both illuminated examples.
  A source or boundary change must be evaluated before testing.
* Retain the configured 10⁻⁶ checks on scaled energy and flux rows
  and the thin-face closure discrepancy, including the recorded
  positivity and flux constraints. Only the relative correction
  criterion is a candidate for replacement. Restrict this to the
  predictor after the material solve. Preserve initialization,
  retries and final verification. In the full pulse the failed
  verification had a relative correction of 1.76 × 10⁻⁶ and an
  unshielded correction dose below 3 × 10⁻¹².
* As a retrospective check, bound the change in the gas energy row
  between the proposed stopping point and the converged field by
  adding the two recorded changes from the same initial row, each
  scaled by stage duration divided by shell mass and squared sound
  speed. The largest sum was 1.84 × 10⁻¹⁷ or less against the 10⁻⁶
  Newton scale. This test requires the converged answer.

Summing the remaining absolute direct doses to convergence over the
selected predictions gives 1.95 × 10⁻¹⁰ in the warm series and
2.65 × 10⁻¹² in the mixed series. Each selected correction was the
last applied one. These sums over repeated internal predictions are
sensitivity checks, not physical dose integrals. The traces lack
per-correction momentum changes. Before deployment, check the actual
impulse, energy, boundary illumination and accumulated dose error,
compare identical physical clocks and keep the final coupled tests.
Do not infer the safety of freezing the field from this replay.

## Reproduce

Run in the verification checkout using the archived steps. The test
recomputes scaled residuals and checks that each applied trial became
the next initial state. Use a fresh output directory.

```bash
r=docs/verification/z19-ion-secant/characteristics/coupled/restart
PYTHONPATH=test:scripts python3 -B test/check_lw_stopping.py "$r" "$OUT/stopping"
for sample in summary warm mixed quarter pulse
do
    cmp "$OUT/stopping/$sample.csv" "$r/transition/mixed/early292/dose/stopping/$sample.csv"
done
```
