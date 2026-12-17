# Timing and repeated accuracy retries during cloud acceleration

The [dissociation and surface measurements](dissociation/README.md)
follow Run 93 through the first protostar flag and the change in
thermal sensitivity to LW radiation.

[Run 93 step records](retries.csv) · [Density clocks](phase.csv) · [Run 92 solver comparison](results.csv)

## Why the time controller retries

On Run 93 steps 73–95 every accepted step follows one time error
rejection. Both the initial and accepted attempts have a recorded
radiation midpoint. All Newton solves complete. The duration of
the accepted step is 68.2–70% of the first proposal. After that
retry the controller usually regrows the next proposal by 20%.
The result is a sequence of shrinking accepted steps with a full
discarded attempt between each pair. The gas and H₂ stages retained
839 linear iterations. Another 887 of the 1,726 were outside those
stages. The interval cost 551.69 solver seconds. Steps 96 and 97
accepted their first attempts.

The [pinned slice](acceleration.tar.xz) verifies the two-part
clock, configurations, attempts and saved proposals. The rejected
attempts on this run have no component-wise time error log. The
[Run 92 fixture](../README.md) has that information from a separate
replay of a similar phase.

## A controller experiment on Run 92

Use the same source, step 77 state, target clock, physics and
tolerances as the earlier comparison. For a curvature error e
proportional to h², the inferred timescale is h/√e. Estimate how
fast the timescale is changing using the ratio of two consecutive
values. Multiply the standard proportional proposal 0.9 h/√e by
that ratio. Use the result only to cap the next proposal and retain
the native factor-of-two shrink limit. No new rejection threshold
or modification to an accepted state is involved. When either
error or the previous duration is zero there is no added cap.

The [experiment](trial/growth-check.tar.xz) reloads the same initial
checkpoint after warmup. After the first accepted step every sampled
physical field equals the control and the next proposal falls from
1.35003e12 to 1.18819e12 s. The new cap sets the proposals on steps
78–82. The target truncates the last step. Only the initial temperature
retry remains. The largest LW contribution across the seven attempted
steps is 1.57e-13 of the time error scale.

| Policy | Accepted steps | Retries | GMRES | H₂ transfers | Solver s | Max ΔT/T | Max Δρ/ρ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Control | 6 | 5 | 448 | 56 | 132.47 | 0.345% | 0.331% |
| Hold after rejection | 6 | 2 | 308 | 38 | 93.02 | 0.489% | 0.460% |
| Predict timescale | 6 | 1 | 254 | 32 | 80.20 | 0.505% | 0.467% |
| Cap at interval / 16 | 17 | 0 | 401 | 52 | 117.29 | 0.033% | 0.028% |
| Cap at interval / 32 | 33 | 0 | 712 | 99 | 248.74 | reference | reference |

All differences use the same final physical time and the finest
calculation. The predictor reduces linear work by 43% and changes
integrated H₂ escape by 0.0572% relative to that reference. Its
maximum absolute xH₂ error is 1.33e-5. The temperature error is
larger than the control's. The nominal 0.5% local curvature target
is not a global accuracy bound. Keep this change offline. Times are
single measurements on a shared machine. Work counts are more
reproducible.

## Timing sensitivity

At fixed resolution compare the first sampled crossings of the
milestone density Xₚ ρ_c / m_H with Xₚ = 0.75. The explorer field
logn_c uses log₁₀(ρ_c / m_H) without Xₚ. Retain the two adjacent
sample times on each path instead of interpolating. Subtract opposite
ends of the two brackets, including the low clock parts. This brackets
sampled transitions and cannot exclude unresolved excursions.

At 10¹⁰ cm⁻³ the crossing is bracketed by steps 109–110 on Run 92
and 105–106 on Run 93. The latter bracket is later by 414.63 to
677.17 Julian years. All ten original milestone files match their
corresponding complete checkpoints. The [additional Run 93
slices](phase/phase.tar.xz) join the retry slice exactly at steps
72 and 97.

Run 93 omitted three calendar stops and used a different build.
It had zero thermal correction attempts through step 110. These
runs therefore reveal timing sensitivity but do not isolate the
effects of the different schedules and roundoff. Comparing physical
profiles at the same age late in collapse can compare very different
stages. Report both elapsed ages and the density brackets.

A separate Run 94 uses the [same initial configuration and launch
as Run 93](../../exchange/surface/heat/closure/integrated/README.md)
with `--rtol 0.00125` and a fresh output directory. The normalized
curvature target is four times tighter, corresponding to about
half the step in a smooth accuracy-limited phase. The initial HDF5
state, controller and metadata agree. Only dterr_rtol changes in
the saved configuration. Neither of these runs uses the offline
predictor.

### First five crossings in the matched refinement

The [six-crossing comparison](stages/brackets/README.md) extends
the clock test through 10¹¹ cm⁻³ and measures thermal and force
profiles on both sides of each crossing.

The [two-part clock comparison](stages/refinement.csv) checks every
checkpoint from the initial state to the first 10¹⁰ cm⁻³ crossing on
each path. It verifies identical initial fields, boundary, provenance
and launch arguments except for the output directory and tolerance.
Each milestone file must match the complete checkpoint byte for byte.

| nH (cm⁻³) | Run 93 step | Run 94 step | Run 94 minus Run 93 (yr, rounded) |
| --- | ---: | ---: | ---: |
| 10⁶ | 69 | 100 | −62,526 to +59,456 |
| 10⁷ | 74 | 110 | +3,182 to +59,966 |
| 10⁸ | 86 | 127 | +2,237 to +8,638 |
| 10⁹ | 97 | 143 | +1,590 to +2,657 |
| 10¹⁰ | 106 | 158 | +1,823 to +2,006 |

The latter four intervals exclude zero. The tighter run crosses later.
These are sampling intervals. Two tolerances do not establish the
converged age or the order of the error.

### Integrated H₂ energy

The [archived step records](stages/budgets.tar.xz) cover startup through
the first accepted sample above 10¹⁰ cm⁻³ on each path. They have
different end times. Verify both recorded H₂ energies independently
from the two stage powers before summing. The gas uses a held line
field during Newton iteration. The ledger uses the escaping energy
computed with the refreshed field. Their difference, escape minus
held loss, contributes directly to the signed energy imbalance.

| Run | Sum of absolute escape (erg) | Imbalance | H₂ refresh | Remaining imbalance |
| --- | ---: | ---: | ---: | ---: |
| 93 | 3.7252 × 10⁴⁷ | 4.0425 × 10⁻⁸ | 4.0234 × 10⁻⁸ | 8.3730 × 10⁻¹⁰ |
| 94 | 3.7318 × 10⁴⁷ | 6.0049 × 10⁻⁸ | 5.9893 × 10⁻⁸ | 7.8713 × 10⁻¹⁰ |

For each of the last three columns sum absolute values over steps and
divide by the second column. Subtract the signed H₂ refresh from the
signed imbalance before taking the absolute value of the remainder.
Other energy residuals can still cancel within a step. This accounting
does not measure the time integration error.

In the explorer use `view=line-refresh` for the signed mismatch in erg.
Use `view=after-h2` for the remaining signed imbalance divided by the
absolute boundary work of the step. That denominator includes line
escape and is different from the interval scale in the table. Both
series are in the history download. Existing audited values and gaps
take precedence. Subtracting two rounded energies can lose precision.

Set `work` to an empty directory and `URL` to the viewer root. The browser
test also needs the corresponding Run 93 directory and Playwright.

```bash
d=docs/verification/pressure-precision/growth/acceleration
(cd "$d/stages" && shasum -a 256 -c archive.sha256)
tar -xkf "$d/stages/budgets.tar.xz" -C "$work"
for run in run93 run94; do
    python3 -B scripts/cloud_line_budget.py --summary "$work/budgets/$run" | cmp - "$work/budgets/$run.csv"
done
node test/explorer_line_energy.cjs "$URL?run=run93" "$RUN93/conservation.csv" 126
```

### Cost of the H₂ line iteration in Run 93

The [fixed-duration replay at step 126](stages/history/README.md)
evaluates a predictor with three prior fields and repeats the
comparison with tighter line closure.

[Stage records](stages/h2_stages.csv) · [Step totals](stages/solver.csv) ·
[Work breakdown](stages/work.csv)

| Step | Coupling solves | Newton | Newton per solve | GMRES per Newton | Wall s |
| --- | ---: | ---: | ---: | ---: | ---: |
| 105 | 10 | 27 | 2.70 | 3.89 | 29.17 |
| 126 | 24 | 62 | 2.58 | 10.39 | 91.82 |

Both steps accepted on the first attempt. Each count combines the
midpoint and endpoint. Each solve uses held H₂ line coefficients
while Newton updates the coupled state. At step 126 there were 18
predictions across the two stages. Acceptance requires freshly evaluated
transport and the original 10⁻⁶ limits on relative line power mismatch
and local energy mismatch in units of shell mass times sound speed
squared. The separate LW continuum equation is inside each gas solve.
The totals identify two costs, repeated line updates and rising Krylov
work per Newton correction. They cannot isolate the continuum group's
share. Step 106 had the only retry over steps 105–126. Its 116 extra
linear iterations are recorded separately. Wall time includes retries.

Reproduce the stage comparison from these saved records and the
density comparison from the two complete run directories. The live
directories remain outside Git.

```bash
export PYTHONPATH=test:scripts
d=docs/verification/pressure-precision/growth/acceleration
python3 -B test/check_cloud_acceleration.py --coupling "$d/stages" 105 126 | cmp - "$d/stages/work.csv"
python3 -B test/check_density_clock.py --refine-time "$RUN93" "$RUN94" 10 | cmp - "$d/stages/refinement.csv"
```

## Reproduction

Restore the [original control and refinements](../README.md) as
`$work/growth` and [Run 92](../../molecular/README.md) as
`$work/molecular`. Use the same pinned C solver and tables LIT.
Set the same single-thread environment and Python search path.

```bash
d=docs/verification/pressure-precision/growth/acceleration
for folder in "$d" "$d/phase" "$d/trial"; do
    (cd "$folder" && shasum -a 256 -c archive.sha256)
done
tar -xf "$d/acceleration.tar.xz" -C "$work"
tar -xf "$d/phase/phase.tar.xz" -C "$work"
tar -xf "$d/trial/growth-check.tar.xz" -C "$work"
python3 -B -m unittest test_cloud_acceleration test_cloud_growth test_cloud_error
python3 -B test/check_cloud_acceleration.py "$work/acceleration" | cmp - "$d/retries.csv"
python3 -B test/check_density_clock.py "$work/molecular" "$work/acceleration" "$work/phase" | cmp - "$d/phase.csv"
a="$work/pressure/angular"
python3 -B test/check_cloud_growth.py --predict "$a" "$work/growth" "$work/growth-check" | cmp - "$d/results.csv"
julia --startup-file=no -t1 --compiled-modules=existing --project="$C" \
    test/probe_cloud_growth.jl "$a" "$LIT" "$work/repeat" warm predict
python3 -B test/check_cloud_growth.py --predict "$a" "$work/growth" "$work/repeat"
```

The replay instruments the time estimator in its own process and
Julia may report replacing its documentation. Check work counts and
state differences separately from elapsed times.
