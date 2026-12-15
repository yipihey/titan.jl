# Coupled restart to the time of Run 60 step 458

This [free trajectory](sequence.csv) starts at the [native replay](../release/README.md)
at the time of Run 60 step 335. It advances 1,229,126.037791 s
with only a final comparison clock. Solver `7dafa1ed` uses the
production-direction correction for all six species and the original
Picard line iteration in this trial. This is independent of the
[Run 63 calculation from the cloud](../../../../../z19-ion-secant/README.md).
The two-part clocks agree exactly at both comparison times.

## Effect on the core

| Central quantity | Run 60 at 458 | Corrected trial at 460 |
|---|---:|---:|
| T (K) | 66,623.39 | 68,768.36 |
| ρ (g cm⁻³) | 0.129484 | 0.147486 |
| Hydrogen nuclei in H₂ | 0.022763 | 0.025158 |
| Helium nuclei in He⁺ | 1.57 × 10⁻²⁷ | 0.395421 |
| Helium nuclei in He²⁺ | 1.42 × 10⁻⁹⁰ | 0.004549 |

These are [fractions at the centre](centres.csv). The [largest
temperature difference](profiles.csv) is 2,164.5 K in shell 5.
Density increases by 13.9% at the centre. The largest absolute
difference in H₂ fraction is 0.05117 in shell 19. There the original
fraction is 0.03327 and the corrected trial gives 0.08443. This is
the shell implicated in the [earlier error retries](../../retries/README.md).

At 335 the trial already incorporates the chemical correction from
the earlier restart. The [initial temperature difference](centres.csv)
is only 0.000236 K. Subsequent hydrodynamics, thermodynamics, chemistry
and timesteps are coupled. The comparison measures the combined
trajectory difference. The [time refinement test](../schedule/README.md)
only extends to the earlier time of 357 and has yet to establish
convergence. Do not interpret the numbers as a precision estimate
or an isolated helium heating term.

## Controller and cost

| Path | Steps | Error retries | Newton retries | Newton in accepted attempts | GMRES | H₂ transfers | Reversals | Largest drop |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Run 60 | 123 | 13 | 0 | 1,628 | 8,074 | 687 | 54 | 50.4% |
| Trial | 125 | 13 | 0 | 1,649 | 8,442 | 701 | 63 | 65.0% |

The [work totals](work.csv) include the three final steps shortened
to reach the compensated clock at the target. Reversal and drop
statistics stop before that first cap, giving 122 free trial steps.
The largest free drop occurs at trial 442. An incoming 24,847 s
proposal after 32,797 s is rejected once and accepted at 11,468 s.
At trial 458 the much larger visible drop to 3,091 s comes from the
clock constraint. That advance had no rejection. It left two steps
of about 1,545 s to hit both parts of the clock exactly.

The [first advance](cost.csv) took 394 s including 355 s of reported
compilation. The following 124 advances took 3,263 s. Peak RSS was
6.39 GB on one solver thread. The sum of absolute step imbalances
per escaped H₂ energy changed from 1.571 to 1.588 ppm. The sum of
[absolute continuum residuals](radiation.csv) increased from 4.21
to 5.05 × 10⁴² erg. Integrated H₂ escape agreed to about one part
in a billion. This global comparison misses the changes in the core.

## Reproduction

Use the [schedule instructions](../schedule/README.md) for
`458 1 --final-only` and the endpoint test. It verifies the starting
configuration, every checkpoint and proposed duration, rejection
counts, ion fractions, energy arithmetic, the final clock, and
physical profiles at the two common times. The tables permit
comparison of all 100 shells, including the low part of the IR
energy. Timings change on a repeat.

## Explorer replay

Run 64 has 126 frames, including the shared anchor at 335.
The file contains 1,551,261 compressed bytes of radial data,
compared to 6,703,200 raw. The [checkpoint digests](inputs.csv),
[input ledger digests](verified.json) and [packed file digests](snapshot.json)
identify this particular realization. The mobile test compares
each trial step's central helium, temperatures, clocks, solver
counts and energy records. It checks all 100 shells in each of two
radial downloads. Run 60 ends later. Match the time of Run 60
step 458 to Run 64 step 460 when inspecting the profiles.

With the [same environment](../explorer/README.md) and the completed trial,
run the following commands to create a new read-only snapshot.

```bash
f="$OUT/trial-frames-free458"
t="$OUT/ion-free458"
"${solver[@]}" scripts/cloud_trial_frames.jl "$TABLES" "$Z" "$pin" "$f" "$n" 335 458 "$t" 460
python3 -B scripts/pack_trial_frames.py "$S" "$Z" "$pin" "$n" "$t" "$f/ion-free458" 458 \
  'Helium correction · free evolution to 458' "$OUT/packed-ion-free458"
python3 -B bin/titan explore "$OUT/packed-ion-free458"
```

In the test terminal, set url to the printed URL including the final
slash and run `node test/explorer_trial.cjs "${url}?run=run1&view=helium" "$t"`.
