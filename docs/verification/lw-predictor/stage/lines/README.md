# Reducing the number of H₂ line refreshes

The expensive part of this warm cloud interval is repeatedly solving
the gas equations as the line radiation field changes. In the
[paired runs](work.csv) a second direction in the H₂ predictor saved
44 Newton iterations. The summed absolute energy imbalance rose by a
factor of three. **Keep this method opt-in.** The comparison spans
three steps of the diagnostic Run 66 branch.

The [typed solver and refinement test](native/README.md) compare
both methods at a tenfold tighter tolerance on an independent Run 63
checkpoint. This also exercises the new command-line setting.
The [launcher and restart comparison](launch/README.md) checks
package loading, exact continuation and binary explorer data.
The [longer test](span/README.md) follows each branch across
the turnover of central H₂. The [angular replay](rays/README.md)
compares trial and accepted transport at identical inputs.

## A change in the location of the error

At the first midpoint, shells 2, 2 and 42 have the largest absolute
thermal defects after the first three gas solves in both runs. At this
point the two-direction predictor first has enough history. On the
next refresh the peak defect is 0.000132 in shell 39, compared with
0.000787 in shell 41 for a single direction. The one-direction run
subsequently returns to the centre. The extra direction helps when
the signed pattern of the error changes between sweeps.

![Line closure at each Newton work count](convergence.svg)

Each point gives the larger of two dimensionless errors. One is the
sum of absolute shell power changes divided by the sum of absolute
refreshed powers. The other is the largest absolute shell power change
times the stage duration coefficient divided by shell mass times cₛ².
Both must be at most 10⁻⁶. An open circle below the limit still needs
a gas solve with the latest unmodified line field. The horizontal
axis counts Newton iterations from the start of each stage.

## Matched integrations

Both start at the same step 199 [reference](../../../z19-ion-secant/characteristics/coupled/restart/through200/README.md).
They use the [same weak-field allowances](../README.md) and joint
verification. The ordinary secant control reproduces the [earlier
integration](../integrated/README.md) exactly, including the decoded
native state, angular history, both clock words, solver counts and
stage files. The two-direction case reaches those same clock words
by its own controller. All steps took 115,460,843.46634564 s. Neither
run had a rejection.

| Work or error over 200–202 | One direction | Two directions |
|---|---:|---:|
| Gas solves | 67 | 52 |
| H₂ transfers | 71 | 56 |
| Total Newton iterations | 227 | 183 |
| GMRES iterations | 797 | 654 |
| Infrared transport calls | 4,333 | 3,416 |
| Local LW solves, including checks | 201 | 158 |
| Maximum accepted line thermal error | 5.41 × 10⁻⁷ | 2.87 × 10⁻⁷ |
| Maximum accepted line power error | 7.89 × 10⁻⁸ | 2.52 × 10⁻⁷ |
| Sum of absolute energy imbalances / H₂ escape | 4.71 × 10⁻⁸ | 1.42 × 10⁻⁷ |

The [stage data](stages.csv) show 49 single predictions in the
control. In the trial there were six single and 28 double predictions.
Both runs spent one final coupled Newton iteration per gas solve.
All joint checks passed. The [matched profiles](profiles.csv)
at the three endpoints differ in temperature by at most 0.000429 K
and in the fraction of H nuclei in H₂ by at most 4.65 × 10⁻⁹. These
are sensitivities at the same discretization.

Titan adds the escaped line energy to the outgoing energy budget.
The gas uses the held line cooling. Compute each integral separately
with the TR-BDF2 weights and subtract held from escaped. In the
two-direction case this accounts for 99.81% of the absolute imbalance
over the three steps. On subtracting this gap, the largest absolute
remainder is 6.76 × 10³⁴ erg, compared with 6.19 × 10³⁴ erg in the
control. This diagnostic leaves the saved states and ledger unchanged.
The larger mismatch in integrated line power deserves a tighter
closure test even though the peak thermal error fell.

For the two warmed steps, elapsed time decreased from 269.92 to
210.09 s and cumulative allocation from 13.55 to 10.65 GB. The two
Julia processes ran concurrently with one thread each. Peak RSS
including compilation was 6.94 and 6.69 GB. Wall times including
initialization and output were 870 and 789 s. These are single
measurements with diagnostics on a shared machine. An additional
stored field and defect vector cost memory even when fewer iterations
reduce allocation.

## Reproduce

Use the [pinned inputs](../../reproduce.md). The [archive](pair.tar.xz)
contains the two full solver outputs, native checkpoints, angular
history, work counts, signed defects for each gas solve and timings.
Its SHA-256 is
`c9b6a711754777c56c9089b2f1f40d3195c969a4ec0bf9d8c68e65e0dbd9caaa`.
Run from the verification checkout. Use LW at `436ed0f4` for the
instrumented integrations and DIRECTIONS at `a34492a1` for the
typed solver. Both use the same pinned environment.

```bash
bash test/verify_lw_line_depth.sh "$OUT/recorded"
bash test/verify_lw_line_depth.sh "$OUT/fresh" "$LW" "${inputs[@]}"
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$DIRECTIONS" test/check_lw_line_weights.jl "$OUT/recorded"
```

The [checker](../../../../../test/check_lw_line_depth.py) reconstructs
the least-squares projections, verifies all line stages and LW blocks,
compares state arrays and checks the cumulative restart allowances.
The separate Julia test compares the solver's actual weights with
those of the [instrumented predictor](../../../../../scripts/h2_depth.jl)
on all 119 gas solves. The earlier [depth study](../../../z19-ion-secant/newton/secant/predictor/README.md)
explains the fit. Timing and allocation are compared only on the archive.
