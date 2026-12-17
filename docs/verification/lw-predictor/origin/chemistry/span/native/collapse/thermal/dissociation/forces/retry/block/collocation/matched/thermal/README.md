# Gas energy during a Lyman–Werner replay

[Results](results.csv) · [Replay archive](gas105.tar.xz) · [Parent experiment](../README.md)

## Why the energy error escaped detection

At Run 84 step 105 on the 86-shell grid, hold the line field fixed
during each Newton solve. At every proposed successful exit, undo any
addition of the continuum rows to the gas equation. Compare the resulting
shell power with a fresh independent residual evaluation. The maximum
difference was zero for all candidate exits in both instrumented runs.
The control reproduced the parent split checkpoints and energy ledgers.

Use the ratio `abs(gas power) * stage duration / (shell mass * sound speed²)`
to measure the gas error. All quantities are evaluated at the stage.
This is the energy scale already used to check changes after an H₂ transfer.
The Newton merit function uses different scales for conditioning.

| Exit | Step and stage | Applied fraction | Scaled residual norm | Peak gas ratio | Shell |
| --- | --- | ---: | ---: | ---: | ---: |
| Small correction | 105 midpoint | 1/2048 | 4.55e-7 | 6.56e-5 | 2 |
| Rescue | 105 endpoint | 1 | 3.13e-7 | 5.56e-5 | 18 |
| Small correction | 106 midpoint | 1/512 | 6.20e-7 | 8.87e-5 | 2 |

The first damped update measured only 4.58e-8. In shell 2 the gas
merit scale exceeded the acoustic power scale by a factor of 178.5.
The endpoint also passed its stricter rescue limit of 5e-7. A check
on damping alone would miss this second case. The error at 106 was
in an intermediate solve and disappeared before final acceptance.

## Holding the line field fixed

The instrumented `enforce` run continues Newton with a fresh matrix
if a gas row exceeds the existing Newton tolerance (1e-6). This
requires no further evaluation of the H₂ radiation field until the
held gas has converged. The three suspect exits fail this check.
The first reaches a peak of 9.16e-14 after seven more iterations.

The signed step 105 error changes from −1.727e40 to −9.924e36 erg,
or from 1.069e-5 to 6.145e-9 of absolute flux work. The remaining
imbalance is dominated by escaping minus held line energy. At step
106 the peak absolute temperature and H₂ fraction differences from
the original calculation are 6.75e-11 K and 6.18e-16. Agreement
at the same timestep is a consistency test. It gives no estimate of
the discretization error common to both trajectories.

Both replays use two equal steps of 4,239,082,807.993443 s. They
start directly with the accepted timestep. The running original
expended 3,313 GMRES iterations and 14 line transfers including
a failed attempt. The control used 1,133 iterations and 11 transfers.
Enforcement used 1,722 and 10. The extra LW block solves also have
a cost. No wall-clock speedup follows from these counts.

## Interpreting small LW corrections

For each stage multiply the maximum absolute LW energy correction
by the unshielded dissociation coefficient per energy density and
the TR-BDF2 quadrature duration. Sum over both steps. This exposure
is 5.68e-12 for enforcement, compared with 3.17e-9 for the full
field. Shielding is set to unity only in this diagnostic. The
maximum relative LW update reaches 0.00365. The correction estimates
instantaneous sensitivity at fixed gas, without bounding future error.
An illumination history can change the conclusion. See the
[separate bright perturbation](../../README.md).

Use both a chemical exposure budget and checks on changes to gas
heating, forces and other species when deciding how accurately to
iterate a weak field. Preserve endpoint positivity, flux and energy
equations, the H₂ line check, the timestep estimate and the gas
energy check independently. A fixed redshift or luminosity cutoff
could miss the onset of illumination. No such switch is enabled.

## Coupled solver trial

The solver variant `native` uses the residual snapshot already
required before an H₂ transfer. A failed check spends a gas solve
from the same stage budget and leaves the field unchanged. A
retry starts a fresh Newton solve, with its own iteration history.
This costs one more GMRES iteration than the diagnostic continuation.
The diagnostic LW predictor and midpoint changes still run only in
the replay harness. Run 84 is unchanged.

| Step | Newton | GMRES | H₂ transfers | Peak gas ratio | Absolute imbalance / absolute flux work |
| --- | ---: | ---: | ---: | ---: | ---: |
| 105 | 35 | 809 | 5 | 9.16e-14 | 6.15e-9 |
| 106 | 38 | 914 | 5 | 8.87e-14 | 1.01e-8 |

The endpoint agrees with the original within 6.61e-11 K and
5.83e-16 in molecular fraction across 86 shells. The first three
stages each used three gas solves and the last used two. The
held-field retry leaves the measured count of radiation transfers
at ten. All four final LW block checks passed. These two steps
do not establish behavior near radiative equilibrium, with large
opposite heating and cooling rates, or at stellar temperatures.
Keep this experiment separate until those regimes are tested.

In the results file, the columns prefixed by `interval_` describe
the **whole two-step window** and repeat on both rows. The last
six columns are maximum absolute differences from the original
at that step. Temperature is in K, density in g/cm³, group energy
and flux in cgs, and abundance and level fractions dimensionless.
The signed energy columns are in erg.

## The running cloud

[Endpoint samples](late.csv) · [Input digests](late.sha256)

For each of the 46 endpoints from 105 through 150, verify the LW
profile against the checkpoint at the exact same high clock word.
Use all six signed molecular rate channels saved in the explorer.
The LW fraction is the magnitude of its net rate divided by the
sum of magnitudes of those six rates. The maximum was 7.8823e-7
over all shells and 4.6527e-17 in the central shell. In contrast,
at step 135 the first H₂ line refresh differed by 0.02256 and
0.01577 on the local energy scale at the two stages. The gas
and line iteration still has consequential work to do.

The largest unshielded dissociation coefficient evaluated at an
endpoint times the preceding step duration was 4.156e-8. This is
a sampled diagnostic. A short flash within a step could be missed.
The two-stage replay above also checks the interior stage.
The late table requires access to the original managed Run 84 with
its frames and checkpoints. Recompute it using

```sh
python3 -B scripts/lw_budget.py --history "$RUN84" "$here/late.sha256" 105 150 | cmp - "$here/late.csv"
```

## Regression checks

The pre-change smoke test passed and a 12-shell Eulerian run took two
steps to 5,000,000 s. With the solver change, 63 workflow checks,
12,613 solver checks, 518 production checks and 2,047 transfer and
stage checks passed. The stage test initially failed two historical
comparisons. At exactly 2,000,000 s both the original and revised
solvers gave 254.13829563761362 K and 2.6724610817894605e33 erg/s,
against 252.91821845585412 K and 2.672729334647437e33 erg/s in
the 12-shell material study at 6b336627. The ABN02 initialization
has since changed. The old results remain in the study. The current
test assembles a direct backward Euler solve outside the integrator
from the same initial state, compares all shell temperatures and
refreshes the line luminosity. It uses the original Newton tolerance.
This tests integration with the same physics routines.

From the solver checkout with the single-thread environment, run

```sh
j=(julia --startup-file=no --compiled-modules=existing --project=. -t1)
"${j[@]}" -e 'include("test/test_experiment.jl"); include("test/test_v2_perf_improvements.jl")'
"${j[@]}" test/test_production_gates.jl
"${j[@]}" -e 'include("test/test_h2_transfer.jl"); include("test/test_h2_stages.jl")' "$LIT"
```

## Reproduction

Use the parent instructions to obtain the original solver `M`, the
verification checkout, the exact single-thread environment and the
tables `LIT`. In the verification checkout, extract the parent archive
to set `q` and the matching solver source to `root/matched/z71/source`.
The comparison below uses only the saved results.

```sh
set -eo pipefail
export PYTHONPATH=scripts
here=docs/verification/lw-predictor/origin/chemistry/span/native/collapse/thermal/dissociation/forces/retry/block/collocation/matched/thermal
(cd "$here" && shasum -a 256 -c archive.sha256)
results=$(mktemp -d)
tar -xf "$here/gas105.tar.xz" -C "$results"
python3 -B test/check_native_gas_exit.py "$q" "$results/gas105" control enforce native | cmp - "$here/results.csv"
```

For new simulations, set `G` to the solver checkout at `204d15a431fc3f8ffcfcfba7ed44514495c27b09`.
Keep the seed untouched and use a separate copy for the solver
variant. The replay requires the archived config and checkpoint
digests and the exact method source hashes before instrumentation.

```sh
out=$(mktemp -d)
cp -R "$q/seed" "$out/seed"
cp "$q/original.sha256" "$out/"
cp -R "$root/matched/z71/source" "$out/seed/source"
j=(julia --startup-file=no --compiled-modules=existing --project="$M" -t1)
"${j[@]}" test/native_gas_exit.jl "$out/seed" "$LIT" "$out/control"
"${j[@]}" test/native_gas_exit.jl --enforce "$out/seed" "$LIT" "$out/enforce"
mkdir "$out/variant"
cp "$q/original.sha256" "$out/variant/"
cp -R "$out/seed" "$out/variant/seed"
cp "$G/src/solver/H2Coupling.jl" "$out/variant/seed/source/src/solver/"
julia --startup-file=no --compiled-modules=existing --project="$G" -t1 test/native_lw_ledger.jl "$out/variant/seed" "$LIT" "$out/native"
python3 -B test/check_native_gas_exit.py "$q" "$out" control enforce native | cmp - "$here/results.csv"
```
