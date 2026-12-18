# Retaining the density increment in Run 98

[Mass and energy](energy.csv) · [Work](work.csv) · [Profiles](profiles.csv) ·
[Per-shell residuals](zones.csv) · [Energy reference](reference.csv) ·
[Resource measurements](costs.csv) · [Inputs and outputs](replays.tar.xz)

The [two later retries](retries.md) isolate the effect on work
and check a further correction before the H₂ field is refreshed.
The [time refinement](retries.md#resolving-the-initial-flux-change)
compares five step sizes at the same physical clocks.
The [gas energy and isotope study](inventory/README.md) recomputes
storage at higher precision and checks the composition used for H₂ transfer.

## Result

Carrying one extra density word preserves the mass added to the cloud on
short timesteps. In the four-step test it reduces the magnitude of the
global mass discrepancy by a factor of 1.44e10. The corresponding change
in gas temperature stays below 2.23e−10 K. The solver needs three more
linear iterations. A change in mass precision alone cannot explain the
large iteration counts, and the energy discrepancy still grows with
subdivision. This is an isolated replay at early protostar formation.

Use the same 368.59643787184564 s interval from the [envelope
audit](../README.md). Fit 1, 2 or 4 steps to the identical two-part
endpoint. All runs keep the original tolerances, radiation groups,
H₂ transfer and other physics. The starting state is the compensated
continuum trial derived from Run 98 step 706. In the tables `late`
denotes that arithmetic and `both` also uses the process-local
isotope and energy-reference experiments. Within either pair only
`hydro.compensated_density` changes. Each of the 14 control endpoints
matches the archived HDF5 data, solver sequence and radiation records.

| Steps | Original mass gap (g) | New mass gap (g) | Original gross energy gap (erg) | New gross energy gap (erg) | GMRES iterations |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | +7.048e20 | +2.201e12 | 3.521e34 | 2.580e34 | 32 → 32 |
| 2 | −9.326e20 | +1.961e11 | 1.194e35 | 7.082e34 | 58 → 58 |
| 4 | +2.573e21 | −1.782e11 | 1.362e35 | 8.364e34 | 120 → 123 |

These are the `late` comparisons. Mass gap is signed storage minus
inflow. The independent calculation uses rational differences of
the saved density words with the same binary64 shell volumes. The
total mass arriving is 1.1687e25 g. Gross energy gap sums absolute
whole-step imbalances after cancellation between shells and equations.
All pairs required 6, 11 and 21 H₂ transfers respectively with no retries.

In the four-step control each increment in shell 100 leaves approximately
+6.078e20 g unaccounted for by the face fluxes, or 0.660 density
spacings. The same sign repeats. Across the outer ten shells, the sum of
absolute cell and step mass errors falls from 6.770e21 g to 4.501e9 g.
Using only the high words on the revised final state would suggest
a global discrepancy of +2.901e20 g. The retained low words carry
−2.901e20 g. This is why low words must survive checkpointing and
must be included when comparing solutions.

## Remaining limitations

The outer ten shells still have a sum of absolute integrated gas
residuals of 3.319e35 erg, only 5.7% below the control. A rounded
specific energy times a large shell mass can overwhelm small thermal
increments. The `both` experiment reduces this figure to 3.257e33 erg.
Its four-step gross whole-step error in the shifted convention is
1.368e33 erg. Re-evaluating the original EOS at the very same endpoints
gives 4.502e34 erg gross. The [reference probe](reference.csv) separates
the constant mass term from the difference in rounded specific energies.
These uncertainties preclude treating the shifted ledger as a reliable
measure of physical accuracy.

In the four-step `late` pair the peak absolute H₂ abundance difference
is 6.22e−15 and the peak IR flux difference is 4.18e−6 erg cm⁻² s⁻¹
or less. This is much smaller than the [inner flux sensitivity to
timestep](../../grid.md). Neither energy convergence nor adequate
time resolution follows from mass closure.

## Restart and cost

The new v2.4 checkpoint stores one additional Float64 per shell
(808 bytes before HDF5 overhead here). A new Julia process loaded the
second quarter checkpoint and recomputed the two remaining steps.
Both states and the radiation budgets match exactly. The solver rows
also match after accounting for relative goal numbers and one fewer
H₂ cache hit on the first step. The new process executes one extra
transfer because the workspace starts empty. The first verifier
assumed unchanged cache counters and failed on these two entries.
A second run checks the specific counter changes along with exact
checkpoint comparisons.

Each solve used one CPU thread, concurrent with other jobs.
Compilation of the package image took 908 s. The first ordinary
control step spent 77.75 of 102.07 s compiling additional methods.
The four subsequent trial quarters took 90.43 s in total, with
273–324 MB allocated per step. These are cumulative allocations.
Peak process RSS was 3.22 GB including compilation. The cost comparison
is sensitive to compiler state and concurrent load.

## Reproduce the analysis

The solver checkout at `dba3c264` passed the
[focused density tests](tests/focus.log), [workflow](tests/workflow.log),
[solver](tests/solver.log), [production](tests/production.log),
[smoke](tests/smoke.log), [H₂](tests/h2.log) and
[transient IR](tests/ir.log) checks. The [Eulerian test](tests/eulerian.log)
advanced 12 zones for two steps. The complete test suite was not run.
Most existing tests exercise the default arithmetic. The focused
and matched tests explicitly enable the new setting.

```bash
# From the solver checkout with the thread limits below
for tier in workflow production solver smoke h2; do bin/titan test "$tier"; done
julia --project=. --startup-file=no --compiled-modules=existing -t1 test/test_density_storage.jl
julia --project=. --startup-file=no --compiled-modules=existing -O0 -t1 test/test_transient_ir.jl
out=$(mktemp -d)
bin/titan run eulerian --out "$out/test" --nz 12 --steps 2
bin/titan status "$out/test"
```

Use verification scripts at `b10b2b81`, Bash, Python 3.12.7 and HDF5 tools.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/infrared-recovery/cloud/transfer/precision
l="$p/ledger/density"
w=$(mktemp -d)
u=$(mktemp -d)
(cd "$p" && shasum -a 256 -c inputs.sha256)
(cd "$p/ledger" && shasum -a 256 -c inputs.sha256)
(cd "$l" && shasum -a 256 -c inputs.sha256)
tar -xJf "$p/controls.tar.xz" -C "$w" cloud
tar -xJf "$p/replays.tar.xz" -C "$w" late
tar -xJf "$p/ledger/stages.tar.xz" -C "$w"
tar -xJf "$l/replays.tar.xz" -C "$u"
python3 -B test/check_hot_density.py "$w" "$u" "$u/check"
for key in profiles work energy zones reference costs; do cmp "$u/check/$key.csv" "$l/$key.csv"; done
python3 -B -m unittest test_cloud_states test_hot_ledger test_cloud_radiation test_refined_balance
```

For numerical reproduction use Julia 1.12.6, the same verified H₂ and
CIA tables at LIT and solver D at `dba3c264a4d4c0e5c55654fb2b81c0bcdd3013af`.
Keep the same package image for all runs. These tests write to fresh
directories. Midpoint dumps have no valid restart clock. All trials,
including the altered energy convention, are excluded from continuation
of the original managed runs.

```bash
export JULIA_NUM_THREADS=1 JULIA_CPU_THREADS=1 JULIA_NUM_GC_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
julia --project="$D" --startup-file=no -t1 -e 'using Titan'
jl=(julia --project="$D" --startup-file=no --compiled-modules=existing -t1)
run=$(mktemp -d)
for mode in late both; do
    f="$run/$mode"
    "${jl[@]}" test/hot_density.jl "$mode" "$LIT" "$w" "$f"
    opt=()
    if [[ "$mode" == both ]]; then opt=(--both); fi
    "${jl[@]}" test/hot_ledger.jl "${opt[@]}" "$LIT" "$w/cloud" "$f/initial.h5" "$f/trial" "$f/trial" "$f/budget" 1 2 4
done
f="$run/both"
"${jl[@]}" test/check_hot_reference.jl "$LIT" "$w/cloud" "$f/initial.h5" "$f" "$f/reference.csv"
"${jl[@]}" test/check_density_restart.jl "$LIT" "$w/cloud" "$run/late/trial" "$run/repeat"
python3 -B test/check_hot_density.py "$w" "$run" "$run/check"
for key in profiles work energy zones reference; do cmp "$run/check/$key.csv" "$l/$key.csv"; done
```
