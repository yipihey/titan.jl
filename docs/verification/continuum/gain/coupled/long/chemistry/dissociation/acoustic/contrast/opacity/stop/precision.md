# Resolving energy changes smaller than the spacing of a stored total

The [spectral pilot and face-opacity trial](README.md) lost energy
differences when subtracting Float64 totals. The physical updates
and the recorded step budgets are independent. Changing only the
budget cannot fix the thermal evolution or the simulation clock.

The revised ledger keeps a high and a low Float64 part for extensive
products and for each of the five component sums. Difference each
component before adding the changes. Round once to Float64 for the
step report. Snapshot fields and CSV columns remain Float64. To
avoid a second traversal, accumulate nodal contributions using half
the current and previous shell masses, including both endpoints.
Only the diagnostic reduction changes. Gas thermodynamics, the halo
potential, volumes, stored states, stage fluxes and sources retain
their original precision.

Julia's internal Base.TwicePrecision implements the arithmetic. This
is a compatibility dependency. Recheck the precision and cost tests
on Julia upgrades. These results use Julia 1.12.6 on Apple silicon.
The implementation covers nodal gravity. A shell-weighted gravity
branch requires a separate test of its binding energy.

## Verification

An eight-shell test adds kinetic energy of one eighth of a total
energy spacing at the inner node, an interior node and the outer
node. It uses a forward change in the backward Euler budget and the reverse change in
the TR-BDF2 budget. The original ledger failed all six changes.
All 13 checks now pass, including zero change. The tolerance is 16
machine epsilons times the total spacing, allowing second-order
roundoff in the short sum, far below the injected change.

The independent [shell reduction](README.md#precision-of-the-energy-difference)
keeps 256-bit extensive terms, visiting the two adjacent nodes of each
shell separately. Compare the energy change of every accepted step
with the rounded independent result. For these fixtures the absolute
allowance is one spacing of the reference change plus N ε² times
the larger absolute stored energy, where N counts the group, gas,
kinetic, turbulent and gravitational contributions and two endpoints.
This is a regression scale for these sign-dominated cloud totals.
It is not an error bound on the physical energy equation.

| Cloud | Steps | Previously zero changes recovered | Largest relative difference | Largest fraction of allowance |
|---|---:|---:|---:|---:|
| Pilot | 377 | 33 of 33 | 1.066e−12 | 0.00807 |
| Face opacity | 348 | 30 of 30 | 2.169e−12 | 0.00102 |

The face-opacity count includes four zero differences before the
final uninterrupted sequence of 26. The nonzero remaining imbalances
in the independent reduction still require investigation. Existing
run files retain their original measurements.

The median for a pair of 100-shell energy snapshots at pilot steps
376 and 377 was 12.22 ms and 735,680 bytes allocated on 16cdef1,
then 12.47 ms and 733,376 bytes on this branch. This is a local
21-sample comparison including EOS evaluation, excluding checkpoint
reads and compilation. Other simulations were active. The measurement
cannot establish an end-to-end speed difference.

## Reproduce

Set HERE to this directory, BASE to a separate clean checkout of
16cdef1 and RUN and FACE_RUN to the original managed directories.
Run from the new checkout. Use one Julia thread and one BLAS thread.

```sh
set -e
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
pilot="$HERE/../../../../../.."
trial="$HERE/../../eddy348"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. \
  test/test_ledger_precision.jl
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. \
  test/check_cloud_ledger.jl "$RUN" "$pilot" "$HERE/base/increments.csv"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. \
  test/check_cloud_ledger.jl "$FACE_RUN" "$trial" "$HERE/ledger/increments.csv"
for project in "$BASE" .
do
  julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$project" \
    test/check_cloud_ledger.jl --cost "$RUN" "$pilot" 377
done
```
