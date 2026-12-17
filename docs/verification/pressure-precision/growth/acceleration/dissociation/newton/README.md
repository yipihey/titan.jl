# Why the first hot retry spends 135 linear iterations

[Newton returns](solves.csv) · [Gas test](gas.csv) · [Reproducible archive](newton195.tar.xz)

At step 195 on [Run 93](../hot93/README.md), all 30 Newton calls
converged. The original TR stage exhausted its budget of 25 calls
and 135 GMRES iterations. A retry at half the timestep completed
both stages in five calls and another 70 GMRES iterations. The
production counter reports 14 Newton iterations in those retained
calls. The discarded stage took an additional 29. Both checkpoints
match the original, as do the transfer logs, radiation and conservation
budgets and all solver columns except runtime.

## Which check failed?

Each solve uses a fixed H₂ line field. Before a new transfer,
Titan re-evaluates the energy equation with that same field.
Where the temperature row includes radiation, subtract all six
continuum energy rows from it to recover the gas residual. Multiply
by stage duration and divide by shell mass times sound speed squared
times the Newton tolerance (10⁻⁶). The absolute result must be at
most one in every shell. The table reports the worst shell after
the diagonal radiation correction. Columns temperature and group1
through group6 are signed contributions in these units. The archived
gates.csv includes all 6,060 shell samples before and after.

* The first 25 calls exceed this limit by factors of 8.61–41.55
  before correction. After correction 1–7 shells still fail each
  time. The maximum ratio ranges from 1.279 to 3.371. No new H₂
  transfer occurs within that loop.
* At the shorter duration the first correction still fails, then
  all four remaining corrections pass. All seven field requests
  are accounted for by three initial stage fields and four refreshes.
  Five transfers and two cache hits supply them.
* At the worst shell after each failed original correction the largest
  continuum term is group 4 in 15 cases, group 2 in six and group 1
  in four. The absolute LW contribution is at most 0.00221. Even
  subtracting its magnitude from the gas defect leaves a minimum
  of 1.2785. This is a bound on the accounting at fixed fields.
  Changing the solver could change all the fields.

## Distinguishing cost from the largest residual

Calls 2–25 each start with the largest scaled residual in the LW
energy row (row 10). This accounts for 120 GMRES iterations in the
peak-row tally. The largest such residual is 1.12 × 10⁻¹² rounded up.
There are zero updates for which only LW exceeds 10⁻⁶ in the weighted
step or residual test. The accepted time error is 0.2075 from
chemistry in shell 16, with LW energy contributing 5.26 × 10⁻⁸
to the maximum test. The discarded stage never reaches this test.

The useful next check is whether the residuals arise from cancellation
in the gas and radiation exchange or from an incomplete diagonal
correction. Re-evaluate the stage terms at higher precision and check
the local response to representable changes in each energy. Keep the
gas and transfer checks. This trace alone gives no guarantee that
relaxing the LW solve is safe. The [hot shielding limitation](../hot93/README.md)
also applies.

## Reproduce

Use the [parent setup](../README.md) for J, LIT, work and single-thread
libraries. The original directory is a pinned two-state slice with
the two observed source files, a copy of the solver row and a minimal
status file containing the shell count for the offline replay.
The replay directory is a diagnostic, unsuitable for continuation.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/pressure-precision/growth/acceleration/dissociation/newton
(cd "$d" && shasum -a 256 -c archive.sha256)
tar -xkf "$d/newton195.tar.xz" -C "$work"
a="$work/newton195"
python3 -B -m unittest test_thermal_retry
python3 -B test/check_native_retry_work.py --newton "$a/original" "$a/replay" | cmp - "$d/solves.csv"
python3 -B test/check_thermal_retry.py "$a/original" "$a/replay" | cmp - "$d/gas.csv"
julia --startup-file=no -t1 --compiled-modules=existing --project="$J" \
    test/thermal_retry_trace.jl "$a/original" "$LIT" "$work/fresh" 195
python3 -B test/check_thermal_retry.py "$a/original" "$work/fresh" | cmp - "$d/gas.csv"
for f in corrections residuals returns errors gates; do
    cmp "$a/replay/$f.csv" "$work/fresh/$f.csv"
done
```
