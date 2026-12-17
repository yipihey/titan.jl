# Why the cold LW profiles disagree

[Stage comparisons](stages.csv) · [Rows and shell corrections](stages.tar.xz) · [Input checkpoints](../cold77/README.md)

Repeat the [cold step 77 experiment](../cold77/README.md) with one, two,
four and eight equal steps. Capture both converged TR-BDF2 stages including
the held line transfer and old state. The four replays reproduce all saved
HDF5 checkpoints exactly. After all physical steps finish, re-evaluate
each residual on a copy and verify equality with the saved rows before
changing anything. Solve only the LW energy and flux equations, with the
full angular derivative. Matter, all other groups, the preceding stage
and the step history stay fixed. No correction enters the calculation.

## Comparison at the common clock

Each difference is the largest absolute shell energy difference divided
by the peak in the finer profile for that comparison. Both endpoints
receive the independent solve in the last column.

| Equal steps | Saved | After endpoint solve |
| --- | ---: | ---: |
| 1 vs 2 | 35.80% | 0.0670% |
| 2 vs 4 | 10.00% | 0.0170% |
| 4 vs 8 | 43.78% | 0.00463% |

The endpoint equations account for most of the discrepancy at this
clock. The first three final endpoints each took five extra restricted
updates. The last endpoint on the finest subdivision already passed.
Across all resolved endpoint probes the gas temperature row showed
no change at recorded precision. Multiplying the largest change in
the unshielded forward rate by the full step duration gave at most
1.20e-8 per resolved endpoint. These are frozen-state sensitivities.
They cannot exclude a transient pulse, bound accumulated error or
certify the coupled radiation history.

## What failed

Of 15 first stages, 14 would give nonpositive energy in at least one
shell on a full Newton update. On the single coarse step the update
would fail in 28 shells. Even with eight subdivisions the initial
update would fail in 27 shells on the first substep. This tests one
direction only. It does not prove that a positive root is impossible.
The diagnostic stops before applying such an update. The accepted
profiles had positive energy and passed the necessary thin-face flux
bound at all 100 interior faces. That bound alone does not certify the
flux equation.

Of 15 second stages, 14 passed the restricted check. Substep two of
eight still needed a scaled correction of 1.47e-6 after eight extra
updates. The eight-update budget follows the existing offline block
test and limits diagnostic work. It has no effect on physical timesteps.
The check uses the native 1e-6 Newton tolerance for the maximum
row-scaled residual, scaled correction and thin-face flux discrepancy,
plus the flux bound. This stricter diagnostic measures the LW field
on its own scale. The production solver downweights faint groups.

## Implications for timestep control

Keep the existing weighted time estimate. For a future early exit,
compare two **positive** LW iterates in every shell at both stages.
Propagate the difference into the H₂ source, gas heating and radiation
force using the stage duration. Include radiation delivered to other
shells. Require the changes to fit inside the remaining chemistry,
energy and momentum error budgets. Check the full coupled residual,
flux bounds and conservation independently. Revert to the full solve
when any bound is unavailable or exceeded. An observed update alone
cannot bound the remaining error. This is a proposed criterion, with
no change to production tolerances. The [hot gas response](../README.md)
rules out using dissociation alone. The [step 151 comparison](../later/README.md)
shows the advantage of improving the linear solve without relaxing
the nonlinear tests.

## Reproduce

Use the [cold experiment](../cold77/README.md) environment and extract
its archive first. The stage archive contains the extra traces only.
The table records the first attempted correction even when infeasible.
The final field and gas changes are blank for unresolved probes.
Exposure uses the full accepted duration at each sample. Do not sum
both stages as a time integral. The before and after columns compare
successive resolutions at the common final time.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
here="$d/stages"
(cd "$here" && shasum -a 256 -c archive.sha256)
tar -xf "$here/stages.tar.xz" -C "$root"
python3 -B test/check_lw_cold.py "$root/cold77/runs" "$root/stages" | cmp - "$here/stages.csv"

work=$(mktemp -d)
julia --startup-file=no -t1 --compiled-modules=existing --project="$W" \
    test/probe_lw_cold.jl "$root/cold77/control77" "$LIT" "$work/runs"
for f in "$work/runs"/*/ck/*.h5; do
    h5diff -q "$f" "$root/cold77/runs/${f#$work/runs/}"
done
python3 -B test/check_lw_cold.py "$root/cold77/runs" "$work/runs" | cmp - "$here/stages.csv"
```
