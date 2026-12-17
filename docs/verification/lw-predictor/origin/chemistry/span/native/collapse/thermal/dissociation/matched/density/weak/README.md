# Can weak LW updates finish sooner?

[Step 109 replays](weak.tar.xz) · [Weighted test differences](weak.csv) · [Local guard differences](physical.csv)

This is a sensitivity experiment at fixed physical duration from the
[Run 88 checkpoint](../retry/README.md). The control matched the original
checkpoint, budgets, H₂ transfer records and solver decisions. Both
experiments keep evolving all radiation groups, H₂ and the gas.

## What the tests change

The first test changes the Newton stopping condition on ordinary updates
only. It allows a larger update only when every other component meets
the native 1e-6 criterion and the group's weighted energy and flux
corrections are within 0.005. This uses the existing time tolerance
as an exploratory upper limit on the correction. It does not estimate
the solution error.

All weighted residuals including LW must be at most 1e-6. The maximum
instantaneous unshielded forward dissociation rate times the stage
duration must also be at most 1e-6. This veto compares the largest
direct fractional exposure with the Newton tolerance even before
shielding. It cannot bound an earlier or later pulse. Re-evaluate
the held-field gas energy equation and require its absolute residual
times stage duration divided by shell mass times sound speed squared
to meet the H₂ coupling tolerance of 1e-6 in every shell. Keep the
original convection, IR, H₂ refresh and time error checks.

The second test also requires the actual change in every shell's
LW energy divided by its pre-update value to be at most 0.005 for
an early exit. A newly populated shell cannot pass this extra check.
The normal solver can always accept under its original criteria.

## Results

The original took 29 Newton corrections and 820 GMRES iterations.
The weighted test took 12 and 159. There were five H₂ transfers
in each case. All four early returns passed the gas test, with the
largest ratio 1.97e-11. The maximum temperature difference was
0.002074 K or less and the maximum absolute molecular fraction
difference was 6.74e-10. The absolute global energy imbalance
divided by the magnitude of the boundary flux work changed from
1.22e-6 to 1.19e-10. A smaller imbalance alone cannot validate this
solution.

The weighted test raised the peak LW energy density from 4.69e-23
to 9.39e-22 erg cm⁻³ and moved it from shell 5 to shell 21. In
NewtonScaling.jl the denominator for the energy update is at least
1e-10 times the total radiation energy. This protects the solve from
empty groups but allows very large relative changes in a faint band.
The unshielded rate times the full timestep at the final state rose
from 2.96e-10 to 5.91e-9. These are endpoint estimates only.

The CSV files compare every shell, face, chemical species, nuclear
abundance, level population and both infrared ray directions, including
the low parts of the infrared field. The flux diagnostic divides the
signed LW flux by c times the upstream shell energy, using the sign
of the stored flux to select the donor. This follows the scale of
the thin transport equation and is only a diagnostic where the flux
constraint is blended with diffusion. Using the arithmetic mean of
neighboring energies from the Newton weights instead would give 1.152
at face 100 even in the original. The donor ratio there is 0.947.

The local guard allowed no early exits. It reproduced every checkpoint
value, took all 820 GMRES iterations and reveals why a uniform relative
test fails. Even the last ordinary update in each of the two longer
Newton solves changed a shell's LW energy by 5.58% and 5.93% respectively.
The largest fractional change anywhere on this ordinary trajectory was
7.72e11 when a nearly empty shell refilled. Correction sizes are not
estimates of error against an exact transfer solution.

## Recommendation

Do not promote either relaxation. Investigate an absolute error budget
for the transported field in addition to the material effects in the
[parent study](../README.md). Account for the propagation of incoming
radiation, absorption and momentum, including pulses on the dark side
of a front. Require the cumulative exposure uncertainty to stay within
the remaining chemistry budget. Recover full accuracy before the band
can affect the gas. A test of this approach needs repeated timesteps
and an independently converged reference through onset. For now the
earlier retry experiment offers a way to save work while keeping
the convergence criteria.

## Repeat

Follow the [retry setup](../retry/README.md) through the source copy.
Use its variables d, root, r, M, LIT, j and PYTHONPATH. The pair runs
the control first, so comparing their times directly would include
different compilation costs. All scripts run with one numerical thread.

```bash
here="$d/weak"
(cd "$here" && shasum -a 256 -c archive.sha256)
tar -xf "$here/weak.tar.xz" -C "$root"
for mode in weak physical; do
    python3 -B test/check_weak_update.py "$r/suite" "$root/weak/pair109" "$mode" | cmp - "$here/$mode.csv"
done

pair="$(mktemp -d)/pair109"
"${j[@]}" test/native_weak_update.jl "$r/suite" "$LIT" "$pair" 109
"${j[@]}" test/native_weak_update.jl --physical "$r/suite" "$LIT" "$pair" 109
for mode in weak physical; do
    python3 -B test/check_weak_update.py "$r/suite" "$pair" "$mode" | cmp - "$here/$mode.csv"
done
```
