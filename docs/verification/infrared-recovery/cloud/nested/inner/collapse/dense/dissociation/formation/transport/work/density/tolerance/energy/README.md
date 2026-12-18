# Does more accurate gas storage improve the formation step?

**Yes, when combined with more accurate isotope transport.** In four
steps near the emergence of a dense core, the paired treatment
reduced the sum of absolute energy discrepancies by a factor of 31.8
after an independent gas storage check. Splitting the energy alone
reduced that sum by only 5%. The [preceding single-step comparison](../README.md)
had localized most of the thermal imbalance to the cold exterior.

[Summary](summary.csv) · [Step budgets](steps.csv.xz) ·
[Final profiles compared](profiles.csv) · [EOS derivative tests](derivatives.csv)

## Results over 8,435.507103 s

All energies below are in erg. “Wide” uses a higher-precision
reevaluation of the gas storage difference on the accepted states.
The absolute columns sum magnitudes across steps before cancellation.

| Calculation | Signed wide error | Absolute wide error | Absolute reported error in original convention | Absolute exterior temperature rows |
|---|---:|---:|---:|---:|
| Archived control | +8.02 × 10³³ | 6.64 × 10³⁴ | 7.03 × 10³⁴ | 2.91 × 10³⁵ |
| Split gas energy | +6.30 × 10³⁴ | 6.30 × 10³⁴ | 6.28 × 10³⁴ | 1.32 × 10³⁵ |
| Split energy and factored isotopes | +4.38 × 10³² | 2.08 × 10³³ | 6.73 × 10³² | 2.40 × 10³³ |

On the same control trajectory, changing only how the EOS reports the
specific energy reduced the absolute correction to the storage
increments from 1.18 × 10³⁵ to 1.30 × 10³³ erg. That improvement
alone does little for the wider error in a coupled solve. The first
two trajectories each have about 1.06 × 10³⁵ erg of absolute isotope
sensitivity, despite peak nuclear abundance changes below 8 × 10⁻¹⁶
mol/g. With both changes the sensitivity falls to 3.43 × 10²⁶ erg.
This comparison measures the benefit of factoring isotope transport
with the split energy formulation. It does not isolate the effect of
factoring isotopes alone.

The paired final temperature differs from the control by at most
1.13 × 10⁻¹⁰ K. The largest absolute difference in molecular level
populations is 4.01 × 10⁻¹⁴. The largest density difference including
the low word is 2.36 × 10⁻¹⁷ g cm⁻³. These small differences over
four steps cannot establish long-term agreement.

**Local radiation remains a concern.** The largest gross sum of
absolute radiation energy residuals divided by the shell's stored
radiation energy was 0.684, 1.443 and 1.321 respectively. Each peak
occurred in shell 15 with group 2 dominant. Tight global conservation
can coexist with substantial local uncertainty in the radiation field.

Each case took 48 Newton iterations, 21 H₂ transfers and no rejections.
GMRES iterations were 211, 199 and 197. On this laptop with one Julia
thread, median advance times after the first step were 20.49, 19.50
and 20.09 seconds. Peak process RSS including compilation was 2.83,
3.54 and 3.76 GB respectively. The trials compile instrumented
methods in separate processes. These three-step timing samples
cannot establish a speedup.

Keep the treatment experimental. The next tests should check the
group 2 residual against emission and absorption separately and test
the combined formulation with appreciable nuclear burning, including
nonuniform isotopes, before any change to the live lineage.

## What changed

All three offline calculations start at Run 100 checkpoint 623 and
end at the two-part clock of 627. They retain the same grid, physical
modules, inputs, tolerances and timestep controller. The control
must reproduce all four archived endpoints exactly. The two trials
use their own adaptive steps with a cap at the common endpoint. No
intermediate state is replaced or adjusted.

For this Newtonian calculation write the specific energy as
`e = (e − C) + C`, with the constant `C = −χ_H X_primordial / m_H`.
The split evaluates thermal terms before restoring changes of binding
energy with abundances. Subtracting a variable neutral-atom reference
alone would incorrectly change the energy response to nuclear reactions.
The experiment uses the [prior constant offset implementation](../../../../../../../../../../../../../../../test/fixed_reference.jl)
and restores the original energy in the radiation weights of the
timestep estimator. For this trial the gas equation also includes
`C R_mass` even during Newton iterations, when the mass residual can
be nonzero. This restores the original equation in exact arithmetic.
The independent ledger still reports the shifted gas energy, so add
`C (ΔM − Ṁ_in Δt)` to its imbalance before comparing conventions.

The paired trial additionally writes the conservative isotope equation
in differences from its old abundance. For a passive species with old
abundance Y₀, advect `Y − Y₀` and retain `Y₀ R_mass`. Form the
TR-BDF2 history in differences and evaluate incoming abundances with
the same expression. Mixing, reaction rates, face reconstruction and
the projection policy are unchanged. This tests the arithmetic used in
the [earlier Run 99 study](../../../../../../../../../../../transfer/precision/ledger/storage/README.md) in a different part of the collapse.

## Independent checks

Recompute the gas energy with 128-bit and 192-bit arithmetic at every
endpoint. Retain the original atomic population and metal calculations,
binary64 shell volumes and both density words in the shell mass.
In each convention form the correction `D = Σ m (e_wide − e_solver)`.
Add the change in D to the corresponding step imbalance after accounting
for boundary inflow. Recompute the full unshifted energy ledger on all
trajectories with the observed escaping H₂ energy and reconstructed
radiation pressure work at both stages. Both routes to the wider
imbalance must agree within summation roundoff. This tests gas storage.
It does not certify the remaining fluxes or the time integration.

The isotope sensitivity holds the other thermodynamic inputs and
atomic excitation fixed and replaces the nuclear abundances by their
initial values in each shell in the diagnostic only. It includes any
real changes in those abundances. No such contribution is subtracted
from the conservation error. The exterior diagnostic uses the accepted
temperature rows of shells 90–101, integrated with the TR-BDF2 weights.
All those rows have separate radiation equations.

The 128-bit and 192-bit gas storage corrections agreed at the
precision saved in the tables. At all 505 control shells and times
the two EOS evaluations agreed exactly on pressure, sound speed and
their automatic derivatives with respect to eight local multiplicative
factors. These scale density, temperature, proton and deuteron nuclear
abundances, and H⁺, H₂, D⁺ and HD chemical fractions separately.
The columns and radiation field stay fixed. The maximum difference
in restored specific energy was 0.00509 erg/g. The energy derivatives
differed by at most 0.00586 erg/g per unit multiplier, or 6.01 × 10⁻¹⁶
of |C|. The latter scale describes absolute roundoff and does not
guarantee small relative error in very weak derivatives.

## Reproduction

The compact check uses Python 3.12, XZ and the verification checkout.
The step table includes both independent ledger evaluations. The
summary reports the sum of absolute wider errors relative to a common
scale, the sum of |ΔE| + |boundary work| + |net sources| over control
steps. The thermal rows use erg after time integration. Profile indices
are one-based in h5dump order. The density and radiation energy
comparisons include low words.

```bash
export PYTHONPATH=test:scripts
study=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/transport/work/density/tolerance/energy
(cd "$study" && shasum -a 256 -c checksums.sha256)
data=$(mktemp -d)
xz -dc "$study/steps.csv.xz" > "$data/steps.csv"
python3 -B test/check_formation_split.py "$data/steps.csv" "$data/summary.csv"
cmp "$study/summary.csv" "$data/summary.csv"
```

To repeat the coupled experiment, follow the [density setup](../../README.md#reproduce)
through the manifest comparison. Use the same Julia 1.12.6 environment
at solver H, its table path `LIT`, the one-thread settings, the
reconstructed `u` and the compact check's `study` and `data`.
The new input archive adds only checkpoints 625–627. The tests
also require h5dump. Each numerical substitution is process-local.
Keep these checkpoint files outside the managed simulation directories.

```bash
tar -xJf "$study/inputs.tar.xz" -C "$u"
work=$(mktemp -d)
for mode in control split paired; do
  julia --project="$H" --startup-file=no --compiled-modules=existing -t1 -O1 test/formation_split.jl "$LIT" "$u/cloud101" "$work/$mode"
done
julia --project="$H" --startup-file=no --compiled-modules=existing -t1 -O0 test/measure_formation_split.jl "$LIT" "$u/cloud101" "$work" "$work/probes" control split paired
python3 -B test/check_formation_split.py "$u/cloud101" "$work" "$work/probes" "$work/results" control split paired
julia --project="$H" --startup-file=no --compiled-modules=existing -t1 -O0 test/check_split_derivatives.jl "$LIT" "$u/cloud101" "$work/derivatives.csv"
python3 -B -m unittest test_formation_split test_formation_tolerance test_formation_density test_cloud_isotopes test_cloud_storage
julia --project="$H" --startup-file=no --compiled-modules=existing -t1 -O0 test/test_factored_isotope.jl
cmp "$data/steps.csv" "$work/results/steps.csv"
for f in profiles summary; do cmp "$study/$f.csv" "$work/results/$f.csv"; done
cmp "$study/derivatives.csv" "$work/derivatives.csv"
```
