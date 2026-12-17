# When can LW accuracy be relaxed?

The [continuous Run 98 trial](../../infrared-recovery/cloud/infall/window/README.md)
reduces linear work in dense collapse while keeping all LW error checks.

The [accretion check](accretion/README.md) measures the LW energy
share and separates the chemical response inside the shielding
fit range from the extrapolated response in the hot core.

The [dense cloud replays](collapse/README.md) directly test reduced
linear solver weights in Run 96. The cost stayed the same.

[Step totals](steps.csv) · [Timestep decisions](estimates.csv) · [Cold field test](cold/hold.csv) · [Hot field test](hot/hold.csv) · [Checkpoints](inputs.tar.xz)

Keep the production tolerances for these states. They already allow
weak radiation to have little influence on timestep selection. A
cheaper initial guess is plausible early in collapse. In the hot core
even a tiny relative error in the Lyman–Werner (LW) field changes
energy exchange appreciably at fixed gas temperature.

## What actually controlled the step?

The sample includes three early time rejections, an ordinary early
step, two hot stage failures and a hot step with 29 Newton updates.
Independent restarts reproduced all seven full endpoint states exactly,
including the controller history. The solver logs also match the replay
error estimates and GMRES totals. The sample is deliberately selective.

| Run and steps | Completed estimates | Largest term | Peak LW term | LW led Newton updates | LW alone exceeded ordinary update tolerance |
|---|---:|---|---:|---:|---:|
| 96 at 37, 39, 40, 73 | 7 | Density | 3.790 × 10⁻¹² | 2 of 51 | 0 |
| 94 at 406, 411 | 2 | IR in shell 32 | 3.797 × 10⁻¹¹ | 44 of 64 | 0 |
| 93 at 543 | 1 | IR in shell 31 | 2.290 × 10⁻¹² | 9 of 36 | 0 |

The acceptance limit is 1.2. The LW term uses the same additive
offset as all other groups, 5% of the endpoint radiation energy summed
over groups, subject to the solver's energy floor. The identical tiny
values on the cold steps reflect the precision of logarithmic differences.
They cannot measure the accuracy of the LW field itself.

At fixed iterates the LW rows also never failed the ordinary final
residual cap alone when the update passed. The counts include 54
updates in two failed stage attempts that never reached a timestep
estimate. Separate rescue, line search, quasi-static, conditioning
and gas energy tests can still cost work. This is a test of the
direct stopping criteria. It gives no timing prediction for changing
the transport solver.

## Physical sensitivity of a cheaper field

For each accepted endpoint hold the gas fixed. Replace group 3 energy
and flux with the previous endpoint (`held`), or multiply both by
1 + 10⁻⁶ (`relative`). The perturbation equals the ordinary Newton
tolerance only as a test scale. Recompute the rate, heating and force.

| Sample | Perturbation | Peak change in forward exposure per molecule | Peak heating change × Δt / cₛ² | Peak impulse change / cₛ |
|---|---|---:|---:|---:|
| Cold | Held | 1.291 × 10⁻¹¹ | 1.121 × 10⁻¹⁶ | 4.190 × 10⁻¹⁸ |
| Cold | Relative | 1.561 × 10⁻¹⁶ | 3.110 × 10⁻²¹ | 3.959 × 10⁻²³ |
| Hot | Held | 4.710 × 10⁻¹¹ | 1.612 × 10⁴ | 1.313 × 10⁻¹³ |
| Hot | Relative | 1.632 × 10⁻¹⁴ | 5.275 | 6.042 × 10⁻¹⁷ |

Peaks can occur at different shells. Heating sums absolute changes
of specific net heating over groups. The acoustic scale is
cₛ² = (5/3) P/ρ. Impulse uses the smaller adjacent sound speed at
interior faces. The large frozen heating response signals stiffness.
The coupled material can relax, so these numbers do not predict actual
temperature errors. All hot cases include 15 shells above the shielding
fit's 10,000 K ceiling. Their small shielded rates rely on extrapolation
and the inclusive outward column. Unshielded exposure in the hot tests
can exceed 10⁸. See the [earlier exchange audit](../protostar/README.md).

The rate check subtracts the two signed net rates and independently
evaluates the forward change from ΔE. Comparing at the scale of net rates
alone failed in the hot core. Rounding in E × n(H₂) occurs before
subtraction from the reverse reaction. For nonnegative rates, the sum
of the two operands is bounded by |net| + 2 forward. The check uses this
bound for both states with the existing 32 machine epsilon allowance.
The largest absolute discrepancy in hot exposure is 2.26 × 10⁻²⁴ or less.
Python separately reconstructs the columns and forward exposure changes.

## A criterion for future trials

Use the previous solution as a predictor where it saves work. Keep
the coupled stage checks. For a stage of duration τ, a bound on the
absolute error δk in the forward dissociation rate gives a frozen
loss error at most x(H₂) τ |δk|. With an abundance allowance b, the
permitted relative rate error is b / (x(H₂) τ k) for positive x and k.
Use the remaining local abundance allowance, including molecules
formed during the stage. Also require heating and impulse errors
integrated over τ to fit the remaining energy and velocity allowances.
Require positivity, transport and energy closure in every case.
Use the full solve whenever any bound is missing or fails. Keep the
reverse reactions and track integrated exposure and escaping flux
through UV onset under refinement. A difference between successive
guesses is only a diagnostic until validated as an error estimate.
No new threshold, physical switch or field approximation was installed.

## Reproduction

Use the verification checkout with Python 3.11+ and HDF5 tools.
The archive contains selected checkpoint pairs, solver rows, configuration,
provenance and the source fragments needed to verify observer hooks.
These are replay inputs only.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/lw-predictor/control
work=$(mktemp -d)
(cd "$p" && shasum -a 256 -c inputs.sha256)
tar -xJf "$p/inputs.tar.xz" -C "$work"
s="$work/lw-limits"
python3 -B -m unittest test_native_cloud_lw test_lw_slice test_lw_dose
python3 -B test/check_lw_limits.py "$s" "$work/check" "$p/cold" "$p/hot"
for f in estimates.csv steps.csv; do cmp "$p/$f" "$work/check/$f"; done
```

To regenerate the traces, set J and X to instantiated Julia 1.12.6
projects at revisions `5cca66b4375fc5eb9ce5d0da346754240602c9fc`
and `6607545c565d626c57a2536a90d3b4e5048c1388` respectively.
Set LIT to the original H₂ and CIA table root.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
replay_lw_sample() {
    local project=$1 name=$2
    shift 2
    local cmd=(julia --startup-file=no -t1 --compiled-modules=existing --project="$project")
    "${cmd[@]}" test/lw_limits.jl "$LIT" "$work/$name" "$@"
    "${cmd[@]}" -O1 test/lw_hold.jl "$LIT" "$work/$name/hold.csv" "$@"
    diff -r "$p/$name" "$work/$name"
}
replay_lw_sample "$X" cold "$s/r96" r96 37 "$s/r96" r96 39 "$s/r96" r96 40 "$s/r96" r96 73
replay_lw_sample "$J" hot "$s/r94" r94 411 "$s/r93" r93 543 "$s/r94" r94 406
```
