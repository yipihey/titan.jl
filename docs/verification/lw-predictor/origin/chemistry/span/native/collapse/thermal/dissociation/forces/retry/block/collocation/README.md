# Positive LW midpoint and a two-moment predictor

[Cloud trajectories](work.csv) · [Stage checks](method.csv) · [Frozen responses](effects.csv) · [Experiment data](collocation.tar.xz)

The [independent Run 84 replay](matched/README.md) exposed an
accepted gas energy error despite passing the LW checks. Keep
these methods experimental.

The [previous experiment](../README.md) found negative intermediate
energies on the rejected proposal at Run 76 step 134. Keep the original
TR-BDF2 step and solve for the radiation seen by the gas. This is an
offline test. The archives are for analysis only. A production restart
would require versioning the new stage convention in the run metadata.

## What changes

In the first stage let t be its duration, V the fixed shell volume and
E₀ the initial LW energy density. Use the midpoint M as the interior
unknown. The radiation seen by the gas and angular sweep is M. Storage
becomes 2 V (M − E₀)/t. The signed extrapolate X = 2 M − E₀ enters the
second stage only through the conserved history V [X + B (X − E₀)],
where B is Titan's BDF coefficient. Neither the angular transfer nor
the material response receives a negative radiation energy. The
outermost shell retains the original endpoint variable for the
surface condition. Face fluxes keep their native time convention.

- Keep X in the estimator with the original offset and reject if the
  logarithm would be undefined. Also retain the original acoustic
  check on the signed extrapolate. Four extrapolates are negative in
  the first stage. In the full step the largest corresponding energy
  test is 8.94 × 10⁻¹⁹ of the local acoustic energy. The collocation
  energy and every accepted physical endpoint are positive. There is
  no positivity claim for a reconstructed time history between them.
- Initialize the LW moments with the existing ray sweep. For interior
  faces convert its mean flux to the original endpoint coordinate.
  Solve the restricted LW block with frozen material and the angular
  derivative from the parent study. Only use those values to start
  ordinary coupled Newton. Recompute the full H₂ field and check both
  stages as usual. No solver tolerance changed.
- At a frozen positive trial from the first failed step, the original
  and modified operators have identical radiation samples and identical
  rows outside LW energy. The maximum difference in the energy equations
  multiplied by stage duration, in units of the larger old or new shell
  energy, is 7.13 × 10⁻¹⁶. The maximum corresponding BDF history difference
  is 5.86 × 10⁻¹⁶. This checks one material state and its stored energy.
  It does not establish equivalence for illuminated gas where the endpoint
  EOS or a boundary condition can depend on the radiation variable.

## Equal time comparison

Start at step 133. The original control follows accepted steps 134–142
and continues unmodified in two nearly equal durations to match both
clock words. A single Float64 duration cannot span that remaining
interval exactly. Steps 143 and 144 in this replay are separate from
the later steps with those numbers in Run 76. All paths cover
435,311,632.0822721 s. The additional LW matrix count includes the
final diagnostic at each stage.

| Path | Steps | Rejections | GMRES | H₂ transfers | LW matrices | Max absolute change in molecular fraction vs original |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Original | 11 | 5 | 17118 | 41 | 0 | 0 |
| Full | 1 | 0 | 1015 | 5 | 10 | 1.30 × 10⁻⁸ |
| Half | 2 | 0 | 2224 | 10 | 20 | 2.97 × 10⁻⁹ |
| Quarter | 4 | 0 | 2842 | 20 | 40 | 4.57 × 10⁻¹⁰ |

The differences in H₂ fraction between successive refinements were
1.0055 × 10⁻⁸ and 2.5116 × 10⁻⁹. The temperature differences were
1.918 × 10⁻⁵ and 4.792 × 10⁻⁶ K. Both ratios are close to four.
The original and full-step integrated escaping H₂ energies were
2.9870891 and 2.9870932 × 10⁴³ erg respectively. Their signed total
energy imbalances were −6.292 × 10³⁶ and −1.238 × 10³⁴ erg. The
largest difference in LW energy density relative to the original
peak ranges from 0.49% to 0.71% and does not decrease monotonically.
Weak-field gas convergence does not establish spectral accuracy.

With the new coordinate alone and the previous initial guess, the
solver again rejected five proposals and accepted 1/32 of the intended
duration, using 8405 GMRES iterations. Its final diagnostic relative
flux residual was 2.82 × 10⁻⁴. This is a failed control. The predictor
is important. The experiment does not isolate how much improvement
would come from a predictor in the original variable.

Recorded step times totaled 1483 s for the original and 144, 199 and
248 s for one, two and four parts. Compilation, resource sharing and
pauses affected these times. The full solve required 5.93% of the original
GMRES iterations here. This ratio excludes the added dense LW matrices
and gives no direct runtime estimate. Dense storage grows quadratically in
shell count. Validate cost across longer, independent windows before
considering a production option.

## Coupling to gas

Repeat the full step and require exact agreement in the stage probes and
final state, clock and controller. On independent copies of the two
converged stages, apply the next restricted LW energy and flux correction
and re-evaluate the entire system, including all six species. Hold the
gas state and H₂ transfer field fixed. Undo any combined thermal rows
before differencing. Weight each stage by its contribution to the
full-step quadrature.

- The sum of maximum absolute unshielded dissociation exposures from
  the corrections is 1.47 × 10⁻¹². The raw changes in the species and
  thermal rows vanish at Float64 precision. Exact zeros in this
  subtraction cannot exclude effects below roundoff.
- The momentum response is below 1.72 × 10⁻³¹ per stage in units of
  dual mass times the smaller neighboring sound speed. The energy
  unit is shell mass times sound speed squared. The species unit is
  shell mass. The momentum index denotes the face at the left of the
  named shell, excluding the fixed wall.
- As a sensitivity control, add isotropic energy to give exactly one
  unshielded dissociation exposure at each stage separately. The
  absolute change in the H₂ row is 1.03 × 10⁻⁴ and the largest change
  in any species is 1.29 × 10⁻⁴ (HD), both in shell 100. These are
  local responses to a manufactured perturbation. No bright
  trajectory was evolved. The unchanged flux does not test a
  strongly directed force.

The next correction estimates a change at fixed gas. It cannot bound the full error.
Compare unshielded exposure and the induced changes in all gas equations
with their accuracy budgets. Include the exposure test even when
subtraction in the coupled equations loses precision. Require stronger
LW convergence when these tests are significant and test the transition
against resolved illumination histories before enabling any switch.
Keep the original positivity, transfer and global convergence checks.

## Verification

Follow the [parent instructions](../README.md) for the input archive
and original solver environment. Use the same Python and Julia versions.
The variable `d` points to the extracted `issue134` directory.

```sh
set -eo pipefail
export PYTHONPATH=scripts
here=docs/verification/lw-predictor/origin/chemistry/span/native/collapse/thermal/dissociation/forces/retry/block/collocation
(cd "$here" && shasum -a 256 -c archive.sha256)
tmp=$(mktemp -d)
tar -xf "$here/collocation.tar.xz" -C "$tmp"
q="$tmp/collocation"
(cd "$q/original" && shasum -a 256 -c ../reference.sha256)
python3 -B test/check_native_lw_collocation.py "$d/seed" "$q" 1 2 4 | cmp - "$here/method.csv"
python3 -B test/check_native_lw_reference.py "$q" "$d/seed" | cmp - "$here/work.csv"
python3 -B test/check_native_lw_effects.py "$q" | cmp - "$here/effects.csv"
```

For new calculations keep `j`, `LIT`, and the parent scratch file
from running `native_lw_block.jl`. Each command uses one Julia
process. The check of the control without a predictor is expected
to exit unsuccessfully after accepting a shortened step. Its two-stage
assertion catches the extra attempts. The final checkpoint at step 160
in the original directory serves only to validate the archived runtime
and configuration. The reference calculation starts from step 142.

```sh
out=$(mktemp -d)
cp -R "$q/original" "$out/original"
cp "$q/reference.sha256" "$out/"
"${j[@]}" test/native_lw_original.jl "$LIT" "$out/original" "$out/reference.sha256" "$out/reference"
"${j[@]}" test/native_lw_equations.jl "$d/seed" "$LIT" "$repeat/check/scratch.jls" "$out/equations"
for n in 1 2 4; do
    "${j[@]}" test/native_lw_collocation.jl "$d/seed" "$LIT" "$out/tr$n" "$n"
done
if "${j[@]}" test/native_lw_previous.jl "$d/seed" "$LIT" "$out/prev1" 1 \
    > "$out/previous.log" 2>&1; then exit 1; fi
grep -F 'AssertionError: solve_id[] == 2n' "$out/previous.log"
"${j[@]}" test/native_lw_effects.jl "$d/seed" "$LIT" "$out/response"
python3 -B test/check_native_lw_collocation.py "$d/seed" "$out" 1 2 4 | cmp - "$here/method.csv"
python3 -B test/check_native_lw_reference.py "$out" "$d/seed" | cmp - "$here/work.csv"
python3 -B test/check_native_lw_effects.py "$out" | cmp - "$here/effects.csv"
```
