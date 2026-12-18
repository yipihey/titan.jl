# Why does the group 2 line term jump on a small energy correction?

The [coupled solver experiment](solver/README.md) tests the direct
atomic slope on three schedules without changing the line powers.

At shell 18 of the [second-correction replay](../README.md) hydrogen
n = 3 → 2 lines account for 83% of the intermediate jump and 74% of
the endpoint jump. Both stages change the represented group energy by
one floating-point spacing. The actual intermediate change, including
the stored remainders, is only 0.337 spacings. This is a laboratory
test of a numerical formulation on a saved solution. The live solver
and its acceptance checks are unchanged.

[Changes](change.csv) · [Neighboring energies](neighbors.csv) ·
[Derivatives](slopes.csv) · [Stage and line measurements](atomic.tar.xz) ·
[Checksums](inputs.sha256) · [Background at the cloud edge](../../../../background/README.md)

## Paired evaluations

Use the thermal correction from the original proposal at Run 100
step 1143, spanning the managed interval through 1146. The trial is
labelled 1144 because it takes one step. Saving its intermediate state
reproduces the original experimental endpoint under h5diff and the
five stage, exchange, material, radiation and sequence tables byte for
byte. The intermediate file is only for diagnosis. Never resume it.

Reconstruct the material inputs from both stages. Preserve the H₂
field, gas state, columns and all other group energies. Compare the
original mean with the group 2 proposal. Solving the three model atoms
reproduces all 116 archived group 2 line values exactly across the 29
combined shells. In shell 18, sum 316 transitions per evaluation in
production order, including two-photon decays. Atoms 1, 2 and 3 are
H I, He I and He II. Group 2 covers 0.7551–11.2 eV.

| Change in net line cooling (erg cm⁻³ s⁻¹) | Intermediate | Endpoint |
|---|---:|---:|
| Measured | +0.163144 | +0.046680 |
| Hydrogen 3 → 2 subset | +0.134873 | +0.034761 |
| From rounded photon occupations | +0.098621 | +0.099694 |
| From populations | 0 | 0 |
| Remaining product and summation rounding | +0.064523 | −0.053014 |
| Multiplying by 1/kT in both passes | +0.163185 | +0.035720 |
| Compensated products, rounded mean | +0.104782 | +0.105212 |
| Compensated products, both words of mean | +0.035333 | +0.093979 |
| Differentiated response × full energy change | +0.035333 | +0.093979 |

For a single photon, the power is the prefactor times
[nᵤ(1 + o) − nₗ(gᵤ/gₗ)wo] for photon occupation o and occupation
probability factor w. First change o alone and then the populations,
using rational arithmetic on the recorded values. Subtract both
increments from the measured change to isolate the remaining rounding.
The two-photon column includes the full reverse factor. The strongest
intermediate contributor is H I level 6 → 3 at 1.88867 eV. Its
occupation drops by one spacing and its power increases by 0.100112.
Matching the Boltzmann arithmetic in the population and cooling passes
alone fails to recover a smooth derivative.

## Could this improve convergence?

At fixed temperature and composition, differentiate the full three-atom
response with respect to the stage mean E₂. A centred finite difference
with fractional perturbation 2⁻¹⁶ agrees to within 5 × 10⁻¹¹ relative
in both stages. Across 32 adjacent binary64 intervals in each stage,
two differences have the opposite sign to this derivative.

In the local experiment carry the mean and the subsequent products
and subtraction in two words using Julia's TwicePrecision. Keep the
original populations, normalization, exponential factors and prefactor.
For both the rounded and full means, all 2,528 individual powers match
the rounded rational result for these same inputs. This test excludes
errors in the inputs themselves. Sum the differences of those powers
with accurate summation. The response on the full means agrees with
the differentiated prediction within 4.6 parts per million. That
prediction includes the smooth population response. The two sampled
binary64 states have identical contributing populations.

The line contribution to the correction slope, −θ V ∂Λ₂/∂E₂, is
21.66% and 21.53% of V/Δt + θ Δm cκ₂. A correction that also accounts
for this derivative is worth testing with the compensated calculation.
The ratio holds for this shell and these inputs only. It excludes
opacity, emissivity and transport derivatives. No coupled iteration
savings or performance gain have been demonstrated here.

## Reproduction

Use the verification checkout with Python 3.12. The archive includes
the intermediate state, inputs, transition powers and derivative scans.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/accretion-cost/ionization/retry/exchange/atomic
w=$(mktemp -d)
(cd "$d" && shasum -a 256 -c inputs.sha256)
for src in "$d/../.." "$d/.."; do
    (cd "$src" && shasum -a 256 -c inputs.sha256)
    tar -xJf "$src/replay.tar.xz" -C "$w"
done
tar -xJf "$d/atomic.tar.xz" -C "$w"
python3 -B test/check_cr_transition.py "$w" "$w/detail/1" "$w/check.csv"
cmp "$w/check.csv" "$d/change.csv"
for f in slopes neighbors; do cmp "$w/lines/$f.csv" "$d/$f.csv"; done
```

Use [solver H and tables LIT](../../README.md#reproduction) with Julia
1.12.6 to repeat the extraction and the line calculations.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1
jl=(julia --project="$H" --startup-file=no --compiled-modules=existing -t1)
"${jl[@]}" test/atomic_stage_inputs.jl "$LIT" "$w/span" "$w/detail/1" "$w/new.csv"
cmp "$w/inputs.csv" "$w/new.csv"
"${jl[@]}" test/atomic_line_response.jl "$w/new.csv" "$w/detail/1" "$w/new-lines"
for f in "$w"/lines/*.csv; do cmp "$f" "$w/new-lines/${f##*/}"; done
```

To repeat the original step from the pinned cloud, continue in the
same Bash session. The experimental closure loads in this process only.

```bash
git show 1be8caa9a34a11dd44d23fdb15086545999ac99d:src/solver/ThermalClosure.jl >"$w/ThermalClosure.jl"
"${jl[@]}" test/precision_defect.jl --save-tr --components --closure "$w/ThermalClosure.jl" \
    --partition "$LIT" "$w/span" "$w/repeated" 1143 1146 1
for f in stage exchange material radiation sequence; do
    cmp "$w/detail/1/$f.csv" "$w/repeated/1/$f.csv"
done
for f in trial tr-only; do
    h5diff -q "$w/detail/1/$f-1144.h5" "$w/repeated/1/$f-1144.h5"
done
```
