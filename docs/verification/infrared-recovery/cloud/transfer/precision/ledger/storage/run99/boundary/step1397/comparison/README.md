# Reducing the cost of the gas energy check in Run 99

Start all comparisons from the [same saved step 1396](../README.md).
At fixed duration, repeating the local continuum correction once
reduced the solver work on step 1397 by **20 Newton iterations and
114 GMRES iterations**. With four subdivisions the first pass sufficed
in every call. Both solvers then produced identical checkpoints at each
of the four times. No tolerance, physical term or angular sampling
changed. These are isolated trials, separate from the running calculation.

[Iteration counts](iterations.csv) · [Field differences](profiles.csv) ·
[IR differences](peak.csv) · [Original timing](original/work.csv) ·
[Second pass timing](candidate/work.csv) · [Archive](trials.tar.xz)

## One interval, two implementations

The comparison uses Julia 1.12.6, one worker and one BLAS thread in
each of two simultaneous processes. The original solver at d8a19c71
reproduces the complete managed endpoint including the step controller.
The candidate at 0db92542 differs under src only in ThermalClosure.jl.
The [second correction](../../correction/README.md) uses the residual
after reevaluating the coupled equations and stays inside the same
total allowance for a relative Newton update. It can still fail.
No accepted state is repaired. A fresh process would have a cold
H₂ cache. Both tests begin with this same cost.

| Subdivisions of 8262.454572 s | Original Newton / GMRES | Candidate Newton / GMRES | Original / candidate gas correction attempts | Transfers in each |
|---:|---:|---:|---:|---:|
| 1 | 34 / 185 | 14 / 71 | 25 / 5 | 6 |
| 2 | 25 / 116 | 21 / 94 | 13 / 9 | 11 |
| 4 | 37 / 153 | 37 / 153 | 16 / 16 | 21 |

One attempt can test more than one correction. On the coarse interval
the [second pass](candidate/corrections.csv) first reduced the gas
error, normalized to its limit, from 2.483 to 0.0854. On another call
it only reached 1.0334. Trying again without IR also failed. That call
returned to the ordinary coupled solve. The timestep error was 0.561015
in both cases. The next proposal increased from 6196.84 to 8428.73 s
because of the smaller iteration count. This test ends before either
proposal is tried. Both half-step trials also replay the last half from
the saved intermediate state with a fresh workspace. The complete final
HDF5 datasets and attributes agree for both restarts.

The observed full-step times were 161.49 and 114.94 s, including 76.01
and 76.39 s of compilation. The two half steps took 64.86 and 58.69 s.
Four quarters took 110.42 and 111.97 s. Peak process RSS including
compilation was 3.29 and 3.27 GB. The warm managed step took 79.89 s.
These observations on a shared machine do not establish a general speedup.

## Refinement of the radiation flux

[Original](original/peak.csv) · [With correction](candidate/peak.csv) ·
[Candidate face values](candidate/flux.csv) · [Candidate profiles](candidate/profiles.csv)

For a single step the largest differences across the grid are
5.01 × 10⁻¹¹ K or less for T and 3.78 × 10⁻¹⁵ or less for the
fraction of H nuclei in H₂. For two versus four subdivisions of the
candidate, these differences are 0.000726 K and 1.26 × 10⁻⁷ respectively.

Compare the time-averaged gas-frame IR flux at each face with the same
TR-BDF2 quadrature used by the [earlier tests](../../correction/README.md).
Normalize the largest absolute difference by the finer profile peak.
Going from one to two substeps changes the mean by 4.00 × 10⁻⁵.
From two to four it changes by 7.09 × 10⁻⁵. Both implementations
give the same pattern at face 33, r = 4.8514 × 10¹² cm. The maximum
difference between solvers at a fixed partition is below 5.60 × 10⁻¹⁵
of peak mean flux. The flux has yet to demonstrate temporal convergence.
This gas-frame diagnostic excludes advection and pressure work.

## Why did the energy imbalance change sign?

[Energy components](balance/ledger.csv) · [Audited steps](balance/steps.csv) ·
[Balances](balance/balances.csv) · [Changes of state](balance/profiles.csv)

Take candidate minus original at the common endpoint. On the full
step the reported signed imbalance changes by −2.10114 × 10³⁴ erg.
Stored gas energy accounts for −2.10083 × 10³⁴ erg. The change in
stored radiation is only +1.28849 × 10²⁷ erg, independently summed
as exact rational products of both words and the binary64 volumes.
The double-length ledger and a sum of shell gas energies using
256-bit mass products differ by less than 5 × 10¹⁸ erg for this
difference. Widening only the global sum cannot fix the discrepancy.

In shell 100, a temperature change of −9.78 × 10⁻¹² K gives a
first-order gas energy response of −6.34 × 10³³ erg. The actual
binary64 specific energy changed by one representable spacing.
Multiplied by the shell mass of 6.45 × 10³⁶ g that spacing is
1.26 × 10³⁴ erg. Even the two shells with the largest radii together
account for about 60% of the total gas difference. In shell 101
the specific gas energy did not resolve the temperature change.

As a check, reevaluate the thermodynamic sums at 128 and 192 bits.
Keep the original atomic solution, composition inputs, reaction model,
volumes, boundary work and other ledger terms. Compare each result
to evaluating the same saved states in Float64 with either the
native energy convention or the [constant specific energy shift](../../../../README.md).
Restore the constant times mass before comparing results. The correction
to the **difference between solvers** falls from 1.621 × 10³⁴ erg to
2.75 × 10³¹ erg on the full interval. The wider calculation gives
a gas energy difference of −4.7991 × 10³³ erg, consistent with the
directional derivative from either endpoint. Neither widening nor
shifting the arithmetic independently verifies the physical EOS.

## Isotope and energy arithmetic

Two more isolated runs use the candidate solver. **Factored** evolves
isotope differences from the old abundance, retaining that abundance
times the continuity residual. The equivalent BDF history is also used
for the inflow energy. **Restored** combines this with the constant
energy shift and restores the native reference for timestep weighting.
The equations retain the nuclear and mixing terms. Both changes use
the pinned [earlier arithmetic probes](../../../../README.md), loaded only
in the respective trial process. The stored configuration does not
encode these changes. Include the constant specific energy times the
mass imbalance before comparing the shifted ledger to other runs.

| Four quarter steps | Sum of absolute wider imbalances (erg) | Signed wider imbalance (erg) | Sum of absolute continuum residuals (erg) | GMRES |
|---|---:|---:|---:|---:|
| Original | 1.434 × 10³⁵ | +8.785 × 10³⁴ | 1.327 × 10³⁸ | 153 |
| Second correction | 1.434 × 10³⁵ | +8.785 × 10³⁴ | 1.327 × 10³⁸ | 153 |
| Factored | 1.001 × 10³⁵ | +3.474 × 10³³ | 1.170 × 10³⁸ | 168 |
| Restored | 1.048 × 10³³ | −1.048 × 10³³ | 8.364 × 10³⁷ | 156 |

The wider imbalance adds the change in gas storage missed at native
precision to the ledger in the original convention. It does not widen
the full evolution. On this partition, combining the changes reduces
the sum of absolute wider imbalances by a factor of 137. This metric
counts each step before cancellation. All 19 isotope abundances in
the factored and restored cases equal their initial values at all four
endpoints. At the same clock the largest differences between the
candidate and restored solutions are 2.04 × 10⁻¹⁰ K and 1.10 × 10⁻¹⁴
in the hydrogen fraction in H₂. Integrated H₂ escape is 1.63072 × 10⁴⁰
erg throughout. The maximum timestep estimate is 0.035144.

The ranking depends on the interval and statistic. In the undivided
step the absolute wider imbalances are 4.76 × 10³³, 4.13 × 10³¹,
1.88 × 10³⁴ and 2.43 × 10³² erg respectively in table order. The
second correction alone gives the smallest value there. The factored
and restored single steps both change at least one abundance by
2.22 × 10⁻¹⁶. The equivalent energy difference holding the initial
isotopes fixed is about 3.24 × 10²⁷ erg. Small changes at this level
cannot establish a nuclear signal.

The absolute continuum residual sums over all stages, shells and
groups remain appreciable even where the integrated total energy
balance improves. The chemistry of the [hot molecular ions](../../through1308/mass/ions/README.md)
also remains uncertain. These trials support checking the combined
arithmetic in a solver that records its numerical settings, including
tests of advection, mixing and active burning, before any change of
the running model.

## Reproduction

Use the verification checkout, Python 3.12 with HDF5 tools and the
[original inputs](../README.md#reproduction). Use Bash and keep the
temporary directory for the second block. The checks require Python
assertions. The archive contains experimental states with process-local
solver definitions. Never resume a managed simulation from these files.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
f=docs/verification/infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/step1397
g="$f/comparison"
w=$(mktemp -d)
for dir in "$f" "$g"; do (cd "$dir" && shasum -a 256 -c inputs.sha256); done
tar -xJf "$f/surge.tar.xz" -C "$w"
tar -xJf "$g/trials.tar.xz" -C "$w"
python3 -B test/check_precision_defect.py --paired "$w/surge" "$w" "$w/check" 1397
python3 -B test/check_defect_energy.py "$w/surge" "$w" "$w/energy" "$w/check/balance" 1397
for path in "$w/check/"*.csv "$w/check/"*/*.csv; do
    cmp "$path" "$g/${path#"$w/check/"}"
done
for x in "$w/original/4/"*.h5; do h5diff -q "$x" "$w/candidate/4/${x##*/}"; done
```

For a new experiment, use T at `d8a19c711aa9bcf2eb6a3c188349d1ab57c85deb`,
N at `0db9254212b418d7c7093a24365c0016fb078801`, and LIT as in the
[parent verification](../README.md#reproduction). The two solver
projects have identical manifests. Measured resource use can vary.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 OMP_NUM_THREADS=1
a=(julia --project="$T" --startup-file=no --compiled-modules=existing -t1)
b=(julia --project="$N" --startup-file=no --compiled-modules=existing -t1)
r="$w/new"
mkdir "$r"
"${a[@]}" test/precision_defect.jl --single "$LIT" "$w/surge" "$r/original" 1397 1 2 4
"${b[@]}" test/precision_defect.jl --observe --single "$LIT" "$w/surge" "$r/candidate" 1397 1 2 4
for name in factored restored; do
    "${b[@]}" test/precision_defect.jl --observe "--$name" --single "$LIT" "$w/surge" "$r/$name" 1397 1 4
done
"${a[@]}" test/precision_defect_energy.jl "$LIT" "$w/surge" "$r" "$r/energy" 1397
"${a[@]}" test/precision_storage.jl --difference "$LIT" "$w/surge" "$r" "$r/energy/storage" 1397
for name in original candidate factored restored; do
    for path in "$w/$name/"*/*.h5; do h5diff -q "$path" "$r/${path#"$w/"}"; done
    for path in "$w/$name/"*/sequence.csv; do cmp "$path" "$r/${path#"$w/"}"; done
done
for path in "$w/energy/"*.csv "$w/energy/storage/"*/*.csv; do cmp "$path" "$r/${path#"$w/"}"; done
```
