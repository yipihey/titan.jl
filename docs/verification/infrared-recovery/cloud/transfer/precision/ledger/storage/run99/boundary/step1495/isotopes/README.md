# Why tiny isotope changes affect the energy budget

A change in the arithmetic of two conserved equations reduces the
sum of absolute energy imbalances by a factor of 86 over the eight
[Run 99 steps](../README.md) starting at 1494. The incident CMB,
reaction network, tolerances and accepted times stay the same.
The experiment leaves the live calculations unchanged.

[Trial archive](trials.tar.xz) · [Checksums](inputs.sha256) ·
[Checkpoint audit](managed.csv) · [All four inventories](inventory.csv)

## Separating abundance changes from mass transport

Let q = Σ AᵢYᵢ − 1 for the 19 nuclides in one shell. The original
checkpoint already has a mass-weighted sum Σ m q of −3.7800 × 10²⁴ g.
Compute its subsequent change as

    Σ (m₁ − m₀) q₀ + Σ m₁ (q₁ − q₀).

Both sums use exact fractions of the checkpoint values, including
the low word of density and binary64 spherical volumes. The first
term measures the effect of changing the mass at the old local
normalization. The second measures all local abundance changes,
including advection and mixing. There is no adjustment to any Y.

Over 37,870.572238 s, the managed run gives −1.939 × 10¹⁴ g in
the first term and −1.752 × 10²² g in the second. The outermost
ten shells account for 83% of the second. At the endpoint, 1,770
of 1,919 isotope entries have changed. The maximum absolute change
in any abundance at the sampled times is under 10⁻¹⁵.

The cloud accretes 1.201 × 10²⁷ g during this interval. Explaining
the entire normalization change by inflow would require a mean
incoming q of −1.46 × 10⁻⁵. No separate isotope composition is
imposed and the outer endpoint q is −9.03 × 10⁻¹⁴. Intermediate
face values cannot be recovered from the checkpoints alone.
The maximum saved temperature is below 78,000 K. Titan evaluates
zero nuclear rates below 100,000 K and the managed endpoints
report zero nuclear luminosity. Neither statement bounds every
intermediate stage.

Protons alone contribute −1.1464 × 10²² g to the second term.
Multiplying by −χ_H/m_H gives +1.4925 × 10³⁵ erg. For comparison,
the independent change in stored gas energy evaluated with the
actual versus initial isotopes is +1.4773 × 10³⁵ erg. The proton
estimate omits the other nuclides and the dependence of the EOS
on particle counts. It is a scale check only.

## Change the arithmetic in the coupled solve

All three trials use the experimental second gas correction.
**Matched** repeats the [parent comparison](../README.md).
**Factored** expresses isotope storage and fluxes relative to the
old abundance, retaining that abundance times the continuity
residual. It also factors the BDF history and incoming energy.
**Restored** adds a constant change of gas energy reference,
evaluates the small thermal terms separately and restores the
original reference for timestep weighting. See the [equations
and earlier tests](../../../../README.md). The checks compare all
budgets in the original convention, including the mass imbalance
times the reference offset. No isotope update is suppressed.

| Path | GMRES | Retries | Original absolute | Wider absolute | Wider signed | Absolute continuum rows |
|---|---:|---:|---:|---:|---:|---:|
| Managed | 928 | 2 | 2.185 | 3.476 | +1.856 | 4038 |
| Matched | 348 | 0 | 2.952 | 2.757 | +2.212 | 2582 |
| Factored | 344 | 0 | 1.157 | 2.103 | −0.6295 | 2968 |
| Restored | 292 | 0 | 0.02483 | 0.04053 | −0.01391 | 2620 |

[Energy totals](totals.csv) are in 10³⁵ erg. Absolute sums count
each step before cancellation. Wider replaces only the gas storage
change at fixed atomic populations. The [step table](energy.csv)
lists both corrections when available. Two [shifted corrections](rounding.csv)
differ by one binary64 spacing between 128 and 192 bits. All
native and shifted storage corrections in the three trials agree
after rounding at 192 and 256 bits. The managed baseline retains
its verified 128 and 192 bit gas corrections.

Both new trials reproduce every starting isotope abundance at
each saved time. They preserve the preexisting normalization error.
The remaining change in Σ m q comes entirely from the first
term above. The restored calculation reduces the wider absolute
imbalance by 68 times relative to matched. Across all eight
[profiles](profiles.csv), the maximum temperature and H₂ fraction
differences from matched are 1.98 × 10⁻¹⁰ K and 8.44 × 10⁻¹⁵ or
less. The [average comoving IR flux](flux.csv) differs by at most
4.34 × 10⁻⁵ erg cm⁻² s⁻¹.

The [work table](work.csv) reports 346.1 and 343.4 s for the two
new experiments, including 117.0 and 126.6 s of compilation during
steps. Each used one Julia thread and one BLAS thread, peaking at
3.47 and 4.19 GB RSS. Setup and checkpoint output are excluded.
The measured GMRES reduction applies to these clocks only.

The absolute continuum rows sum magnitudes over stages, cells
and groups. They remain large and even increase slightly from
matched to restored despite the smaller global imbalance.
[Infrared refinement](../../step1397/transport/README.md) and
[active burning](../../../../../../../../../../late/deuterium/README.md)
require separate checks. Both new variants use process-local
methods absent from their checkpoint metadata. Use the saved
states for analysis only. They cannot resume a managed run.

## Reproduction

Use Bash and the [parent environment](../README.md#reproduction).
The second archive contains only the extra trials and gas energy
evaluations. The first supplies the original states, controller,
matched correction and reference gas audit.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
g=docs/verification/infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/step1495/isotopes
w=$(mktemp -d)
for dir in "$g" "$g/.."; do (cd "$dir" && shasum -a 256 -c inputs.sha256); done
tar -xJf "$g/../window.tar.xz" -C "$w"
tar -xJf "$g/trials.tar.xz" -C "$w"
python3 -B test/test_cloud_isotopes.py
python3 -B scripts/cloud_isotopes.py "$w/window" 1494 {1495..1502} > "$w/managed.csv"
cmp "$w/managed.csv" "$g/managed.csv"
python3 -B test/check_precision_inventory.py "$w" "$w/check"
for x in "$w/check/"*.csv; do cmp "$x" "$g/${x##*/}"; done
```

To repeat the coupled solves, continue with N and LIT as in the
parent experiment. The solver revision is
`0db9254212b418d7c7093a24365c0016fb078801`. Run each variant in
a fresh process. Wall time, compilation and memory counts can vary.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 OMP_NUM_THREADS=1
b=(julia --project="$N" --startup-file=no --compiled-modules=existing -t1)
r="$w/new"
mkdir "$r"
for name in window matched storage; do ln -s "$w/$name" "$r/$name"; done
for name in factored restored; do
    "${b[@]}" test/precision_defect.jl --observe "--$name" --matched "$LIT" "$r/window" "$r/$name" 1494 1502
    for x in "$r/$name/"*.h5; do h5diff -q "$x" "$w/$name/${x##*/}"; done
    for x in "$r/$name/"{sequence,radiation,stage,defect}.csv; do cmp "$x" "$w/$name/${x##*/}"; done
done
"${b[@]}" -O1 test/precision_storage.jl --isotopes "$LIT" "$r" "$r/wide"
for x in "$r/wide/"*.csv; do cmp "$x" "$w/wide/${x##*/}"; done
python3 -B test/check_precision_inventory.py "$r" "$r/check"
```
