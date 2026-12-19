# Carrying the radiation energy remainder through atomic emission and absorption

**All 22 residual sign reversals disappear on the original 54 pairs.**
With the revised products and one local correction that includes the
direct atomic derivative, the worst normalized gas error across 14
stages is 9.75 × 10⁻¹¹. The production threshold is 10⁻⁶. Re-evaluating
the products alone on the stored solution fails this threshold in three
stages. An accepted checkpoint must never be patched with these values.

[Paired jumps](jumps.csv) · [Integrated residuals](totals.csv) ·
[Shell energies](shells.csv) · [Stage data](samples.tar.xz) ·
[Checksums](checksums.sha256)

## What caused the jumps?

Reuse the [exact bracketing inputs](../README.md) selected with the
original arithmetic. Change one shell and one group at a time. The
comparison sums absolute changes in line gain, in erg/s, between the
two sides of each boundary. These sums measure sensitivity across the
selected pairs. They have no integration weights.

| Group | Pairs | Original | Two-word products on rounded mean | Two-word products and mean |
|---|---:|---:|---:|---:|
| 1, IR | 24 | 1.149 × 10³³ | 5.395 × 10³² | 3.207 × 10¹⁸ |
| 2, 0.7551–11.2 eV | 30 | 5.757 × 10³⁴ | 3.345 × 10³⁴ | 1.153 × 10¹⁸ |

The last column contains six nonzero IR differences and three optical
differences. Both sides of the largest original optical jump now
give a residual of 1.959 × 10³³ erg/s. Continuity alone leaves that
equation open.

At each evaluation the full H I, He I and He II solutions must
reproduce the original summary powers. Use the thermal factors, escape
probabilities, group normalizations and level populations from the
ordinary solve at its rounded mean. Form the photon occupation and
subtract the absorption from the emission using Julia's TwicePrecision.
For two-photon transitions include the quadratic reverse rate. Round each
net power to binary64 and sum in the original order. The last column also
uses both words of the endpoint energy and, at the trapezoidal stage,
both words of its history. The IR calculation preserves the resolved
molecular contribution. H₂ transfer still has its own energy channel.
The control calculation includes the same transitions.

This treatment addresses cancellation in the direct radiative terms.
It does not increase the precision of the population solve, thermal
coefficients or transport. For example, a population change across
a rounding boundary can still cause a jump. No assumption of exact
LTE or of a vanishing physical net rate enters the test.

## Reassembling the saved stages

Repeat the [original local proposals](../README.md) on the same inputs.
The table sums the time-weighted absolute residuals of all six groups
over all 101 shells in erg. Each row covers 37,718.54034459014 seconds.

| Steps | Original accepted | New powers alone | New powers and continuum slope | New powers and line plus continuum slope | Peak gas error in last case |
|---:|---:|---:|---:|---:|---:|
| 1 | 1.174 × 10³⁸ | 1.237 × 10³⁹ | 1.275 × 10³⁸ | 1.384 × 10³¹ | 1.214 × 10⁻¹³ |
| 2 | 3.429 × 10³⁸ | 6.780 × 10³⁸ | 5.677 × 10³⁷ | 1.996 × 10³⁴ | 9.745 × 10⁻¹¹ |
| 4 | 7.847 × 10³⁸ | 7.305 × 10³⁸ | 6.537 × 10³⁷ | 5.211 × 10³⁴ | 7.149 × 10⁻¹¹ |

With the line derivative the largest relative energy correction is
5.49 × 10⁻¹⁶. Groups 3–6 now dominate the gross residual on the finer
schedules. In shell 20 on four steps, direct material gain moves from
−6.564 × 10³⁷ to −3.439 × 10³⁵ erg, close to the −3.433 × 10³⁵ erg
inferred from radiation storage, flux and work. Shell 24 still cools by
about 7.70 × 10³⁶ erg. The local proposals hold the H₂ loss fixed. No
trial is propagated to another stage. This comparison alone cannot
establish the effect on the trajectory, iteration cost or restart.

The [coupled replay](coupled/README.md) advances all three schedules
from the same initial checkpoint with an experimental implementation.
It checks the effect on the solution and the cost of the correction.

## Reproduce

Use the verification checkout and the Python environment from the
[parent comparison](../README.md#reproduce).

```sh
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/controller/refinement/exchange/precision
w=$(mktemp -d)
export PYTHONPATH=test:scripts
(cd "$d" && shasum -a 256 -c checksums.sha256)
mkdir "$w/base" "$w/trial"
tar -xJf "$d/../../samples.tar.xz" -C "$w" probe/bands.csv
tar -xJf "$d/../samples.tar.xz" -C "$w/base"
tar -xJf "$d/samples.tar.xz" -C "$w/trial"
python3 -B test/check_formation_exchange.py "$w/probe" "$w/base/out" "$d/../../limits.csv" "$w/paired"
for f in boundaries totals; do cmp "$w/paired/$f.csv" "$d/../$f.csv"; done
python3 -B test/check_formation_line_precision.py "$w/base/out" "$w/trial/out" "$w/result"
for f in jumps totals shells; do cmp "$w/result/$f.csv" "$d/$f.csv"; done
```

For a fresh Julia evaluation start with the [stage reconstruction](../../README.md#reproduce)
in its own `w`, using the pinned solver B. Extract the parent archive
into `$w/base` as above. Replace the extraction of the new samples by
the following command and use `$w/new` for the trial input to the check.

```sh
julia --project="$B" --startup-file=no --compiled-modules=existing -t1 \
  test/formation_line_precision.jl "$LIT" "$w/r102" "$w/trial" "$w/new" "$w/base/out/boundary.csv"
```

The archived response uses `accepted` to identify the original stage
coordinates. Its re-evaluated powers are labelled `fixed` in totals.csv.
The check verifies the original coordinates, powers and intervals,
all local corrections, unchanged higher-group inputs, and the change
of direct gain against the signed line power at fixed energy.
