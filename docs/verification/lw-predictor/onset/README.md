# How faint must the LW field stay throughout a step?

A source that changes during a step needs a bound on the light
**between** samples. A triangular flash with faint endpoints removed
30.44 parts per million of the initial H₂ in this local test. This is
the extra loss relative to the same gas under its original field.
Using the peak intensity in the weak-field screen instead, the
largest extra loss among qualifying cases was 0.603 parts per
million at the finest resolution.

The [predictor trial](../README.md) compares the current and proposed
field in one iteration. Those values do not even represent the two
physical endpoints. This test addresses what a future implementation
would need to know about the source. It does not show a missed flash
in the original cloud or measure the error from ending Newton early.

## Experiment

Use [Run 66 shell 99](../../primordial-cell/README.md) at step 170.
Keep its original radiation outside the LW group, external column,
temperature (1,034 K), density and duration (6.10354 × 10⁸ s).
Start at the same [initial composition](initial.csv) as the local
illumination control. Evolve the kinetic equations for the gas with
the original trace rates and finite histories for H⁻ and H₂⁺. Use
the actual group width to convert energy density E to the direct
unshielded rate C E, with C = 5,697.04 cm³ erg⁻¹ s⁻¹.

Superpose a constant addition, a linear rise from zero, or a triangular
flash returning to zero. The peak addition is the specified multiple
of 10⁻⁶ divided by C Δt. The tolerance 10⁻⁶ comes from the saved H₂
coupling configuration. The sweep brackets that value and spans two
decades on each side. The rise and flash have equal fluence. Use
2, 8, 32 and 128 equal implicit substeps with midpoint illumination,
so each grid integrates the linear segments exactly. The chemical
advance still has discretization error.

| History | Peak addition × C Δt | Endpoint screen | Peak screen | H₂ loss (ppm) |
|---|---:|---|---|---:|
| Constant | 0.99 × 10⁻⁶ | Pass | Pass | 0.603 |
| Rise | 4 × 10⁻⁶ | Fail | Fail | 1.218 |
| Flash | 4 × 10⁻⁶ | Pass | Fail | 1.218 |
| Flash | 100 × 10⁻⁶ | Pass | Fail | 30.439 |

The screens include the original field, which contributes
9.49 × 10⁻¹⁴. Pass means C Δt times the largest sampled E is at most
10⁻⁶. The [effects table](effects.csv) reports dimensionless exposures
and fractional losses in H₂ and HD relative to the unperturbed run at
the same resolution, normalized to the initial species abundance.
The largest change in H₂ loss between the final two grids was
3.39 × 10⁻¹¹ or less. The [raw table](results.csv.gz) stores endpoint
number densities in cm⁻³, energies per volume in erg cm⁻³, the
integrated unshielded dose and the largest scaled residual and
reaction balance error over each advance. All 132 advances passed,
including 5,610 local substeps.

For a variable source, bound the group energy over the proposed
interval, including incoming radiation, or resolve its variations
and integrate a conservative upper estimate of the dose. Split at
known changes. Without this information keep the full prediction
and check time resolution independently. Even full Newton convergence
cannot recover a source that was never sampled. Shielding reduces
the direct destruction rate here. The screen alone gives no bound on
other reactions, heating, momentum or coupled radiation errors.

## Reproduce

Use [the same environment](../../primordial-cell/gates/README.md)
with solver revision `1eda8dad`, a fresh `OUT`, and the same
single-threaded Julia command array `ij`. The initial checkpoint
and group configuration are already in this verification checkout.

```bash
set -eu -o pipefail
export PYTHONPATH=test:scripts
q=docs/verification/lw-predictor/onset
mkdir -p "$OUT/saved"
cp "$q/initial.csv" "$OUT/saved/"
gzip -dc "$q/results.csv.gz" > "$OUT/saved/results.csv"
python3 -B test/check_lw_onset.py "$OUT/saved" "$OUT/verified.csv"
cmp "$q/effects.csv" "$OUT/verified.csv"
"${ij[@]}" test/lw_onset.jl "$OUT/new"
python3 -B test/check_lw_onset.py "$OUT/new" "$OUT/new.csv"
diff -r "$OUT/saved" "$OUT/new"
cmp "$q/effects.csv" "$OUT/new.csv"
```
