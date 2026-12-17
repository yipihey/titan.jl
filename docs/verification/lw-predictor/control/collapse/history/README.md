# Cumulative Lyman–Werner exposure in Run 96

[Step history](exposure.csv) · [Lossless endpoint fields](endpoints.jsonl.gz)

Through 4.35426 Myr, the sum of maximum shielded forward exposures
is **2.45 × 10⁻⁸ per molecule** assuming linear interpolation in rate
between saved endpoints. At fixed rates that would remove at most
1 − exp(−2.45 × 10⁻⁸) of an initially present population by this
channel. It does not constrain the coupled change in abundance if gas
or radiation responds. With shielding replaced by unity the sum reaches
9.32 × 10⁻⁶. Shielding matters even in this weak field.

| Through step | Peak exposure on this step | Sum through this step | Sum of estimated changes if the LW field were held for one step |
|---:|---:|---:|---:|
| 73 | 6.69 × 10⁻¹¹ | 6.93 × 10⁻⁹ | 5.62 × 10⁻¹⁰ |
| 150 | 1.07 × 10⁻¹⁰ | 2.09 × 10⁻⁸ | 7.32 × 10⁻¹⁰ |
| 250 | 9.93 × 10⁻¹³ | 2.44 × 10⁻⁸ | 7.38 × 10⁻¹⁰ |
| 375 | 3.91 × 10⁻¹⁵ | 2.45 × 10⁻⁸ | 7.38 × 10⁻¹⁰ |

For each step take Δt times the largest forward rate per molecule
over all shells at both endpoints. Summing allows the location of the
maximum to move arbitrarily. The largest individual contribution was
3.96 × 10⁻¹⁰ at step 32 in shell 83. All saved temperatures remain
within the shielding test range. This diagnostic can miss a short
interior pulse. The holding estimate takes Δt times the maximum change
in endpoint rate when using the preceding group energy and current
shielding. Each step starts from the actual solution. No held field
is fed back into a subsequent step.

The [matched replays](../README.md) independently check steps 312 and
328. [Three additional comparisons](linear/README.md) cover peak
exposure and high solver cost. Reducing the weight of LW inside GMRES
saved no iterations in any of the five trials. Preserve fully coupled
transport, especially because the [heating response](../../README.md)
can be large in hot gas even when the forward exposure is small.

## Reproduce

Use Python 3.11+ in the verification checkout. Each archive record
includes the original checkpoint digest, both time words and the seven
fields needed to reconstruct the rate. The header includes configuration
and the SHA-256 digest of the original provenance file.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/lw-predictor/control/collapse/history
work=$(mktemp -d)
(cd "$p" && shasum -a 256 -c inputs.sha256)
python3 -B test/check_lw_history.py "$p/endpoints.jsonl.gz" "$work/check.csv"
cmp "$work/check.csv" "$p/exposure.csv"
```

To extract from the original Run 96 with h5dump, set RUN to its directory.

```bash
python3 -B test/check_lw_history.py "$work/new.gz" "$work/new.csv" "$RUN" 375
cmp "$work/new.csv" "$p/exposure.csv"
cmp <(gzip -dc "$work/new.gz") <(gzip -dc "$p/endpoints.jsonl.gz")
```
