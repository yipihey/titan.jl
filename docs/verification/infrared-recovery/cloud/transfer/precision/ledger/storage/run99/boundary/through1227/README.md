# Run 99 through step 1227

[History](history.csv) · [Budgets](cost.csv) · [LW estimates](lw.csv) ·
[Status](status.toml) · [Checkpoint hash](latest.toml) · [Extension](extension.tar.xz)

The 168 steps since the numerical branch from Run 98 at 1059 advanced
565003.24 s in 5092.15 s of recorded step time. There were five
timestep-error rejections and one [coupling rejection](../README.md).
The controller used TR-BDF2 throughout. The newly archived 42 steps
continue the [previous series](../../later/README.md) with no new settings.
The two checkpoints for the detailed retry trace are byte-identical
to the corresponding states in the series.

At 1227 the central temperature is 63,305 K and the density is
0.1316 g cm⁻³. The surface diagnostic encloses 0.007229 solar masses
at 1.873 solar radii. Nuclear luminosity remains zero. This is an
experimental early accretion trajectory. The step budget ends a
managed segment and has no significance as a physical endpoint.

The accumulated mass discrepancy is 2.30 × 10¹³ g on 1.79 × 10²⁸ g
of inflow. The absolute step imbalances sum to 5.31 × 10³⁶ erg
compared with H₂ escape of 1.11 × 10⁴² erg. The absolute continuum
residual sum is considerably larger at 1.19 × 10³⁹ erg. Signed
cancellations in the total cannot establish local convergence.

## Reproduction

Use the [verification environment](../README.md#reproduction).
Extract the extensions in order to a fresh analysis directory.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/infrared-recovery/cloud/transfer/precision/ledger
b="$d/retry/span"
a="$d/storage/run99"
r="$a/later"
w=$(mktemp -d)
for dir in "$b" "$b/branch" "$a" "$r"; do (cd "$dir" && shasum -a 256 -c inputs.sha256); done
tar -xJf "$b/branch/branch.tar.xz" -C "$w" branch
mv "$w/branch" "$w/live"
tar -xJf "$a/extension.tar.xz" -C "$w"
tar -xJf "$r/through1185.tar.xz" -C "$w"
u="$a/boundary"
e="$u/through1227"
for dir in "$u" "$e"; do (cd "$dir" && shasum -a 256 -c inputs.sha256); done
tar -xJf "$b/measurements.tar.xz" -C "$w" cloud
tar -xJf "$e/extension.tar.xz" -C "$w"
tar -xJf "$u/retry.tar.xz" -C "$w"
for f in "$w/cut/ck/"*; do cmp "$f" "$w/live/ck/${f##*/}"; done
python3 -B test/check_precision_branch.py "$w/cloud" "$w/live" "$w/report" 1227
for f in "$w/report/"*; do cmp "$f" "$e/${f##*/}"; done
```
