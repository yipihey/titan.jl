# Run 99 through step 1308

[History](history.csv) · [Budgets](cost.csv) · [LW diagnostics](lw.csv) ·
[Status](status.toml) · [Checkpoint hash](latest.toml) · [Extension](extension.tar.xz)

The 81 accepted steps after [1227](../through1227/README.md) add
463,983 s of physical time. There were seven Newton or coupling
rejections on six steps (1241, 1243, 1253, 1258 twice, 1271 and 1275).
The [separate replay](../correction/README.md) begins from identical
checkpoints for the first of these. No local solver experiment is
part of this history.

Across the 249 steps from the experimental branch at 1059 the solver
advanced 1,028,986 s in 8,673 s of recorded step time on one thread.
All accepted steps used TR-BDF2. The mass discrepancy is 1.18 × 10¹⁴ g
on 3.26 × 10²⁸ g of inflow. Absolute step energy imbalances sum to
7.77 × 10³⁶ erg versus H₂ escape of 2.03 × 10⁴² erg. The absolute
continuum residual sum is 3.02 × 10³⁹ erg. These integrated quantities
do not certify the accuracy of individual bands or shells.

The last archived central temperature is 68,997 K and central density
0.15285 g cm⁻³. The candidate surface encloses 0.0095753 solar masses
at 2.425 solar radii. Nuclear luminosity remains zero. This segment
reached its wall time limit during early accretion.
The [next 22 steps](mass/README.md) bracket 0.01 solar masses
inside the candidate surface and measure pressure support.

## Reproduction

Use Bash from the verification checkout with Python 3.12 and HDF5 tools.
The command verifies the hashes of each extension and compares every
output table with the archived analysis.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/infrared-recovery/cloud/transfer/precision/ledger
b="$d/retry/span"
a="$d/storage/run99"
r="$a/later"
e="$a/boundary/through1227"
p="$a/boundary/through1308"
w=$(mktemp -d)
for dir in "$b" "$b/branch" "$a" "$r" "$e" "$p"; do
    (cd "$dir" && shasum -a 256 -c inputs.sha256)
done
tar -xJf "$b/branch/branch.tar.xz" -C "$w" branch
mv "$w/branch" "$w/live"
tar -xJf "$b/measurements.tar.xz" -C "$w" cloud
tar -xJf "$a/extension.tar.xz" -C "$w"
tar -xJf "$r/through1185.tar.xz" -C "$w"
tar -xJf "$e/extension.tar.xz" -C "$w"
tar -xJf "$p/extension.tar.xz" -C "$w"
python3 -B test/check_precision_branch.py "$w/cloud" "$w/live" "$w/results" 1308
for f in "$w/results/"*.csv; do cmp "$f" "$p/${f##*/}"; done
```
