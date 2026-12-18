# Run 99 through step 1131

[History](history.csv) · [Work and balances](cost.csv) · [Surface changes](surface.csv) ·
[Force and gravity checks](support.csv) · [LW estimates](lw.csv) ·
[Writer status at 1131](status.toml) · [Additional data](extension.tar.xz)

This is the managed continuation of the [Run 99 experiment](../../retry/span/branch/README.md).
The 72 steps from Run 98 step 1059 advanced 188,771.572 s, just over
two days. The first 24 steps and a 48-step resume used the same branch
configuration. The [new arithmetic experiments](../README.md) have no
effect on this history.

At step 1131 the central density is 0.10339 g cm⁻³ and the temperature
is 55,434 K. The H₂ fraction in hydrogen nuclei is 0.03364 at the center.
The selected surface encloses 0.005109 solar masses. The nuclear luminosity
diagnostic remains zero. This is still early accretion. No stellar lifetime
or final outcome can be inferred from this segment.

## Surface mass jump

At step 1131 the selected surface moves from face index 17 to 18
including the origin, the outside of shells 16 and 17 respectively.
The accretion shock diagnostic moves from the next face to its
outward neighbor. The Mach 0.1 core stays at face index 16 across this
step. The time interval is 2,533.02 s.

| Contribution | Change in enclosed mass (solar masses) |
| --- | ---: |
| Total at selected surface | 0.000356250 |
| Net accumulation within 1.446381 solar radii | 0.000014144 |
| Change from including an additional shell | 0.000342106 |

The explorer uses the larger radius in both states, matching the
previous shock face and the new surface face. The calculation uses
the stored mass coordinate in binary64. Selecting a larger radius
explains 96.0% of the increase. The mean net rate inside the common
radius was 0.1762 solar masses per year. The separately recorded
instantaneous rate of 0.2406 uses two faces beyond the selected
surface and an averaged density. These definitions should not be
interchanged. The measured jump cannot resolve motion within a cell.

Across the full 72-step branch segment the total change in selected
mass is 0.00144473 solar masses. Net accumulation inside the common
radius of each adjacent pair accounts for 0.00110263, and this one
face change accounts for the rest. The accretion view on the phone
was tested against the archived rows at 375 × 812 pixels. Its CSV
download reproduced all six history fields over all 72 intervals.
For the public explorer use the existing address with
`?run=run99&view=accretion`.

## Gravity, pressure and conservation

The independent reconstruction found no gravity mismatches in the 73
profiles using the saved mass coordinate. The ratio of gas pressure
plus radiation support to gravity at the first face outside the origin
ranges from 0.975 to 1.036. Within the Mach 0.1 core the largest sampled
ratio reaches 1.250. This comparison omits advection and viscosity.
It does not establish hydrostatic equilibrium. The central temperature
is within 0.096% of its neighbor and the density within 0.51% throughout.
The force terms come from Float32 explorer fields checked against the
state and the fixed halo. Indices in `support.csv` count shells inside
a face and thus exclude the origin.

There were two time-error rejections and no Newton rejections. The
72 steps used 3,506 GMRES iterations and 373 H₂ transfers with 71
reuses. The first restart recomputed the cached field. Summed step
time was 1,894 s, including compilation on the shared machine. The
second process peaked at 3.21 GB. The signed mass discrepancy was
−2.36e13 g on 5.99e27 g inflow. The sum of absolute energy imbalances
was 2.20e36 erg, or 5.90e−6 of H₂ escape. As shown by the separate
precision tests, the global sum can hide much larger local errors.

## Reproduce

From the root of the verification checkout, use Bash with Python 3.12,
h5dump and h5diff. The extension contains only the 48 additional
checkpoints plus the complete prefix records and explorer frames.
The archived parent is needed to verify the numerical branch join.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/infrared-recovery/cloud/transfer/precision/ledger
a="$d/storage/run99"
b="$d/retry/span"
w=$(mktemp -d)
for dir in "$a" "$b" "$b/branch"; do (cd "$dir" && shasum -a 256 -c inputs.sha256); done
tar -xJf "$b/measurements.tar.xz" -C "$w" cloud
tar -xJf "$b/branch/branch.tar.xz" -C "$w" branch
mv "$w/branch" "$w/live"
tar -xJf "$a/extension.tar.xz" -C "$w"
python3 -B test/check_precision_branch.py "$w/cloud" "$w/live" "$w/report" 1131
python3 -B test/check_surface_history.py --slice "$w/live" "$w/faces" 1059 1131
for file in "$w/report/"* "$w/faces/"*; do cmp "$file" "$a/${file##*/}"; done
```

For a new managed run, use the exact branch and resume commands in
the [original instructions](../../retry/span/branch/README.md#reproduce).
The live mobile test expects Playwright with Chromium and an explorer
base URL serving this prefix under run99. Later appended frames are allowed.

```bash
node --single-threaded test/explorer_surface_branch.cjs "$URL" "$a/surface.csv"
```
