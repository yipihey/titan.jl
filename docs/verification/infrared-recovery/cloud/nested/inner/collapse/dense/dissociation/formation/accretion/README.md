# Run 102 at 0.06146 solar masses

Over steps 1454–1828, Titan advanced **151.55 days** on 101 fixed
shells. The central temperature rose from 80,152 to 95,616 K. The
reported mass inside the stellar surface grew from 0.01777 to
0.06146 M☉. The last saved hydrostatic core mass was 0.05964 M☉.
The run reached its wall-time budget with zero reported nuclear
luminosity. This is still a protostar calculation.

[Summary](summary.csv) · [Face changes](switches.csv) ·
[Enclosed masses](samples.csv) · [Step records](ledgers.tar.xz) ·
[Checksums](checksums.sha256)

The [atomic line precision comparison](precision/README.md) follows
the same initial state through the first time error retries in Run 103.

## What changed at the stellar surface?

The reported surface moved outward by one face on four steps.
Differencing successive surface masses includes the entire newly
selected shell. The table compares that apparent rate with the net
mass gained inside each of two fixed radii over the same step.
All rates are in M☉ per Julian year.

| Step | Radius before → after (R☉) | Apparent | At old radius | At new radius |
|---|---|---:|---:|---:|
| 1531 | 4.066 → 5.264 | 1.994 | 0.0919 | 0.1078 |
| 1626 | 5.264 → 6.816 | 2.067 | 0.0866 | 0.1019 |
| 1722 | 6.816 → 8.826 | 1.764 | 0.0814 | 0.0958 |
| 1818 | 8.826 → 11.428 | 1.333 | 0.0759 | 0.0890 |

The explorer holds the larger radius fixed within each step. On each
outward move its initial enclosed mass is the previous shock mass.
The remainder is the mass of the intervening shell at the start of the
step. It totals **0.004976 M☉**, or 11.39% of the reported growth.
Holding the smaller radius fixed instead assigns the shell's final
mass to the face change, giving 0.005021 M☉ or 11.49%. For each
individual move the fraction is between 93% and 96% under either
choice. The two decompositions differ by the change in shell mass.

Summing the fixed-radius gains and dividing by the elapsed time gives
0.09331 and 0.09321 M☉ yr⁻¹ respectively. The radius used can change
between steps. These rates answer a different question from the
instantaneous `Mdot_surface` diagnostic, which samples two faces
farther out. Neither decomposition measures the physical displacement
of a continuous stellar boundary below grid resolution.

## Accuracy and work

The 374 accepted TR-BDF2 steps used 37,423 GMRES iterations, including
3,178 outside the retained stages. The solver recorded eight Newton
rejections and 13 error rejections. The maximum reported H₂ coupling
defect across both tests on 748 accepted stages was 2.03 × 10⁻⁸ or
less. Total escaped H₂ energy was 2.588 × 10⁴³ erg. The signed sum of
whole-system energy imbalances was +8.84 × 10³⁶ erg. Signed sums
allow cancellation.

For each step the radiation budget sums the absolute values of the
weighted stage residuals across groups in each shell, then divides by
the final radiation energy there. The median of the 374 shell maxima
was **0.144**. The largest ratio was **0.702** in shell 16 at step
1461. Group 2 contributed the largest absolute term in the worst shell
on 368 steps. These ratios measure equation residuals relative to
stored radiation. They do not directly measure errors in temperatures,
fluxes or emitted energies. The [precision experiment](../controller/retries/precision/README.md)
improved this diagnostic in four individual replays. This longer
interval uses the original arithmetic and still needs a continuous
accuracy comparison.
The [managed restart check](restart/README.md) tests the precision
option on a four-step branch from step 1772.

## Reproduction

Run 102 branched from Run 100 at step 1454 with solver
`b5830409d6b7bbd651134ec692a7624db3da94f2`. Its recorded inputs and
all 375 checkpoint hashes are in `pin1828/prefix.sha256`. The small
archive retains the complete step ledgers. The samples contain the
two enclosed masses in M☉ at both ends of each move. Face numbers
in this file count the origin as zero. The full-run check read
checkpoint clocks and checked the mass, radius and grid directly
against the eight bracketing checkpoints.

Run from the verification checkout with Python 3.12.

```sh
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/accretion
w=$(mktemp -d)
(cd "$d" && shasum -a 256 -c checksums.sha256)
tar -xJf "$d/ledgers.tar.xz" -C "$w"
export PYTHONPATH=scripts:test
python3 -B test/check_accreting_branch.py "$w/pin1828" "$w/checked" \
  --samples "$d/samples.csv"
for f in samples summary switches
do
  cmp "$d/$f.csv" "$w/checked/$f.csv"
done
```

For the source check use HDF5 command-line tools and set `$RUN102`
to the original branch. Recreate the input pin by checking every
step and both clock words, then extract the paired masses again.

```sh
python3 -B - "$RUN102" "$w/pin1828" <<'PY'
import sys
from pathlib import Path
from cloud_prefix import collect
source, pin = map(Path, sys.argv[1:])
for name, data in collect(source, 1828, start=1454).items():
    assert data == (pin/name).read_bytes(), name
PY
python3 -B test/check_accreting_branch.py "$w/pin1828" "$w/source" --source "$RUN102"
diff -r "$w/checked" "$w/source"
```

For the mobile replay start `bin/titan explore "$RUN102"`. With the
printed local address in `$URL` and Playwright installed, run
`node test/explorer_surface_branch.cjs "$URL" "$w/checked/surface.csv" 1828 run1`.
The 375-pixel-wide test downloaded the history and matched all six
surface budget fields across all 374 intervals.
