# Run 98 gas recovery at matched timesteps

[Solver work and energy](work.csv) · [Error components](errors.csv) ·
[Equal-time profiles](profiles.csv) · [Raw refinement](finer.tar.xz)

The [joint rounding test](../README.md) changes the rounding of
individual radiation energies only when a gas check fails. Start at
the managed step 665 checkpoint. Split the same 982.3040967253418 s
proposal into one, two or four intervals, targeting both words of
each clock. The last two durations on the four-part grid differ from
an exact quarter by one floating-point spacing to hit those targets.
All trials pass the original acceptance tests without rejection.

| Schedule | GMRES including retries | Accepted GMRES | Full H₂ transfers | Absolute imbalance / gross H₂ escape | Escaped minus held H₂ energy (erg) |
|---|---:|---:|---:|---:|---:|
| Managed, two halves | 216 | 92 | 12 | 1.126 × 10⁻⁵ | 4.519 × 10²⁹ |
| Trial, one step | 104 | 104 | 6 | 1.994 × 10⁻⁵ | 1.807 × 10³⁰ |
| Trial, two halves | 67 | 67 | 11 | 1.615 × 10⁻⁵ | 4.519 × 10²⁹ |
| Trial, four quarters | 119 | 119 | 21 | 5.692 × 10⁻⁵ | 1.130 × 10²⁹ |

The managed calculation spent 124 GMRES iterations on a failed
attempt before taking two halves. Its accepted stage records give
31 and 61 iterations. On the trial halves these counts are 31 and 36.
The first half reproduces the entire managed HDF5 state group exactly.
The second makes two joint choices, one spacing in group 5 at shell 1
and one in group 4 at shell 3. The largest changes at the end are
9.28 × 10⁻¹¹ K and 5.56 × 10⁻¹⁵ in H₂ fraction. The largest flux
difference divided by the peak absolute managed IR flux is
8.91 × 10⁻¹⁵ or less. Initial line caches and retry histories differ.
No elapsed speedup is inferred. The managed run lacks the trial
observers, so those columns are blank.

| Successive trials | Max ΔT (K) | Max ΔH₂ fraction | Peak-normalized IR flux gap | Peak-normalized IR history gap |
|---|---:|---:|---:|---:|
| One to two | 0.01951 | 1.52 × 10⁻⁶ | 1.50 × 10⁻⁴ | 3.69 × 10⁻⁶ |
| Two to four | 0.00505 | 4.80 × 10⁻⁷ | 1.55 × 10⁻⁴ | 4.96 × 10⁻⁶ |

Gaps are absolute, normalized where indicated to the coarser peak.
History combines both words of each stored inward and outward ray
perturbation, in that order. The maximum flux gap is at face 33 in
both comparisons. No joint choice was attempted in the four-step run.
The H₂ line energy discrepancy shrinks by about four on each split.
The sum of absolute total energy imbalances grows at the finest grid
and the IR flux gap persists. The line discrepancy alone cannot
establish energy convergence. Keep joint rounding experimental.

Five of seven time estimates peak in H₂ abundance in shell 15. The
first two quarter steps peak in IR energy in shell 32. Removing LW
from the recorded maxima changes none of the seven estimates. Its
largest component is 2.11 × 10⁻⁸ against an acceptance limit of 1.2.
This checks temporal accuracy on this interval only. LW energy still
participates in gas balance and transport.

## Molecular sensitivity to LW

For each interval in [exposure.csv](exposure.csv), take its duration
times the maximum forward dissociation rate per molecule over shells
and both endpoints. Sum those maxima along a single trajectory.
This bounds the direct exposure under linear interpolation of rates.
It misses interior flashes and excludes reverse chemistry, changes
to the shielding column in response to the field and gas feedback.
The rates use Titan's inclusive outward H₂ column.

| Schedule | All shells | Within 10–10,000 K at both endpoints |
|---|---:|---:|
| Managed, two halves | 4.807 × 10⁻⁷ | 6.678 × 10⁻¹² |
| Trial, one step | 4.847 × 10⁻⁷ | 7.266 × 10⁻¹² |
| Trial, two halves | 4.807 × 10⁻⁷ | 6.678 × 10⁻¹² |
| Trial, four quarters | 4.787 × 10⁻⁷ | 6.396 × 10⁻¹² |

Fourteen shells exceed the upper temperature of the shielding fit.
The all-shell maximum at managed step 667 is in shell 10 at 37,551 K.
With shielding removed from this rate estimate alone, the managed
exposure sum reaches 1.41 × 10¹⁰. Verify the column geometry for an
internal source before interpreting the evolution of a dissociation
front. The local LW share of the radiation energy reaches 14.14%
on the managed endpoints. The separate [heating probe](../../../../lw-predictor/control/accretion/README.md)
tests why this matters even at small direct chemical loss.

The columns absolute_xH2 and fit_absolute multiply the endpoint
exposure by the H₂ fraction in the same shell before maximizing,
respectively over all shells and within the temperature range.
They estimate the absolute abundance sensitivity to changing the
endpoint field by its entire magnitude at fixed gas conditions.

## Reproduction

From the verification checkout with Bash, Python 3.11 and HDF5 tools,
regenerate the tables from both archives.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/infrared-recovery/cloud/transfer/grid
w=$(mktemp -d)
(cd "$p/.." && shasum -a 256 -c inputs.sha256)
(cd "$p" && shasum -a 256 -c inputs.sha256)
tar -xJf "$p/../results.tar.xz" -C "$w" retry rounded
tar -xJf "$p/finer.tar.xz" -C "$w"
python3 -B test/check_thermal_grid.py "$w" "$w/check"
for n in work errors profiles exposure; do cmp "$w/check/$n.csv" "$p/$n.csv"; done
```

To recompute the finer grids, replace the second extraction with
the following command. Use the original Run 98 solver, tables and
single-thread settings from the [parent experiment](../README.md).
The observer replaces a method only in its own Julia process.

```bash
julia --project="$J" --startup-file=no --compiled-modules=existing -t1 \
    test/thermal_rounding.jl "$LIT" "$w/retry" "$w/finer" --refine
```
