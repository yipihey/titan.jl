# Separating the atomic correction from timestep selection

**On the same four accepted intervals, the two solvers differ in
temperature by at most 8.73 × 10⁻¹¹ K at the final time.** Allowing
the candidate to take longer steps accounts for nearly all the
0.0167 K difference in the [adaptive trial](../README.md). The
same distinction matters for the apparent improvement in energy
conservation. The small signed error of the two-step solution does
not persist on subdivision.

[Work and energy](effort.csv) · [Control](control.csv) ·
[Gas checks](bands.csv) · [Local radiation residuals](local.csv) ·
[Endpoint profiles](profiles.csv) · [IR differences](flux.csv) ·
[Additional checkpoints](extras.tar.xz) · [Checksums](inputs.sha256)

## Controls

Each replay starts at the original Run 100 step 1250. The physical
interval is 10,806.772213 s. Each endpoint test checks both clock
words. The two four-step candidate calculations use different schedules.

| Schedule | Solver | Accepted durations (s, rounded) | GMRES | Peak time estimate | Absolute energy imbalance / H₂ escape (ppm) |
|---|---|---|---:|---:|---:|
| baseline | Original | 2161, 2161, 2594, 3890 | 707 | 0.0640 | 6.57 |
| matched | Atomic | 2161, 2161, 2594, 3890 | 150 | 0.0640 | 6.08 |
| native | Atomic | 8645, 2161 | 89 | 0.3311 | 0.54 |
| parts-2 | Atomic | 4323, 4323, 1081, 1081 | 153 | 0.0844 | 6.99 |
| parts-4 | Atomic | 4 × 2161, 4 × 540 | 270 | 0.1493 | 8.45 |

The original accepted stages used 190 linear iterations. Another 517
were spent outside them. Prescribing the original four clocks avoids
asking the candidate to attempt the initially rejected long step.
The difference between 190 and 150 iterations measures the reduction
relative to accepted stages. The comparison between 707 and 89 also
includes eliminating retries and changing the schedule. The matched
calculation accepted all 16 local corrections. It takes the same
steps as the control but starts each interval from its own solution.

The parts-2 run bisects each interval in the two-step candidate.
Loading the checkpoint after the third substep in a fresh workspace
and repeating the final substep reproduced the entire endpoint under
h5diff. The ongoing stellar run never reads these experimental states.
The parts-4 run quarters both original candidate intervals. Both
subdivision processes were suspended during compilation to stay within
four CPU cores. Exclude those timings from performance comparisons.

## Sensitivity to the schedule

Compare every endpoint to the original at the shared final time.
Temperature and molecular differences are maxima of absolute shell
differences. The IR columns use the largest face difference divided
by the peak magnitude on the candidate path. They measure comoving
group flux. The mean uses the method's stage weights over the full
interval.

| Candidate | ΔT (K) | Δ fraction of H in H₂ | Mean IR | Final IR |
|---|---:|---:|---:|---:|
| matched | 8.73 × 10⁻¹¹ | 8.44 × 10⁻¹⁵ | 1.27 × 10⁻¹⁴ | 3.02 × 10⁻¹⁴ |
| native | 0.01667 | 1.52 × 10⁻⁶ | 5.76 × 10⁻⁵ | 4.00 × 10⁻⁵ |
| parts-2 | 0.00228 | 1.98 × 10⁻⁷ | 4.65 × 10⁻⁶ | 1.70 × 10⁻⁴ |
| parts-4 | 0.00169 | 1.20 × 10⁻⁷ | 7.96 × 10⁻⁵ | 3.08 × 10⁻⁴ |

Compare consecutive refinements directly to remove the original
solution's own discretization error. The temperature difference falls
from 0.01438 to 0.00397 K and the H₂ difference from 1.32 × 10⁻⁶ to
3.18 × 10⁻⁷. At face 33 the mean IR difference grows from 5.30 × 10⁻⁵
to 8.42 × 10⁻⁵ and the final difference grows from 1.30 × 10⁻⁴ to
1.38 × 10⁻⁴. Neither flux measure shows convergence here.
The [two-sided IR experiment](interface/README.md) repeats both
schedules with a different treatment of the interior face powers.

The absolute difference between held and escaped H₂ energy, summed
over steps, goes from 1.50 × 10³⁰ to 3.92 × 10²⁹ to 9.72 × 10³² erg.
In the finest run almost all the difference comes from the four
540 s steps. Each uses four transfers and one reuse, one fewer transfer
than the preceding warm 2161 s steps. Their combined contribution is
4.56 × 10⁻⁸ of the line energy over the whole interval. This change in
iteration count motivated a [fixed-time line closure test](closure/README.md).
At matched
clocks the gap is 2.28 × 10²⁹ erg, within 0.005% of the original.

## Reproduction

Use the [same environment](../README.md#reproduction). The archive
contains only the three additional calculations. The parent supplies
the original and adaptive paths.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/accretion-cost/ionization/correction/fixed
w=$(mktemp -d)
for p in "$d" "$d/.."; do (cd "$p" && shasum -a 256 -c inputs.sha256); done
tar -xJf "$d/../trial.tar.xz" -C "$w"
tar -xJf "$d/extras.tar.xz" -C "$w"
python3 -B test/test_common_time.py
python3 -B test/check_adaptive_exchange.py "$w" "$w/report" --matched --parts 4
for f in control effort bands local flux profiles; do cmp "$d/$f.csv" "$w/report/$f.csv"; done
```

To regenerate the experiments, use solver A and LIT with single
threads as in the parent. The adaptive sequence supplies durations,
with no state transfer after the shared initial checkpoint.

```bash
mkdir "$w/new"
cp -R "$w/span" "$w/native" "$w/baseline" "$w/new/"
mkdir "$w/new/adaptive"
cp "$w/native/sequence.csv" "$w/new/adaptive/"
j=(julia --project="$A" --startup-file=no --compiled-modules=existing -t1)
"${j[@]}" test/precision_defect.jl --exchange --native --matched \
    "$LIT" "$w/new/span" "$w/new/matched" 1250 1254
for n in 2 4; do
    "${j[@]}" test/precision_defect.jl --exchange --native --refine \
        "$LIT" "$w/new/span" "$w/new/parts-$n" 1250 1254 "$n"
done
python3 -B test/check_adaptive_exchange.py "$w/new" "$w/again" --matched --parts 4
for f in control bands local flux profiles; do cmp "$d/$f.csv" "$w/again/$f.csv"; done
```
